#!/usr/bin/env python
"""
ELG HOD MCMC runner

Usage examples:
    python run_mcmc.py
    python run_mcmc.py --model mhmq
    python run_mcmc.py --fit Ac As alpha --no-ng
    python run_mcmc.py --model mhmq --nsteps 20000 --label v2
"""

import argparse
import json
import sys
sys.path.insert(0, '/home/honke/code')

import numpy as np
import h5py
import emcee
from pathlib import Path

from halomodel_module import HaloModel, N_cen, N_sat, galaxy_number_density

# ============================================================
# HOD パラメータ定義: (初期値, 下限, 上限)
# ============================================================
# リアルスペース用: (初期値, 下限, 上限)
PARAM_CONFIG = {
    "logMc":   (14.0, 12.0, 14.5),
    "sigma_M": ( 1.0,  0.2,  1.3),
    "gamma":   ( 4.0,  0.0, 10.0),
    "Ac":      ( 0.2,  0.0,  1.2),
    "As":      ( 1.2,  0.0,  2.0),
    "logM0":   (11.8, 10.5, 13.5),
    "logM1":   (14.2, 12.5, 15.0),
    "alpha":   ( 1.0,  0.2,  2.2),
}

# RSD用: (初期値, 下限, 上限)
PARAM_CONFIG_RSD = {
    "logMc":   (11.8, 10.0, 14.0),
    "sigma_M": ( 0.1,  0.0,  1.5),
    "gamma":   ( 4.0,  0.0, 10.0),
    "Ac":      (    1.0,  0.0,  2.0),
    "As":      ( 0.10,  0.0,  1.0),
    "logM0":   (11.7, 10.0, 13.0),
    "logM1":   (   13.0, 13.0, 15.5),
    "alpha":   ( 0.3,  0.0,  1.5),
}

ALL_PARAMS = list(PARAM_CONFIG.keys())


def parse_args():
    p = argparse.ArgumentParser(description='ELG HOD MCMC')
    p.add_argument('--model', default='ghod',
                   choices=['mhmq', 'more', 'ghod', 'lnhod', 'sfhod'],
                   help='HOD model (default: ghod)')
    p.add_argument('--fit', nargs='+', default=None,
                   choices=ALL_PARAMS, metavar='PARAM',
                   help='Parameters to sample (default: model-dependent; mhmq/sfhod include gamma)')
    p.add_argument('--no-cov', dest='use_cov', action='store_false', default=True,
                   help='Use diagonal errors instead of covariance matrix')
    p.add_argument('--no-ng', dest='use_ng', action='store_false', default=True,
                   help='Disable ng number density constraint')
    p.add_argument('--smin', type=float, default=20.0, help='Min scale [Mpc/h]')
    p.add_argument('--smax', type=float, default=200.0, help='Max scale [Mpc/h]')
    p.add_argument('--nsteps', type=int, default=10000, help='MCMC steps')
    p.add_argument('--chain-dir', default='/home/honke/code/mcmc/chains',
                   help='Output directory for chain files')
    p.add_argument('--label', default=None,
                   help='Optional suffix appended to chain filename')
    p.add_argument('--resume', action='store_true', default=False,
                   help='Resume from existing chain instead of starting fresh')
    p.add_argument('--no-rsd', dest='rsd', action='store_false',
                   help='Disable Kaiser RSD monopole correction')
    p.set_defaults(rsd=True)
    p.add_argument('--rsd-mode', default='2h', choices=['2h', 'full'],
                   help="Kaiser factor scope: '2h' (2-halo only) or 'full' (default: 2h)")
    p.add_argument('--conformity', default='none', choices=['none', 'strict'],
                   help="Central-satellite conformity mode (default: none)")
    args = p.parse_args()
    if args.fit is None:
        args.fit = default_fit_params(args.model)
    return args


def default_fit_params(model):
    params = [name for name in ALL_PARAMS if name != 'gamma']
    if model in ('mhmq', 'sfhod'):
        params.insert(params.index('Ac'), 'gamma')
    return params


def build_hod_base(model, pconf, conformity='none'):
    hod = {
        "model":      model,
        "poff":       0.0,
        "Roff":       0.0,
        "conformity": False if conformity == 'none' else conformity,
        "sat_model":  "elg",
    }
    for name in default_fit_params(model):
        val, lo, hi = pconf[name]
        hod[name] = val
    return hod


def make_run_label(model, use_cov, use_ng, rsd, rsd_mode, conformity, fit_params, label):
    parts = [f"elg_z1_{model}", f"cov{int(use_cov)}", f"ng{int(use_ng)}"]
    if rsd:
        parts.append(f"rsd_{rsd_mode}")
    if conformity != 'none':
        parts.append(f"conf{conformity}")
    parts.append("_".join(fit_params))
    if label:
        parts.append(label)
    return "_".join(parts)


def load_data():
    data_dir = Path("/data/honke/corr_clustering/xi")
    with np.load(data_dir / "xi0_z1_cov.npz") as d:
        s_obs   = d["s"]
        xi_obs  = d["xi"]
        err_obs = d["err"]
        cov_xi  = d["cov"]

    nz_dir = Path("/home/honke/data/DESI_clu")
    nz_sgc = np.loadtxt(nz_dir / "ELG_LOPnotqso_SGC_nz.txt")
    nz_ngc = np.loadtxt(nz_dir / "ELG_LOPnotqso_NGC_nz.txt")

    def _ng_from_nz(nz_arr, zmin, zmax):
        zlow, zhigh, nz, vol = nz_arr[:,1], nz_arr[:,2], nz_arr[:,3], nz_arr[:,5]
        m = (zlow >= zmin) & (zhigh <= zmax)
        return np.sum(nz[m] * vol[m]), np.sum(vol[m])

    zmin, zmax = 0.8, 1.1
    num_s, den_s = _ng_from_nz(nz_sgc, zmin, zmax)
    num_n, den_n = _ng_from_nz(nz_ngc, zmin, zmax)
    ng_obs = (num_s + num_n) / (den_s + den_n)
    ng_err = 0.05 * ng_obs

    return s_obs, xi_obs, err_obs, cov_xi, ng_obs, ng_err


def main():
    args = parse_args()

    FIT_PARAMS   = args.fit
    USE_COV      = args.use_cov
    USE_NG_PRIOR = args.use_ng
    USE_RSD      = args.rsd
    RSD_MODE     = args.rsd_mode
    SMIN         = args.smin
    SMAX         = args.smax
    NSTEPS       = args.nsteps
    PCONF        = PARAM_CONFIG_RSD if USE_RSD else PARAM_CONFIG
    CONFORMITY   = args.conformity
    HOD_BASE     = build_hod_base(args.model, PCONF, conformity=CONFORMITY)

    print("=" * 60)
    print(f"model      : {args.model}")
    print(f"fit_params : {FIT_PARAMS}")
    print(f"USE_COV    : {USE_COV}")
    print(f"USE_NG     : {USE_NG_PRIOR}")
    print(f"USE_RSD    : {USE_RSD}" + (f"  (mode: {RSD_MODE})" if USE_RSD else ""))
    print(f"conformity : {CONFORMITY}")
    print(f"smin/smax  : {SMIN} / {SMAX}")
    print(f"nsteps     : {NSTEPS}")
    print("=" * 60)

    # ------------------------------------------------------------------
    # グリッド・前計算
    # ------------------------------------------------------------------
    print("\n[1/3] Building HaloModel ...")
    k_arr = np.logspace(-3, 2, 200)
    M_arr = np.logspace(10, 15, 200)
    z     = 0.95
    hm    = HaloModel(k_arr, M_arr, z)
    print(hm)

    # ------------------------------------------------------------------
    # データ読み込み
    # ------------------------------------------------------------------
    print("\n[2/3] Loading data ...")
    s_obs, xi_obs, err_obs, cov_xi, ng_obs, ng_err = load_data()
    print(f"  s_obs  : {s_obs.shape}")
    print(f"  ng_obs : {ng_obs:.4e}  (err: {ng_err:.4e})")

    mask_s  = (s_obs > SMIN) & (s_obs < SMAX) & np.isfinite(xi_obs)
    cov_fit = cov_xi[np.ix_(mask_s, mask_s)]
    inv_cov = np.linalg.inv(cov_fit)
    print(f"  使用データ点数: {mask_s.sum()}")

    # ------------------------------------------------------------------
    # Likelihood 関数
    # ------------------------------------------------------------------
    def theta_to_hod(theta):
        hod = HOD_BASE.copy()
        for name, val in zip(FIT_PARAMS, theta):
            hod[name] = val
        return hod

    def log_prior(theta):
        for name, val in zip(FIT_PARAMS, theta):
            lo = PCONF[name][1]
            hi = PCONF[name][2]
            if not (lo < val < hi):
                return -np.inf
        return 0.0

    def log_likelihood(theta):
        hod = theta_to_hod(theta)
        if USE_NG_PRIOR:
            xi_model, Nc, Ns = hm.compute_xi(hod, s_obs, return_Nc_Ns=True,
                                              rsd=USE_RSD, rsd_mode=RSD_MODE)
            ng_model = galaxy_number_density(M_arr, hm.dndM, Nc, Ns)
        else:
            xi_model = hm.compute_xi(hod, s_obs, rsd=USE_RSD, rsd_mode=RSD_MODE)
        mask = mask_s & np.isfinite(xi_model)
        diff = xi_obs[mask] - xi_model[mask]
        chi2_xi = diff @ inv_cov @ diff if USE_COV else np.sum((diff / err_obs[mask])**2)
        chi2_ng = ((ng_model - ng_obs) / ng_err)**2 if USE_NG_PRIOR else 0.0
        chi2 = chi2_xi + chi2_ng
        return -0.5 * chi2 if np.isfinite(chi2) else -np.inf

    def log_probability(theta):
        lp = log_prior(theta)
        if not np.isfinite(lp):
            return -np.inf
        try:
            ll = log_likelihood(theta)
        except Exception:
            return -np.inf
        return (lp + ll) if np.isfinite(ll) else -np.inf

    # ------------------------------------------------------------------
    # MCMC 実行
    # ------------------------------------------------------------------
    print("\n[3/3] Running MCMC ...")
    ndim     = len(FIT_PARAMS)
    nwalkers = max(32, 4 * ndim)

    chain_dir  = Path(args.chain_dir)
    chain_dir.mkdir(parents=True, exist_ok=True)
    run_label  = make_run_label(args.model, USE_COV, USE_NG_PRIOR, USE_RSD, RSD_MODE,
                                CONFORMITY, FIT_PARAMS, args.label)
    chain_path = chain_dir / f"{run_label}.h5"

    backend = emcee.backends.HDFBackend(str(chain_path))

    if args.resume:
        if not chain_path.exists():
            raise FileNotFoundError(f"--resume が指定されましたが chain が見つかりません: {chain_path}")
        steps_before = backend.iteration
        p0 = None
        print(f"  ndim={ndim}, nwalkers={nwalkers}, nsteps={NSTEPS} (追加)")
        print(f"  chain: {chain_path}  (既存 {steps_before} steps → {steps_before + NSTEPS} steps)\n")
    else:
        backend.reset(nwalkers, ndim)
        p0_center = np.array([PCONF[name][0] for name in FIT_PARAMS])
        p0 = p0_center + 1e-3 * np.random.randn(nwalkers, ndim)
        print(f"  ndim={ndim}, nwalkers={nwalkers}, nsteps={NSTEPS}")
        print(f"  chain: {chain_path}\n")

    sampler = emcee.EnsembleSampler(nwalkers, ndim, log_probability, backend=backend)
    sampler.run_mcmc(p0, NSTEPS, progress=True)

    # run条件をメタデータとしてh5ファイルに保存
    hod_base_serializable = {
        k: (bool(v) if isinstance(v, (bool, np.bool_)) else v)
        for k, v in HOD_BASE.items()
    }
    with h5py.File(str(chain_path), 'a') as f:
        f.attrs['fit_params'] = json.dumps(FIT_PARAMS)
        f.attrs['hod_base']   = json.dumps(hod_base_serializable)
        f.attrs['use_cov']    = USE_COV
        f.attrs['use_ng']     = USE_NG_PRIOR
        f.attrs['use_rsd']    = USE_RSD
        f.attrs['rsd_mode']   = RSD_MODE
        f.attrs['conformity'] = CONFORMITY
        f.attrs['smin']       = SMIN
        f.attrs['smax']       = SMAX
        f.attrs['model']      = args.model

    print(f"\nDone. chain saved to: {chain_path}")
    af = sampler.acceptance_fraction.mean()
    print(f"acceptance fraction: {af:.3f}  (目安: 0.2~0.5)")


if __name__ == '__main__':
    main()
