# ELG HOD MCMC

DESI ELG の相関関数に HOD モデルを当てはめる MCMC パイプライン。

## ファイル構成

```
mcmc/
├── run_mcmc.py          # MCMC 実行スクリプト
├── analyze_elg.ipynb    # 解析・可視化ノートブック
├── chains/              # 生成された chain (.h5) が保存される（中身は git 追跡しない）
├── figures/             # corner plot などの出力先（中身は git 追跡しない）
└── mcmc_elg.ipynb       # アーカイブ（旧ノートブック）
```

---

## 生成物の扱い

`chains/*.h5` と `figures/*` はサイズが大きいため、`.gitignore` で除外している。GitHub にはコード、README、ノートブック、空ディレクトリ用の `.gitkeep` のみを置く。

raw chain や figure は再解析用データとしてローカルまたは外部ストレージに保管する。

---

## 基本的な流れ

```
1. ターミナルで run_mcmc.py を実行 → chains/*.h5 が生成される
2. analyze_elg.ipynb で chain を読み込んで解析・可視化
```

---

## run_mcmc.py の使い方

### 準備

```bash
conda activate <環境名>   # 仮想環境を有効にする
cd /home/honke/code/mcmc
```

### 実行（基本）

引数なしで実行するとデフォルト設定で走る。

```bash
python run_mcmc.py
```

デフォルト設定：model=ghod、GHOD の7パラメータをフィット、共分散あり、ng制約あり、RSD あり（2h）、10000ステップ

### 引数一覧

| 引数 | デフォルト | 説明 |
|---|---|---|
| `--model` | `ghod` | HOD モデル。`mhmq` `more` `ghod` `lnhod` `sfhod` から選択 |
| `--fit` | モデル依存 | サンプリングするパラメータ名（複数指定可）。未指定時は `mhmq`/`sfhod` のみ `gamma` を含める |
| `--no-cov` | （なし） | 共分散行列を使わず対角誤差で計算 |
| `--no-ng` | （なし） | ng 数密度制約を外す |
| `--no-rsd` | （なし） | Kaiser RSD モノポール補正を無効にする（デフォルトは有効） |
| `--rsd-mode` | `2h` | RSD 補正の適用範囲。`2h`（2-halo のみ）または `full`（全体） |
| `--conformity` | `none` | central-satellite conformity。`none` または `strict` |
| `--smin` | `20.0` | 使用する最小スケール [Mpc/h] |
| `--smax` | `200.0` | 使用する最大スケール [Mpc/h] |
| `--nsteps` | `10000` | MCMC ステップ数 |
| `--label` | なし | chain 名の末尾に付ける任意のメモ文字列 |
| `--resume` | （なし） | 既存 chain にステップを追加する |

### 実行例

```bash
# HOD モデルを変える
python run_mcmc.py --model mhmq

# 共分散なし
python run_mcmc.py --no-cov

# ng 制約なし
python run_mcmc.py --no-ng

# RSD なし（リアルスペース）
python run_mcmc.py --no-rsd

# RSD あり・全体に補正
python run_mcmc.py --rsd-mode full

# 論文型の strict central-satellite conformity を使う
python run_mcmc.py --model mhmq --conformity strict

# 一部パラメータだけフィット
python run_mcmc.py --fit Ac As alpha

# mHMQ を gamma も含めてフィット（--fit 未指定なら自動で gamma を含む）
python run_mcmc.py --model mhmq

# スケールカットを変える
python run_mcmc.py --smin 10.0 --smax 150.0

# ステップ数を増やしてメモを付ける
python run_mcmc.py --nsteps 30000 --label long

# 既存 mHMQ chain に 5000 ステップ追加
python run_mcmc.py --model mhmq --resume --nsteps 5000
```

> **注意**: `--resume` なしで同じ引数を実行すると chain が上書きされる。

### バックグラウンド実行

ターミナルを閉じても止まらないようにするには `nohup` を使う。

```bash
nohup python run_mcmc.py --model mhmq > logs/mhmq.log 2>&1 &

# 進捗確認
tail -f logs/mhmq.log
```

複数 run を並列実行：

```bash
nohup python run_mcmc.py --model mhmq > logs/mhmq.log 2>&1 &
nohup python run_mcmc.py --model ghod > logs/ghod.log 2>&1 &
```

### 生成される chain ファイル名

引数の組み合わせに応じて自動で命名される。**`--rsd` なし（リアルスペース）のときは従来と同じファイル名になる**。

```
# RSD なし（従来と同じ）
chains/elg_z1_ghod_cov1_ng1_logMc_sigma_M_Ac_As_logM0_logM1_alpha.h5
chains/elg_z1_ghod_cov1_ng1_Ac_As_alpha.h5

# RSD あり（rsd_<mode> が挿入される）
chains/elg_z1_ghod_cov1_ng1_rsd_2h_logMc_sigma_M_Ac_As_logM0_logM1_alpha.h5
chains/elg_z1_mhmq_cov1_ng1_rsd_full_Ac_As_alpha.h5
chains/elg_z1_mhmq_cov1_ng1_rsd_2h_logMc_sigma_M_gamma_Ac_As_logM0_logM1_alpha.h5
```

### パラメータの初期値・上下限を変えたい場合

`run_mcmc.py` の `PARAM_CONFIG` / `PARAM_CONFIG_RSD` を直接編集する。

```python
PARAM_CONFIG = {
    "logMc":   (12.0,  12.0, 14.5),   # (初期値, 下限, 上限)
    "sigma_M": ( 0.2,   0.2,  1.3),
    "gamma":   ( 4.0,   0.0, 10.0),   # mhmq/sfhod で使用
    ...
}
```

`gamma` は `mhmq` と `sfhod` の中心銀河 HOD で使われる非対称性パラメータ。`ghod` / `lnhod` では使われないため、`--fit` 未指定のデフォルトには含まれない。

`--conformity strict` では、central が存在する halo にだけ satellite が入る strict central-satellite conformity を使う。`N_sat` は数密度と 2-halo term に使う実効平均 `Ns_eff = Nc * Ns_base` として扱い、1-halo term では `central-satellite ∝ Nc * Ns_base`、`satellite-satellite ∝ Nc * Ns_base^2` の pair moment を使う。

---

## analyze_elg.ipynb の使い方

chain を読み込んで以下の解析を行うノートブック。

- Autocorrelation time / acceptance fraction の確認
- Trace plot
- Corner plot（事後分布）
- Best-fit モデルのプロット（xi, Nc, Ns）
- 複数 run の比較プロット

### 単一 run の解析

セクション2の `CHAIN_PATH` に読みたい chain のパスを指定して、上から順に実行する。

```python
CHAIN_PATH = Path("/home/honke/code/mcmc/chains/elg_z1_ghod_cov1_ng1_....h5")
```

`FIT_PARAMS`・`USE_RSD`・`RSD_MODE` などの設定は chain ファイルから自動で読み込まれるため、手動設定は不要。古い chain（RSD 情報なし）を読み込んだ場合は `USE_RSD=False` にフォールバックする。

セクション3の autocorrelation time の結果を見て、`BURNIN` と `THIN` を調整してからセクション4以降を実行する。

### 複数 run の比較

セクション7の `runs` 辞書にラベルとパスを追加する。

```python
runs = {
    "mhmq cov=T": CHAIN_DIR / "elg_z1_mhmq_cov1_ng1_....h5",
    "ghod cov=T": CHAIN_DIR / "elg_z1_ghod_cov1_ng1_....h5",
    "mhmq cov=F": CHAIN_DIR / "elg_z1_mhmq_cov0_ng1_....h5",
}
```
