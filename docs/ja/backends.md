# MLIP バックエンド

計算バックエンドの選び方と、バックエンドごとのインストール、モデル名、精度、再現性の設定、Hessian の計算方式をまとめたページです。デフォルトのバックエンドは **UMA**（Meta の Universal Models for Atoms）で、`-b/--backend` で **ORB**、**MACE**、**AIMNet2** も選べます。4 つとも機械学習原子間ポテンシャル（MLIP）です。

## バックエンドごとの特性

バックエンドは、計算を行うどのコマンドでも `-b/--backend` で選びます。

```bash
# UMA（デフォルト）
pdb2reaction opt -i input.pdb -q 0

# ORB
pdb2reaction opt -i input.pdb -q 0 -b orb

# MACE
pdb2reaction opt -i input.pdb -q 0 -b mace

# AIMNet2
pdb2reaction opt -i input.pdb -q 0 -b aimnet2
```

| バックエンド | インストール | モデル名 | `--precision` | 解析 Hessian | 複数ワーカー |
|---------|---------|------------------|------------------|--------------------|------------------|
| `uma` | 同梱（`fairchem-core` ≥ 2.22 は本体の依存）＋ [Hugging Face へのログイン](installation.md#必須) または {ref}`共有ディレクトリの重み <ja-backends-shared-model-dir>` | `uma-s-1p2p1`（デフォルト）/ `uma-s-1p2p1-ft-d4rev` / `uma-s-1p2` / `uma-m-1p1` | `tf32` / `fp32` / `fp64` | あり（autograd） | あり |
| `orb` | 別の Python 3.12 の環境に pdb2reaction を入れてから `pip uninstall fairchem-core && pip install orb-models`（UMA は元の環境で使います） | `orbmol-v2`（デフォルト）/ `orb_v3_conservative_omol`（エネルギーの勾配から力を求める conservative モデルのみ） | `tf32` / `fp32` / `fp64` | あり（autograd） | なし |
| `mace` | 専用の conda 環境に pdb2reaction を入れてから `pip uninstall fairchem-core && pip install mace-torch`（この環境では UMA は動きません） | `MACE-OMOL-0`（デフォルト）/ `MACE-POLAR-1-S` / `-M` / `-L` | `fp32` / `fp64` | あり | なし |
| `aimnet2` | `pip install "pdb2reaction[aimnet]"` | `aimnet2`（デフォルト）/ `aimnet2-2025` / `aimnet2-nse` / `aimnet2-pd` | `fp32` のみ | あり | なし |

`--backend-model NAME` は、選んだ `--backend` のモデルを替えます（例：`--backend uma --backend-model uma-m-1p1`）。

デフォルト以外のモデル：

- `uma-s-1p2p1-ft-d4rev`：UMA-S-1.2.1 を OMol25 の約 400 万構造で ωB97M-D4rev に fine-tune したモデルです。分散力を含むので、分散補正を足さないでください。タスクは `omol` だけで、孤立原子の参照エネルギーはなく、fairchem-core 2.24 以上が要ります。
- `orb_v3_conservative_omol`：OrbMol-v1 です。デフォルトの `orbmol-v2` は、原子ごとに学習する電荷と長距離の Coulomb 項を加え、OMol25 と OPoly26 で学習したモデルです。
- `MACE-POLAR-1-S`・`-M`・`-L`：OMol25（ωB97M-V）で学習し、学習した電荷と spin の密度から長距離の静電相互作用を計算するモデルで、どの総電荷と spin でも使えます。`pip install 'mace-torch[polar]>=0.3.17'` が要ります。
- AIMNet2：`aimnet2`（wB97M-D3、デフォルト）と `aimnet2-2025`（改良した B97-3c）は閉殻だけです。`aimnet2-nse` は開殻の系を `-m` の多重度で扱います。`aimnet2-pd`（B97-3c）は Pd を扱い、CPCM（THF）の溶媒をモデルに含み、閉殻だけです。

実行時には、読み込むバックエンドとモデルが `[backend] Preparing MLIP model (<backend> / <model>)...` の形で表示されます。デフォルトのモデルでは括弧の中が `UMA / UMA-S-1.2.1 (OMol)`、`ORB / OrbMol-v2`、`MACE / MACE-OMOL-0`、`AIMNet2 / aimnet2` になります。

(ja-backends-shared-model-dir)=
### 共有ディレクトリの重み（`PDB2REACTION_MODEL_DIR`）

各バックエンドは、初回の使用時に重みをユーザーのキャッシュにダウンロードします。UMA ではそのために Hugging Face へのログインが要ります。重みがすでに共有ディレクトリにあるときは、`PDB2REACTION_MODEL_DIR` にそのディレクトリを設定してください。各ユーザーはダウンロードもログインもせずに、そこから重みを読み込めます:

```bash
export PDB2REACTION_MODEL_DIR=/shared/mlip-weights
```

バックエンド `uma`・`orb`・`mace`・`aimnet2` のモデルについて、pdb2reaction は `$PDB2REACTION_MODEL_DIR/<backend>/<file>` を探し、なければ `$PDB2REACTION_MODEL_DIR/<file>` を探します。`<file>` はバックエンドがダウンロードするファイルの名前（ダウンロードの URL の末尾）です。`PDB2REACTION_MODEL_DIR` には `:` で区切って複数のディレクトリを書け、ファイルが最初に見つかったものを使います。どこにもファイルがないモデルは従来どおりダウンロードし、存在しないディレクトリは警告を出して飛ばします。たとえば次のように置きます:

```text
/shared/mlip-weights/
├── uma/uma-s-1p2p1.pt
├── uma/references/iso_atom_elem_refs.yaml
├── uma/references/form_elem_refs.yaml
├── orb/orbmol-v2-teqabfhg-20260523.ckpt
├── mace/MACE-omol-0-extra-large-1024.model
└── aimnet2/aimnet2_wb97m_d3_0.pt
```

| バックエンド | ファイル名 | ダウンロード元 |
|---------|------------|------------------------|
| `uma` | `checkpoints/` にある名前のまま（`uma-s-1p2p1.pt`、`uma-m-1p1.pt` など） | <https://huggingface.co/facebook/UMA>（ライセンスへの同意とログインが要ります） |
| `orb` | orb-models の読み込み関数の `weights_path` の URL の末尾（`orbmol-v2-teqabfhg-20260523.ckpt`、`orb-v3-conservative-omol-20250820.ckpt`） | `https://orbitalmaterials-public-models.s3.us-west-1.amazonaws.com/forcefields/<file>` |
| `mace` | `MACE-omol-0-extra-large-1024.model`、`MACE-POLAR-1-S.model`・`-M`・`-L`、`MACE-OFF23_small.model`・`_medium`・`_large` | <https://github.com/ACEsuit/mace-foundations/releases>（MACE-OFF23 は <https://github.com/ACEsuit/mace-off>） |
| `aimnet2` | `aimnet2_wb97m_d3_0.pt`（`aimnet2`）、`aimnet2_2025_b973c_d3_0.pt`（`aimnet2-2025`）、`aimnet2nse_wb97m_0.pt`（`aimnet2-nse`）、`aimnet2-pd_0.pt`（`aimnet2-pd`） | `https://storage.googleapis.com/aimnetcentral/aimnet2v2/AIMNet2/<file>`（`AIMNet2/` の部分は、`aimnet2-nse` では `AIMNet2NSE/`、`aimnet2-pd` では `AIMNet2Pd/`） |

UMA では、同じ Hugging Face のリポジトリの `references/iso_atom_elem_refs.yaml` と `references/form_elem_refs.yaml` も、checkpoint と同じ場所の `references/` に置いてください。ないときは警告を出して計算を続けます。この参照エネルギーが要るのは、系が 1 原子のときだけです。

重みをディレクトリから読み込むと、`Preparing MLIP model` の行のあとに `[backend] Using local weights: <path>` と表示されます。`PDB2REACTION_MODEL_DIR` を設定していてもディレクトリにファイルがなければ、`[backend] <file> is not in PDB2REACTION_MODEL_DIR; the backend loads its own download.` と表示されます。出力と JSON の出力に記録されるモデル名は変わりません。重みには配布元のライセンスがそのまま適用されるので、共有はそのライセンスが認める範囲にとどめてください。

(ja-precision-by-gpu-class)=
### 精度（precision）

`--precision tf32|fp32|fp64` は、MLIP の推論の浮動小数点精度を決めます。`fp32` はどのバックエンドでも IEEE の単精度、`fp64` は倍精度です。`tf32` はテンソルを float32 のまま持ち、NVIDIA の GPU（Ampere 以降。UMA は[使用上の注意点](#使用上の注意点)）で行列積だけを TF32 で計算します。速くなる代わりに精度が下がります。MACE と AIMNet2 には TF32 のモードがなく、`tf32` はエラーで止まります。AIMNet2 には精度の設定がなく、`fp32` を指定しても何も変わりません。`all` では、TS 最適化・IRC・端点の最適化・freq の精度を `--precision-post` で決め、指定しなければ `--precision` に従います。

`--precision` を指定しないときは、UMA と AIMNet2 は fp32、ORB と MACE は fp64 で計算します。

どの値を選ぶかは目的で決めます。

| 目的 | 推奨 | 理由 |
| --- | --- | --- |
| 通常の計算 | 指定しない | 上のデフォルト値（UMA・AIMNet2 は fp32、ORB・MACE は fp64）のままにします。 |
| 速さを優先するスクリーニング | 必要なときだけ `--precision tf32`（UMA・ORB）か `fp32`（ORB・MACE） | どちらも精度が下がります（[使用上の注意点](#使用上の注意点)）。 |
| 最終の TS と Hessian | 指定しない。UMA で n_imag ≥ 2 のときは `--precision fp64` と比べる（{ref}`tsopt <ja-wrong-imaginary-mode-count>`） | 精度によらず、`tsopt` の最後の Hessian で n_imag を確かめ、IRC と端点の最適化で TS が狙った R と P をつなぐことを確かめます。 |

fp64 は次のように指定します。

```bash
pdb2reaction tsopt -i ts.pdb -q 0 --precision fp64 ...
pdb2reaction freq  -i opt.pdb -q 0 --precision fp64 ...
pdb2reaction irc   -i ts.pdb -q 0 --precision fp64 ...
```

YAML では次のように書きます。

```yaml
calc:
  precision: fp64
```

## 決定論的実行と再現性

`--deterministic` を付けると、同じソフトウェアと GPU で、同じ入力から同じ結果が得られます。付けないと、GPU では同じ入力の 2 回の計算でも最後の桁が違うことがあります。

`--deterministic` は、PyTorch の決定論的アルゴリズム（`torch.use_deterministic_algorithms`）を有効にし、GPU で決定論的に動く実装の無い PyTorch の演算 1 つを置き換えます。DFT の計算、自作の ASE calculator、PyTorch の外の GPU のコードは制御しません。

```bash
pdb2reaction opt -i input.pdb -q 0 --deterministic
pdb2reaction all -i r.pdb p.pdb -q -1 --tsopt --deterministic
```

- プロセス全体に効きます。`all` に付ければ `all` が実行する MLIP の段すべてに効くので、段ごとに付ける必要はありません。
- 計算は遅くなります。決定論的な GPU の演算は処理が遅いので、繰り返しの計算を一致させる必要があるときだけ使ってください。
- 実行する演算に PyTorch の決定論的な実装が無いときは、再現しない結果を出さずに、エラーで止まります。

| バックエンド | `--deterministic` |
|---|---|
| `uma` | `--uma-workers 1` が必要です |
| `orb` / `mace` | PyTorch の決定論的モードは有効になります。入れた版で 2 回の計算が一致するか確かめてください |
| `aimnet2` | **非対応**：エラーで止まります（[使用上の注意点](#使用上の注意点)） |
| `custom` | 自作の ASE calculator しだいで、このフラグでは保証できません |

## ワーカーと Hessian の計算方式

`--uma-workers N`（デフォルト 1）は UMA の予測器を N 個並列に動かし（`pip install "fairchem-core[ray]"` が要ります）、`--uma-workers-per-node`（デフォルト 1）はそのうち 1 ノードで動かす数を決めます。どちらのフラグも `opt`、`tsopt`、`freq`、`irc`、`sp`、`all`、`path-opt`、`path-search`、`scan`、`scan2d`、`scan3d` にあります。ORB、MACE、AIMNet2 はこれらを警告を出して無視します。ワーカーを増やすと速くなるかは [HPC 実行例 › ウォールタイム見積り](hpc-example.md#ウォールタイム見積り) にあります。

(ja-hessian-evaluation)=
### Hessian の計算方式

`--hessian-calc-mode` で Hessian の計算方式を選びます。`FiniteDifference`（デフォルト）は力の中心差分を取り、`Analytical` は選んだデバイスで 2 階の自動微分を行います。UMA、ORB、MACE、AIMNet2、DFT は解析 Hessian を計算でき、自作の calculator は `FiniteDifference` だけに対応します。

GPU では、UMA とバッチ推論に対応した ORB が差分 Hessian の変位をまとめて評価します。一度に評価する構造数は、通常は GPU の空きメモリから決めます。`--deterministic` では、GPU の総メモリの 80% から Hessian 計算前にプロセスが予約したメモリを引いた容量を使います。メモリ不足で構造数を減らす場合、`--deterministic` では Hessian の列の分け方が実行間で変わり得ることを警告します。CPU、複数ワーカーの UMA、UMA の `tf32`、UMA の単原子計算では逐次評価します。

UMA と ORB のモデルは、`--compile` か `calc.compile_model: true` を指定した場合だけコンパイルします。コンパイルすると、初回の評価に時間がかかり、以降の評価が速くなります。解析 Hessian と UMA の 1 ワーカーの `tf32` では、コンパイル済みのモデルを使いません。CPU で C++ コンパイラが見つからない場合、`--compile` は案内を表示して停止します。

## 溶媒補正

MLIPバックエンドでは、`--solvent NAME`で陰溶媒の補正を加えられます。溶媒を指定したときのデフォルトはxTBのALPBです。高速・高精度とされる溶媒補正MLモデルのAnySolvも選べます。MoEモデルの利用には、別途申請などの手順が必要です。`--solvent none`（デフォルト）では補正しません。`aimnet2-pd` はTHFの溶媒を含むため、`--solvent`と併用するとエラーになります。DFTバックエンドと`dft`コマンドでは、PySCFのPCM/SMDを使います。

### xTB 溶媒補正

MLIP バックエンドでは、`--solvent NAME` で xTB の溶媒和エネルギー `E_xTB(solvent) - E_xTB(vacuum)` を MLIP のポテンシャル面に加えます。主な用途は溶液中の小分子の計算です。既定の `--solvent-model alpb` では、対応する力と Hessian の差も加えます。`cpcmx` は `trj2fig` でのエネルギー評価など、エネルギーだけを求める場合に使えます。`sp` など、力や Hessian を求めるコマンドでは `cpcmx` を指定するとエラーになります。`--solvent-xtb-cmd` には追加の引数を含めた xTB のコマンドを渡せます。xTB の SCC（自己無撞着電荷）の反復が収束しないときは、`'xtb --etemp 1000'` のように指定してください。xTB は `pdb2reaction` と一緒には入らないので、`conda install -c conda-forge xtb` で導入してください。

補正のたびに xTB を 2 回（溶媒中と真空中）実行するので、200〜300 原子程度が実用の目安です（上限ではありません）。実際の系と計算機で計算時間を測ってください。この補正は指定したバルクの溶媒を表すので、酵素クラスターに使うのはその環境を仮定する根拠があるときだけにしてください。

### AnySolv

`--solvent water --solvent-model anysolv`で、AnySolvが推論する溶媒補正のエネルギー・力をMLIPに加えます。通常の計算とDMFで同じ補正を使います。補正Hessianは、力の有限差分から求めます。

モデルには、AnySolvライブラリに同梱される`compact`モデルと、Hugging Faceから別途取得する`MoE`モデルがあります。精度を重視する反応計算、特に電荷分離を伴う反応には、MoEモデルが推奨されています。

compactは溶媒和エネルギーや分配係数でMoEに近い精度を示す一方、電荷分離を伴う反応で生成物を過安定化する例が報告されています。

詳細は[論文](https://arxiv.org/abs/2610.17226)と[公式リポジトリ](https://github.com/Ant-on-knee/anysolv)を参照してください。

MoEの重みは別途取得が必要です。[Hugging FaceのAnySolvモデルページ](https://huggingface.co/antonknee/anysolv)で利用申請とFAIR Chemistry Licenseへの同意を行い、アクセスが可能になったら認証してダウンロードしてください。

```bash
pip install 'pdb2reaction[anysolv]' huggingface_hub
hf auth login
hf download antonknee/anysolv model_moe.pt --local-dir ./anysolv-weights
```

取得した重みの絶対パスはYAMLで指定します。

```yaml
calc:
  solvent: water
  solvent_model: anysolv
  anysolv_checkpoint: /absolute/path/to/anysolv-weights/model_moe.pt
```

モデルを指定しない場合は、同梱の`model_compact`を使います。

## DFT バックエンド

`sp`、`opt`、`tsopt`、`irc`、`freq`、`scan`、`scan2d`、`scan3d`、`path-opt`、`path-search`、`all` は `-b dft --func-basis FUNCTIONAL/BASIS --dft-engine gpu|cpu`（デフォルトは `wb97m-v/def2-svp` と `gpu`）を受け付け、すべてのエネルギーと力を PySCF/GPU4PySCF で計算します。ポピュレーション解析付きの一点計算には、別の `pdb2reaction dft` コマンドがあります。低メモリモード、CPU のスレッド数とホスト RAM、SCF のチェックポイントは [MLIP での TS 構造を DFT で検証する](dft-backend.md) にあります。

(ja-backends-custom-calculator)=
## カスタムバックエンド — 任意の ASE Calculator を使う（`--calc-file`）

組み込みの MLIP バックエンドのほかに、`--calc-file` で任意の [ASE](https://wiki.fysik.dtu.dk/ase/) Calculator を実行時に使えます。pdb2reaction 本体を変える必要はありません。GFN-xTB（`tblite` か `xtb-python` 経由）、DFTB+、ORCA、Psi4 など、ASE に対応した計算エンジンをつなげます。受け渡しは標準の ASE Calculator の形（エネルギーは eV、力は eV/Å）です。

ASE Calculator を返す `get_calculator` 関数を持つ Python ファイルを書きます。

```python
# my_calc.py（最小の例）
from ase.calculators.emt import EMT

def get_calculator(charge=0, spin=1, device="auto", **kwargs):
    return EMT()
```

`EMT()` を、GFN-xTB の `tblite.ase.TBLite(...)`、DFTB+ の ASE calculator、`ase.calculators.orca.ORCA(...)` など、使いたいエンジンに替えてください。このファイルを各コマンドか `all` に渡すと `custom` バックエンドが選ばれ、`--backend` の指定より優先されます。

```bash
pdb2reaction sp     -i model.xyz --calc-file my_calc.py -q 0 -m 1
pdb2reaction opt    -i model.xyz --calc-file my_calc.py -q 0 -m 1
pdb2reaction tsopt  -i ts.xyz    --calc-file my_calc.py -q 0 -m 1
pdb2reaction freq   -i ts.xyz    --calc-file my_calc.py -q 0 -m 1
pdb2reaction all    -i R.pdb P.pdb -c 'A:LIG' --calc-file my_calc.py -q 0 -m 1
```

- 関数が引数か `**kwargs` で受け取れば、`charge`、`spin`、`device` が渡されるので、総電荷が要るエンジン（xTB など）も設定できます。`spin` は多重度で、`mult`・`multiplicity` の名前でも渡します。関数の名前は `--calc-file-func-name NAME` で変えられ、その名前に Calculator のインスタンスを代入してもかまいません。
- Hessian は力の有限差分で求めるので、`freq` と `tsopt --opt-mode hess` はどのエンジンでも動きます。`--freeze-links`・`--freeze-atoms` による固定も通常どおり効きます。
- `all`、`sp`、`opt`、`tsopt`、`freq`、`irc`、`scan`・`scan2d`・`scan3d`、`path-opt`、`path-search` で使えます。`all` は、calculator を使うすべての段に同じ関数を渡します。独自の `--backend` 名を持つ、インストールできるバックエンドにするときは [開発者向け](#開発者向け) を見てください。

### Gaussian 16 と ORCA

[`examples/calc_file/`](https://github.com/t-0hmura/pdb2reaction/tree/main/examples/calc_file) に、Gaussian 16 用の `g16_calc.py` と ORCA 用の `orca_calc.py` があります。どちらも設定を環境変数から読むので、ファイルを書き換えずに使えます。電荷と多重度は `-q` と `-m` から受け取り、エネルギーと力は 1 回の実行でまとめて求めます（Gaussian は `force`、ORCA は `EnGrad`）。calculator ごとに作業ディレクトリの下に別のディレクトリを作り、そこにファイルを書き出します。

| 設定 | `g16_calc.py` | `orca_calc.py` |
|---|---|---|
| プログラム | `G16_COMMAND`（`g16`） | `ORCA_COMMAND`（`PATH` 上の `orca` のフルパス） |
| 手法・基底関数・その他のキーワード | `G16_ROUTE`（`B3LYP/def2SVP EmpiricalDispersion=GD3BJ`） | `ORCA_SIMPLE_INPUT`（`B3LYP D3BJ def2-SVP`。`EnGrad` は自動で付きます） |
| CPU コア数 | `G16_NPROCS`（`4`） | `ORCA_NPROCS`（`4`） |
| メモリ | `G16_MEM`（全体で `8GB`） | `ORCA_MAXCORE`（1 コアあたり `2000` MB） |
| 作業ディレクトリ | `G16_WORKDIR`（`g16_runs`） | `ORCA_WORKDIR`（`orca_runs`） |

括弧内はデフォルトです。Gaussian は、通常の `g16` の実行と同じように設定しておきます（`g16root`、`GAUSS_SCRDIR`）。たとえば、Gaussian 16 の 16 コアで構造を最適化するときは次のようにします。

```bash
export G16_ROUTE="wB97XD/def2SVP" G16_NPROCS=16 G16_MEM=32GB
pdb2reaction opt -i model.xyz --calc-file g16_calc.py -q 0 -m 1
```

ORCA では `ORCA_` で始まる変数を設定し、`--calc-file orca_calc.py` を渡します。

## Python API

### クイックスタート

```python
import numpy as np
from pdb2reaction.backends.uma import UMACalculator

# 例: 中性一重項の2原子系（GPUが利用可能ならGPU、なければCPU）
calc = UMACalculator(charge=0, spin=1, model="uma-s-1p2p1", device="auto")

# UMACalculator には Bohr 単位の座標（形状: [n_atoms, 3]）を渡します
coords_bohr = np.array([
 [0.0, 0.0, 0.0],
 [2.2, 0.0, 0.0], # 約 1.16 Å
])

symbols = ["C", "O"]

# 注: これらのメソッドは dict を返すため、適切なキーで値を取り出します
energy_h = calc.get_energy(symbols, coords_bohr)["energy"] # float (Hartree)
forces_h_bohr = calc.get_forces(symbols, coords_bohr)["forces"] # ndarray (Hartree/Bohr)
hessian_h_bohr2 = calc.get_hessian(symbols, coords_bohr)["hessian"] # torch.Tensor (Hartree/Bohr²)
```

- 座標は **Bohr** で与えます。内部で Å に変換して UMA で計算し、エネルギーと微分を Hartree、Hartree/Bohr、Hartree/Bohr² に戻します。
- `device="auto"` は、CUDA が使えれば GPU を、使えなければ CPU を選びます。
- `pysisyphus`（同梱の最適化ライブラリ）の geometry オブジェクトに付けるか、上のように直接呼び出します。

### Calculator ファクトリ

`backends` モジュールには、MLIP の calculator をプログラムから作るファクトリがあります。

```python
from pdb2reaction.backends import create_calculator, create_ase_calculator
```

| 関数 | 説明 |
|----------|-------------|
| `create_calculator(backend="uma", **kwargs)` | pysisyphus 用の MLIP calculator を作ります。受け付ける kwargs はバックエンドごとに違い、選んだバックエンドが受け付けないキーは捨てられます。 |
| `create_ase_calculator(backend="uma", **kwargs)` | ASE 用の calculator を作ります。受け付ける kwargs はバックエンドごとに違い、使えないキーは警告なしに捨てられます。UMA・ORB・MACE の calculator は構造ごとの電荷とスピンを `atoms.info` から読み、AIMNet2 は `charge`・`spin` を作成時の引数で受け取ります。 |

```python
from pdb2reaction.backends import create_calculator

# 解析 Hessian 付きの UMA の calculator
calc = create_calculator(
    backend="uma",
    charge=0,
    spin=1,
    device="auto",
    hessian_calc_mode="Analytical",
)

```

返される calculator のインターフェースと単位は、上の `UMACalculator` と同じです。固定原子の力は 0 になり、Hessian は動ける原子のブロック（`return_partial_hessian=True`）か、固定原子の行と列を 0 にした全体の行列です。

(ja-configuration-reference)=
### 設定の一覧

calculator の主な引数です。YAML の `calc` 節のキーと同じです。xTB の溶媒のキーを含む `calc` のすべてのキーは [YAML 設定の一覧 › calc](yaml-reference.md#calc) にあります。

| オプション | 説明 | デフォルト |
| --- | --- | --- |
| `backend` | MLIP バックエンド | `"uma"` |
| `charge` | 総電荷。YAML に書いたときだけ使い、`-q`・`-l` が優先 | なし |
| `spin` | スピン多重度（2S+1） | `1` |
| `model` | 選んだバックエンドのモデル（`--backend-model`）。UMA のデフォルトのままなら、ORB・MACE・AIMNet2 は `orbmol-v2`・`MACE-OMOL-0`・`aimnet2` を使います | `"uma-s-1p2p1"` |
| `precision` | MLIP の数値精度（`"tf32"`、`"fp32"`、`"fp64"`）。`"auto"` は UMA・AIMNet2 で fp32、ORB・MACE で fp64 | `"auto"` |
| `task_name` | UMA のバッチに記録するタスクの名前 | `"omol"` |
| `device` | `"cuda"`、`"cpu"`、または自動選択 | `"auto"` |
| `workers` / `workers_per_node` | 並列の UMA 予測器（UMA だけ。ORB・MACE・AIMNet2 は警告を出して無視します） | `1` / `1` |
| `uma_inference_settings` | UMA の `fairchem.core` `InferenceSettings` の各フィールドを上書きする辞書 | _None_ |
| `uma_overrides` | UMA の `get_predict_unit` / `load_predict_unit` へ `overrides` として渡す辞書 | _None_ |
| `freeze_atoms` | 固定する原子の番号。Python API では 0 始まり（CLI と YAML は 1 始まり） | _None_ |
| `hessian_calc_mode` | Hessian の計算方式（`"Analytical"` か `"FiniteDifference"`） | `"FiniteDifference"` |
| `return_partial_hessian` | 全体の行列でなく、動ける原子の Hessian だけを返す | `True` |
| `hessian_double` | Hessian を float64 で組み立てて返す | `True` |
| `out_hess_torch` | Hessian を `torch.Tensor` で返す | `True` |
| `print_timing` | Hessian の計算時間の内訳を表示 | `True` |
| `print_vram` | Hessian の計算中の CUDA VRAM の使用量を表示（UMA だけ） | `True` |

## 開発者向け

### バックエンドディスパッチャのパターン

```python
from pdb2reaction.backends import create_calculator, create_ase_calculator

calc = create_calculator(
    backend="uma",        # one of: "uma", "orb", "mace", "aimnet2", "auto"
    charge=0, spin=1,
    device="cuda", workers=1,
    model="uma-s-1p2p1",
)
# calc is a pysisyphus-compatible MLIPCalculator.

# ASE-based stages (e.g. DMF path optimization) use the ASE factory:
ase_calc = create_ase_calculator(backend="uma", model="uma-s-1p2p1", device="cuda")
```

pysisyphus を使う構造と経路の段は `create_calculator(...)` を、DMF（Direct Max Flux）のように ASE を使う段は `create_ase_calculator(...)` を使います。`backend="auto"` は UMA、ORB、MACE、AIMNet2 の順に試し、最初にインポートできたものを使います。YAML の `calc.backend: auto` も同じで、`-b` は `auto` を受け付けません。

### ファイルマップ

| ファイル | 役割 |
|------|------|
| `pdb2reaction/backends/__init__.py` | `BACKEND_REGISTRY` の dict、`create_calculator()`・`create_ase_calculator()` のファクトリ、UMA から順に試す `resolve_backend('auto')` |
| `pdb2reaction/backends/base.py` | `MLIPCalculator(pysisyphus.calculators.Calculator)` の基底クラス：固定原子の扱い、有限差分 Hessian の組み立て、単位の変換、バックエンドの失敗を表すエラーの型 |
| `pdb2reaction/backends/uma.py` | UMA（Meta FAIR の fairchem-core）：autograd の Hessian |
| `pdb2reaction/backends/orb.py` | Orb（Orbital Materials）：precision と compile_model |
| `pdb2reaction/backends/mace.py` | MACE：default_dtype |
| `pdb2reaction/backends/aimnet2.py` | AIMNet2：電荷を入力に取るモデル |
| `pdb2reaction/backends/pyscf_dft.py` | PySCF/GPU4PySCF の DFT/HF の calculator。段の間で SCF の状態を引き継ぎ、同じ座標の結果を再利用し、必要なら SCF のチェックポイントを書きます |

組み込みのバックエンドを独自の `--backend` 名で足すときは、[CONTRIBUTING](https://github.com/t-0hmura/pdb2reaction/blob/main/CONTRIBUTING.md) のレシピ 3.2「Add an MLIP backend」に従ってください。

## 使用上の注意点

- `--precision tf32` と、ORB・MACE の `--precision fp32` はスクリーニング専用です。有限差分 Hessian のノイズが増えるので、結果を使う前に n_imag を確かめてください。
- UMA でワーカーが 1 つのとき、`--precision tf32` は FAIR-Chem の UMA Nitro で計算します。fairchem-core 2.27 の Nitro が動くのは `uma-s-1p2p1` とその派生モデル（`uma-s-1p2p1-ft-d4rev` など）を A100・H100・H200・GB200・GB300 の GPU で使うときだけで、それ以外はエラーで止まります。GPU での tf32 の計算では、FAIR-Chem が毎回 `Running in a reduced-precision mode` と出力します。
- AIMNet2 は `--precision fp64` にも `--deterministic` にも対応せず、どちらもエラーで止まります。

(ja-workers-analytical-error)=
- UMA で `--uma-workers` を 2 以上にすると、`--hessian-calc-mode Analytical` とは併用できず、エラーで止まります。並列の予測器は autograd のモデルを持たないためです。解析 Hessian には `--uma-workers 1` を、複数のワーカーには `FiniteDifference` を使ってください。
- CI のジョブや Python API の `create_calculator` では、環境変数 `PDB2REACTION_STRICT_DETERMINISTIC=1` で `--deterministic` と同じモードになります。
- GeForce の GPU（RTX 3090・4080・5080 など）は倍精度の計算が単精度よりはるかに遅いため、`--precision fp64`・`--precision-post fp64` と、ORB・MACE の既定の fp64 では、差分 Hessian が数十倍遅くなります。これらの GPU では UMA の既定（fp32）を使うか、fp64 の計算は A100・H100・GH200・GB200 などのデータセンター向けの GPU で流してください。

## 関連ドキュメント

- [アーキテクチャ](architecture.md)：ディレクトリの構成と依存の向き
- [HPC 実行例](hpc-example.md)：PBS、Open MPI、Ray で `workers`・`workers_per_node` を複数のノードに広げるテンプレート
- [MLIP での TS 構造を DFT で検証する](dft-backend.md)：DFT の設定、メモリ、チェックポイント
- [トラブルシューティング](troubleshooting.md)：計算が失敗したとき
- [opt](opt.md)、[path-opt](path-opt.md)、[all](all.md)：選んだバックエンドで動くコマンド
