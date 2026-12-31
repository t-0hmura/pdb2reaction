# `all`（一気通貫ワークフロー）

`all` サブコマンドは、活性部位モデルの抽出と最小エネルギー経路（MEP）の探索を 1 回の実行で行います。指定すれば、各反応段の遷移状態（TS）の最適化と、固有反応座標（IRC）・振動数・DFT の計算まで行います。

`--tsopt` を付けない場合は、TS 候補までで終わります。TS 候補はトラジェクトリの各区間における局所ピークのうち、最もエネルギーの高い構造（HEI）です。デフォルトの計算バックエンドは、Meta が公開した学習済みの[機械学習原子間ポテンシャル（MLIP）](backends.md)である **UMA** です。

---

## 主な用途

与える入力でモードが決まります。

* **R と P から経路とエネルギー図を作る（Endpoint モード）**: 反応順に並べた 2 構造以上（反応物、中間体、生成物）を与えると、隣り合う構造の間の MEP を求め、エネルギー図を描く
* **反応物 1 つから経路を作る（Scan-list モード）**: 1 構造と、作る結合・切れる結合を `-s` で与えると、段階的スキャンで中間体を作り、それらを通る MEP を求める
* **TS 候補 1 つを確かめる（TS-only モード）**: 1 構造に `--tsopt` を付け、`-s` を付けずに与えると、TS を最適化し、そこから IRC をたどる（n_imag = 1 で、IRC が狙った R と P に着けば TS と確かめられる）

---

## 基本的な実行例

例は GPP C6-メチル基転移酵素 BezA（[Tsutsumi et al., *Angew. Chem. Int. Ed.* 2022, 61, e202111217](https://doi.org/10.1002/anie.202111217)）の系で、スクリプト一式は [`examples/`](https://github.com/t-0hmura/pdb2reaction/tree/main/examples) にあります。`1.R.pdb`（反応物）・`2.IM.pdb`（中間体）・`3.P.pdb`（生成物）は、水素原子をすべて含む全系の構造です。自分の構造にも水素原子が要ります。例 1〜3 の流れと結果の確かめ方は [クイックスタート: `all`](quickstart-all.md)、[クイックスタート: `--scan-lists`](quickstart-scan.md)、[クイックスタート: TS-only モード](quickstart-tsopt.md) にあります。

### 1. MEP を求め、TS 最適化・熱化学・DFT まで計算する

`-c` で抽出の中心を、`-l` で非標準残基の電荷を指定します。

```bash
pdb2reaction all -i 1.R.pdb 3.P.pdb -c 'SAM,GPP,MG' -l 'SAM:1,GPP:-3' \
    --tsopt --thermo --dft --out-dir ./result_mep
```

端末に各 TS の `[Imaginary modes] n=1 (...)` と、最後の `====== Pipeline summary ======` の下の `Scientific status: success` が出れば、指定した段はすべて終わっています。`result_mep/summary.json` にも同じ値が入ります。続けて [実行結果の判定](#実行結果の判定) のとおり端点を確かめてください。最適化した構造は `result_mep/segments/seg_NN/` にあります。

### 2. 反応物から段階的スキャンで経路を作る

ステージ 1 で SAM のメチル炭素（CS1）を GPP の C7 に近づけ（1.60 Å）、ステージ 2 で GPP の H11 を Glu186 の OE2 に移します（0.90 Å）。

```bash
pdb2reaction all -i 1.R.pdb -c 'SAM,GPP,MG' -l 'SAM:1,GPP:-3' \
    -s '[("CS1 SAM 320","GPP 321 C7",1.60)]' '[("GPP 321 H11","GLU 186 OE2",0.90)]' \
    --tsopt --thermo --out-dir ./result_scan
```

1 つのリテラルの中の目標は、同じステージで一緒に動きます。リテラルを並べると順に別のステージとして実行し、各ステージは前のステージの終わりの構造から始まります。各ステージの終わりの構造が MEP 探索の入力になります。`-s` は 1 回だけ書き、その後にすべてのリテラルを並べてください。反応の分け方は {ref}`反応の分け方を決める <ja-mechanism-split>` を参照してください。chain が空の PDB では、原子を残基名・残基番号・原子名の 3 つで順不同に指定します（`"CS1 SAM 320"`）。chain があるときは `A:SAM:320:CS1` と書きます。指定できる形はすべて {ref}`スキャンリスト仕様 <ja-scan-list-spec>` にあります。

### 3. TS 候補を確かめる（TS-only モード）

入力を 1 つにして `--tsopt` を付け、`-s` を付けないと、MEP 探索を省きます。

```bash
pdb2reaction all -i TS_candidate.pdb -c 'SAM,GPP,MG' -l 'SAM:1,GPP:-3' \
    --tsopt --thermo --dft
```

最適化した R・TS・P は `result_all/segments/seg_01/` に書き出されます。

### 4. 途中のセグメントから後処理をやり直す

プロセス停止後は、元のコマンドに `--resume` を付け、同じ `--out-dir` で再開します。完了したセグメントは保持し、最初の未完了セグメントを保存済みの HEI からやり直します。0.11.0 より前の版で実行した結果は再開できません。

セグメント N から後処理をやり直すときは、元のコマンドと同じ入力・抽出・経路・計算バックエンドのオプションと同じ `--out-dir` を指定し、`--resume-segment N` を足してください。`--precision-post` 以外の後処理のオプション（`--tsopt-max-cycles` など）は変えられます。全セグメントをまとめた DFT エネルギー図と DFT に基づくギブズエネルギー図は、全セグメントでエネルギーを決める DFT の設定が一致する場合に作成します。

```bash
pdb2reaction all -i 1.R.pdb 3.P.pdb -c 'SAM,GPP,MG' -l 'SAM:1,GPP:-3' \
    --tsopt --thermo --dft \
    --resume-segment 1 --out-dir ./result_mep
```

N より前のセグメントはそのまま残し、セグメント N 以降の後処理と、要約・エネルギー図を書き直します。

---

## 処理の仕組みと計算仕様

```text
全系の構造 (PDB / mmCIF / XYZ / GJF)
  ├─ (-c のとき) 活性部位モデルの抽出: extract
  │   └─ 活性部位モデル
  ├─ (1 構造 + -s のとき) 段階的スキャン: scan
  │   └─ 各ステージの終わりの構造 = 中間体
  ├─ MEP 探索: path-opt（デフォルト）または path-search（--refine-path）
  │   └─ mep_trj.xyz と energy_diagram_MEP.png
  └─ (--tsopt のとき) TS 最適化と IRC: tsopt → irc
      ├─ (--thermo のとき) 振動数と熱化学: freq
      └─ (--dft のとき) DFT 一点計算: dft
```

1. **入力の準備**: altloc（代替配置）を含む PDB では、残基ごとに平均の占有率が最も高いラベルを 1 つ選びます。元素の欄が空の PDB では、元素記号を補います。`-c` を指定すると、指定した残基のまわりの活性部位モデルを切り出し、切った結合をキャップ水素で埋めます。
2. **経路の作成**: まず入力構造を最適化します（`--preopt`）。`-s` を指定すると、段階的スキャンで中間体を作ります。続いて `path-opt` が、隣り合う構造の間の MEP を GSM（growing string method）か DMF（direct max flux）で求めます。`--refine-path` では、再帰的な `path-search` が経路を精密化し、結合が変わる所で反応段に分けます。各反応段の HEI がその段の TS 候補です。
3. **TS の最適化**（`--tsopt`）: 各 HEI をデフォルトでは RS-P-RFO（restricted-step partitioned rational function optimization）で最適化し、最後の Hessian から n_imag を求めます。
4. **IRC の追跡**: TS から EulerPC（Euler 予測子–修正子法）で IRC を両方向へたどり、両端を極小まで最適化します。これがそのセグメントの R と P になります。
5. **熱化学と DFT**: `--thermo` では R・TS・P で `freq` を実行してギブズエネルギーを求め、`--dft` では同じ構造で DFT 一点計算を行います。それぞれのエネルギー図も描きます。

`all` が TS から IRC へ進むのは、TS 最適化が収束し、最後の Hessian を計算でき、n_imag ≥ 1 のときだけです。

| TS の結果 | `all` の次の動作 |
| --- | --- |
| 収束、n_imag = 1 | IRC を実行し、IRC の両端を最適化します。 |
| 収束、n_imag ≥ 2 | 警告を出し、MEP の方向に最もよく合う虚振動（合うものが無ければ最も低い虚振動）に沿って IRC を実行します。結果は `partial` です。 |
| 収束、n_imag = 0 | IRC の前で止まります。 |
| 未収束（サイクル上限、または `--stop-plateau` で n_imag ≠ 1）、`--skip-final-freq` で収束後の振動解析を省略 | IRC の前で止まります。 |
| 最後の Hessian がエラーで失敗 | 実行全体が止まり（`execution_status` が `failed`、終了コード 1）、後のセグメントは処理しません。 |

IRC の前で止まったセグメントは IRC とその後の段を行わず、結果は `success` になりません。TS のファイルは `segments/seg_NN/ts/` に残ります。ほかのセグメントは後処理を続けます。`irc_plot_all.png` は全セグメントに IRC があるときだけ描きます。TS 最適化の終わり方の一覧は [`tsopt` の「TS の判定」](tsopt.md#ts-の判定) にあります。

端点の最適化が収束しない場合、結果は `partial` になり、そのセグメントは振動数と DFT の段を行いません。ほかのセグメントは後処理を続けます。`segments/seg_NN/endpoint_opt/` は確認用に残します。端点の最適化がエラーで失敗した場合は、エラーを `segments/seg_NN/endpoint_opt/failure.json` に記録し、そのセグメントは振動数と DFT の段の前で止まります。TS と IRC の構造は残ります。

---

## 実行結果の判定

TS 最適化が成功すると、反応モードの虚振動が 1 つ出ます（n_imag = 1）。IRC が収束しなくても、端点の最適化で狙った R と P に着けば、その結果は使えます。

結果は次の 3 か所で確かめます。

* **端末**: 各 TS 最適化は、虚振動 1 つで収束すると `[Imaginary modes] n=1 (...)` を出します。`====== Pipeline summary ======` の下に `Execution status:` と `Scientific status:` が出ます。結果が `success` でないときは、`RESULT WARNING:` の行に理由が出ます。
* **`summary.log`**: ヘッダーに `Pipeline mode`（`MEP`、`Scan`、`TS-only`）と 2 つのステータスが出ます。[1] は MEP の概要、[2] は各セグメントの MEP 上の障壁 ΔE‡・反応エネルギー ΔE・結合の変化、[3] は各セグメントの後処理で、`TS imaginary freq:` の下に n_imag が出ます。[4] はエネルギー図の表、[5] は出力のツリーです。最適化後の IRC 端点と対応する MEP 端点で結合の一致を確認できない場合は、[3] に警告と、見つかった結合の違いが出ます。
* **`summary.json`**: `scientific_status` には `success`・`partial`・`failed` のいずれかが、`scientific_status_reasons` にはその[理由](json-output.md#実行の完了と指定した段の完了)が入ります。各 TS の n_imag は `post_segments[].tsopt.n_imaginary_modes` です。
  * **`summary.json` の障壁**: `--tsopt` のとき、各セグメントの障壁は `post_segments[].mlip.barrier_kcal` で、最適化した TS と R の MLIP のエネルギー差です。`--thermo` と `--dft` のときは、`barrier_kcal` が `gibbs_mlip`・`dft`・`gibbs_dft_mlip` の下にもあります。`segments[].barrier_kcal` は TS 最適化の前の MEP 上の局所ピークと、その直前の局所極小（basin）のエネルギー差です。TS-only モードでは TS − R です。

`success` は、指定した段がすべて収束したことを示し、`--tsopt` のときはすべての TS が n_imag = 1 であることも意味します。端点が狙った R と P かは自分で確かめてください。`summary.log` の [2] の結合の変化と、`segments/seg_NN/seg_NN_reactant.*`・`seg_NN_product.*` の構造を、狙った R と P と比べます。n_imag が 1 でないときや、端点が狙いと違うときは {ref}`TS が得られないとき <ja-ts-search-fails>` を参照してください。

2 つの入力間の MEP に内部の局所ピークがない場合、`all` はその区間を作らず（障壁も TS 最適化も出しません）、`HEI is at an endpoint` と表示します。結果は理由 `endpoint_hei` の `partial` か `failed` になります。入力を見直すか中間体を加えてください。

---

## 主な出力ファイル

`all` は `--out-dir` に次のファイルを書き出します。

```text
result_all/
├─ summary.log                  # 結果の要約（テキスト）
├─ summary.json                 # 機械可読な結果（常に出力。all に --out-json はありません）
├─ mep_trj.xyz                  # 全セグメントの MEP 軌跡
├─ mep_trj.pdb                  # 同じ軌跡の PDB
├─ mep_trj.cif                  # 同じ軌跡の mmCIF（mmCIF 入力または大きな PDB 入力のとき）
├─ mep_w_ref.pdb                # MEP を全系の入力に重ねた構造（--write-ref-merge）
├─ energy_diagram_MEP.png       # 全セグメントの MEP のエネルギー
├─ energy_diagram_*_all.png     # 全セグメントの R → TS → P の図（--tsopt、--thermo、--dft）
├─ irc_plot_all.png             # 全セグメントの IRC のエネルギー（--tsopt）
├─ segments/
│  └─ seg_NN/                   # 反応の 1 段: seg_01, seg_02, ...
│     ├─ seg_NN_reactant.*      # 最適化した R・TS・P（入力と同じ形式、--tsopt）
│     ├─ seg_NN_ts.*
│     ├─ seg_NN_product.*
│     ├─ energy_diagram_*.png   # この段の R → TS → P の図
│     ├─ ts/                    # TS 最適化。vib/imag_*_trj.xyz は虚振動のアニメーション
│     ├─ irc/                   # IRC の軌跡と irc_plot.png
│     ├─ endpoint_opt/          # 端点の最適化（--dump のとき、または端点が収束しなかったか失敗したときに残る）
│     ├─ freq/{R,TS,P}/         # 振動数と熱化学（--thermo）
│     └─ dft/{R,TS,P}/          # DFT 一点計算（--dft）
└─ _work/                       # 途中のファイル（TS 候補の HEI を含む）
   ├─ models/                   # 抽出したモデル model_<入力名>.pdb（-c のとき）
   ├─ scan/                     # 段階的スキャン（-s のとき）
   └─ path_opt/                 # MEP 探索と hei_seg_NN.*（--refine-path のときは path_search/）
```

* **報告に使う構造**: `segments/seg_NN/seg_NN_reactant.*`・`seg_NN_ts.*`・`seg_NN_product.*` を使ってください。`seg_NN/` の下の各ディレクトリには、各段の計算のファイルが入っています。
* **TS-only モード**: MEP 探索が無いので、MEP のファイルと `_work/path_opt/` はありません。R・TS・P は `segments/seg_01/` に入ります。

エネルギー図のファイル名は手法を表します。

| ファイル名 | 生成されるとき | 内容 |
| --- | --- | --- |
| `energy_diagram_MEP.png` | MEP 探索の完了時 | 全セグメントの MEP のエネルギー |
| `energy_diagram_MLIP.png` | `--tsopt` | R → TS → P、MLIP のエネルギー |
| `energy_diagram_G_MLIP.png` | `--thermo` | R → TS → P、MLIP のギブズエネルギー |
| `energy_diagram_DFT.png` | `--dft` | R → TS → P、MLIP の構造での DFT のエネルギー |
| `energy_diagram_G_DFT_plus_MLIP.png` | `--dft` と `--thermo` | R → TS → P、DFT のエネルギーに MLIP の熱補正を足した値 |
| `energy_diagram_*_all.png` | `_all` の無い図と同じ | 全セグメントをまとめた同じ図（出力ディレクトリの直下） |
| `irc_plot.png`（`seg_NN/irc/` の中）、`irc_plot_all.png` | `--tsopt` | 1 つのセグメントと全セグメントの IRC のエネルギー |

図のエネルギーは、最初の状態（反応物）を基準にした kcal/mol です。

図の TS ラベル（TS1、TS2、…）の番号は、そのセグメント `seg_NN` の番号です。TS 最適化を行わない区間も番号を取るので、TS の番号は飛ぶことがあります（たとえば TS1 の次が TS3）。`--refine-path` を付けたときは結合が変わらない[ブリッジと配座変化の区間（kink）](path-search.md#処理の仕組みと計算仕様)が、付けないときは MEP の内部に局所ピークがない入力の組が、これに当たります。結合の変わらない区間にも虚振動 1 つの TS が要るときは、そのセグメントの最初と最後のフレーム（`summary.json` の `frame_start` と `frame_stop - 1`。0 始まりで、共有する始点が前のセグメントに属するときは `frame_start - 1`）を `mep_trj.xyz` から {ref}`取り出し <ja-trajectory-one-frame>`、`--refine-path` を付けずに `all --tsopt` にかけてください。

---

## 主な CLI オプション

| オプション | 引数の型 | デフォルト | 説明 |
| --- | --- | --- | --- |
| `-i, --input` | パス（複数可） | （必須） | 反応順に並べた 2 構造以上、または `-s` か `--tsopt` を付けた 1 構造（`.pdb`、`.cif`、`.xyz`、`.gjf`）。1 つの `-i` の後に並べるか、`-i` を繰り返す |
| `-c, --center` | 文字列 | `None` | 抽出の中心（通常は基質と触媒残基）。残基名（`'SAM,GPP'`）、残基 ID（`'A:123,B:456'`）、chain 付きの名前（`'A:SAM'`、`'A:SAM:123'`）。省略すると入力全体を使う |
| `-l, --ligand-charge` | 文字列 | `None` | 非標準残基の電荷（例: `'SAM:1,GPP:-3'`）、またはその合計（リガンドの総電荷）の数値。PDB/mmCIF 入力のみ |
| `-q, --charge` | 整数 | `None` | 系全体の総電荷。`-c` のときは抽出したモデルから求める。`-c` が無いときは、`-l`、YAML の `calc.charge`、`.gjf` 入力のどれも無ければ必須。明示すると求めた値より優先し、警告を出す |
| `-m, --multiplicity` | 整数 | `1` | スピン多重度（2S+1） |
| `-b, --backend` | 文字列 | `uma` | 計算バックエンド（`uma`, `orb`, `mace`, `aimnet2`, `dft`） |
| `--selection` | `rule` / `radius` | `rule` | `-c` の周りの残基の選び方（[残基を選ぶ規則](extract.md#残基を選ぶ規則)）。`-r`・`--radius-het2het`・`--exclude-backbone` のどれかを渡すと `radius` |
| `--max-atoms, --max` | 整数 | `500` | `--selection rule` でのモデルの最大の原子数（キャップ水素を含む） |
| `--min-atoms, --min` | 整数 | `0` | `--selection rule` でのモデルの最小の原子数 |
| `-r, --radius` | 浮動小数点数 | `2.6` | `--selection radius` での、中心原子からの抽出の半径（Å）。`0` では `-c` と `--selected-resn` の残基だけを残す |
| `--selected-resn` | 文字列 | `""` | 周りの残基は選ばずに入れる残基（`-c` と同じ形） |
| `-s, --scan-lists` | 文字列 | `None` | 1 構造の段階的スキャンの目標。1 つのリテラルが 1 ステージ（例: `'[("A:SAM:320:CS1","A:GPP:321:C7",1.60)]'`。書き方は {ref}`スキャンリスト仕様 <ja-scan-list-spec>`） |
| `--tsopt/--no-tsopt` | フラグ | `False` | 各セグメントの TS を最適化し、IRC を実行 |
| `--thermo/--no-thermo` | フラグ | `False` | R・TS・P の振動数と熱化学（`--tsopt` が必要） |
| `--dft/--no-dft` | フラグ | `False` | R・TS・P の DFT 一点計算（`--tsopt` が必要） |
| `--refine-path/--no-refine-path` | フラグ | `False` | 隣り合う組ごとの `path-opt` の代わりに、再帰的な `path-search` を実行 |
| `--mep-mode` | `gsm` / `dmf` | `gsm` | MEP の手法: GSM または DMF |
| `--opt-mode` | `grad` / `hess` | `grad` | 単一構造の最適化とスキャンのオプティマイザ: `grad` = L-BFGS、`hess` = RFO |
| `--opt-mode-post` | `grad` / `hess` | `hess`（コマンドラインに `--opt-mode` を書いたときはその値） | TS と IRC 後の端点のオプティマイザ: `grad` = TS は Dimer・端点は L-BFGS、`hess` = TS は RS-P-RFO・端点は RFO |
| `--preopt/--no-preopt` | フラグ | `True` | スキャンと MEP 探索の前に入力構造を最適化 |
| `--flatten/--no-flatten` | フラグ | `False` | TS 最適化の後に残った余分な虚振動を消す。R や P が、IRC で TS とつながらない別の極小へ移ることがあるので、IRC の端点の最適化には使わない |
| `--hess-device` | `auto` / `cuda` / `cpu` | `auto` | `tsopt`・`irc`・`freq` と端点の RFO 最適化で Hessian を保持し、行列演算を行うデバイス |
| `--stop-plateau/--no-stop-plateau` | フラグ | TS は `True`、端点は `False` | TS 最適化と端点最適化のプラトー停止を制御。TS 最適化では力の最大値・RMS 条件を満たした後に停止し、最後の Hessian で 1 次鞍点を検証する |
| `--tsopt-max-cycles` | 整数 | `100000` | TS 最適化のサイクル上限 |
| `--resume/--no-resume` | フラグ | `False` | 保存済みの MEP を使い、最初の未完了セグメントから再開 |
| `--resume-segment` | 整数 | `None` | `--out-dir` の MEP を使い、セグメント N から後処理をやり直す（例 4） |
| `--dry-run/--no-dry-run` | フラグ | `False` | 計算をせずにオプションを確かめ、計画を表示。`-c` のときは一時ディレクトリで抽出を行い、電荷を確かめる |
| `-o, --out-dir` | パス | `./result_all/` | 出力先ディレクトリ |

全オプションは `pdb2reaction all --help-advanced` か [自動生成のオプションの一覧（英語のみ）](../reference/commands/all.md) を参照してください。

> **補足:** YAML（`--config`）では、上の表のオプションに無い設定もできます。節とキーの一覧は [YAML 設定の一覧](yaml-reference.md) にあります。

---

## 使用上の注意点

* **`--dft` と `-b dft`**: 一緒には使えず、実行の始めにエラーで止まります。`-b dft` の計算の後に DFT の一点計算を足すときは、別のジョブで `pdb2reaction sp -b dft` か `pdb2reaction dft` を実行してください。
* **`--dft` の計算コスト**: 必要なメモリは構造・基底・汎関数・精度・ソフトウェアの構成で変わります。対象の計算ノードで代表的な構造を試し、最大メモリ使用量を見てください。大きなモデルでは、MLIP の計算を先に終え、DFT の一点計算を別のジョブで実行してください。
* **TS-only モードの R と P**: 最適化した後のエネルギーが高いほうの端点を反応物と呼びます（同じなら左の端）。端点の最適化が収束しなければ、IRC の端のエネルギーで決めます。R・P の名前、ファイル名、障壁、反応エネルギーはこのエネルギーの順に従うもので、化学的に分かった反応の向きではありません。P からの障壁は `barrier_kcal − delta_kcal` です。`summary.json` の `endpoint_assignment` にこの規則が記録され、`chemical_direction_known: false` となります。
* **TS-only モードの `summary.log`**: [1] は TS と IRC の概要で、[2] は最適化した TS と端点から求めます。
* **熱化学のファイル**: `all` は熱化学量を `thermoanalysis.yaml` から読むので、`--thermo` では [`--no-dump`](../reference/commands/all.md) を指定してもこのファイルを残します。
* **抽出の半径**: `-r 0` では半径による拡張を無効にし、`-c` と `--selected-resn` で選んだ残基からモデルを組みます。構造上の安全策として、ジスルフィド結合の相手や隣の残基の主鎖が加わることはあります。
* **`-c` を省いたとき**: 抽出を行わず、入力構造の全体を MEP 探索・`tsopt`・`freq`・`dft` に渡します。1 構造のときは、このときも `-s` か `--tsopt` が必要です。
* **入力の形式**: `-c` を使うときは PDB か mmCIF が必要です。`-c` が無いときは XYZ と GJF も使えます。1 回の実行のすべての構造は、同じ原子を同じ順に持つ必要があります。
* **電荷と多重度**: `-c` のときの総電荷は抽出したモデルの合計で、アミノ酸・イオン・水は組み込みの値、そのほかの残基は `-l` の値、`-l` に無い残基は 0 として数えます。`-c` が無いときは、入力に `-l` を当てて求めるか、`.gjf` のヘッダーから読みます。多重度は `-m`、無ければ `.gjf` のヘッダー、それも無ければ 1 です。詳しくは {ref}`電荷の指定 <ja-charge-specification>` を参照してください。
* **別々に用意した構造**: 入力構造を別々に用意すると、反応座標の外の構造の違いも障壁に入ります。障壁を読む前に構造を比べてください。組成が同じ 2 つの機構を比べるときは、両方の経路で共通の原子の集合と順序を使います。
* **`--write-ref-merge`**: 経路を元の全系の入力に重ねた構造を、確認用に書き出します。`mep_w_ref*` は出力ディレクトリの直下に、`hei_w_ref_seg_NN.pdb` は `_work/path_search/` に入ります。`--refine-path`、`-c`、PDB か mmCIF の入力が必要です。
* **`--resume-segment`**: `--tsopt` が必要で、`--dry-run` とは一緒に使えません。保存した入力と MEP がコマンドと合わないときは、エラーで止まります。`--calc-file` を使う場合は、計算器ファイルのパスと内容も元の実行時と同じにします。元の実行で計算器ファイルの照合情報が保存されている必要があります。
* **IRC の端点最適化**には、YAML の `opt` と、選んだ最適化器の設定（`lbfgs` または `rfo`）を使います。収束基準のデフォルトは `baker` です。`--thresh-post` を明示すると共通の収束基準を指定できます。共通設定と最適化器の設定の両方で異なる値を明示するとエラーになります。

### 変異体と野生型の比較

1 つの経路の中では、すべての構造が同じ原子を同じ順に持ちます。変異体と野生型（WT）では残基が違い、原子数も変わることが多いので、両者の全エネルギーをそのまま差し引くことはできません。代わりに、それぞれの系の中で求めた障壁を比べます。

`ΔΔG‡ = (G_TS − G_R)_mutant − (G_TS − G_R)_WT`

* 2 つのモデルで、選ぶ残基の位置と、境界・キャップの決め方をそろえ、狙った変異だけが違うようにします。別々に抽出すると、境界の残基が片方のモデルにだけ入ることがあるので、2 つの選択を比べてください。
* プロトン化の決め方、電荷の決め方、バックエンドとモデル、精度、拘束、熱化学の条件をそろえます。変異でプロトン化の状態や形式電荷が変わる場合は総電荷も違うので、両方に同じ `-q` を当てはめないでください。

2 つの実行は、入力と出力先のほかは同じオプションにします。R が化学的な反応物になるよう、それぞれの系の R と P を与えます（Endpoint モード）。`G_TS − G_R` は `post_segments[].gibbs_mlip.barrier_kcal` です。

```bash
pdb2reaction all -i wt_R.pdb wt_P.pdb -c 'SAM,GPP,MG' -l 'GPP:-3,SAM:1' --tsopt --thermo -o result_wt
pdb2reaction all -i mutant_R.pdb mutant_P.pdb -c 'SAM,GPP,MG' -l 'GPP:-3,SAM:1' --tsopt --thermo -o result_mutant
```

---

## 関連ドキュメント

* [extract](extract.md) — 活性部位モデルの抽出
* [scan](scan.md) — 距離・角度・二面角の段階的スキャン
* [path-opt](path-opt.md) — 2 構造の間の MEP（GSM / DMF）
* [path-search](path-search.md) — 経路を段に分ける再帰的な MEP 探索
* [tsopt](tsopt.md) — 遷移状態（TS）の構造最適化
* [irc](irc.md) — TS からの IRC
* [freq](freq.md) — 振動解析と熱化学
* [dft](dft.md) — DFT 一点計算
* [MLIP での TS 構造を DFT で検証する](dft-backend.md) — `-b dft` と `--dft`
* [反応機構を調べるコツ](mechanism-tips.md) — 反応の分け方、TS の確かめ方、TS が得られないときの対処
* [トラブルシューティング](troubleshooting.md) — 計算が失敗したとき
* [はじめに](getting-started.md) — 最短の実行と次に読むページ
