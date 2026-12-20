# AB-SAWの連結性と閉路の報告図

報告書の図1〜4を、試料ごとのCSVから再出力する。シミュレーションの再実行は不要。作図コードの更新はこのディレクトリで行う。

## VS Codeで実行する（Windows）

初めて取得する場合は、PowerShellで次を実行する。Python 3.10以上とGitを使用する。

```powershell
git clone --branch codex/report-figures https://github.com/takakei510/tetra-peg-network.git
cd tetra-peg-network
code .
```

既にクローン済みなら、リポジトリをVS Codeで開き、作業中の変更を確認してから `git fetch origin` と `git switch codex/report-figures` を実行する。ブランチ作成後は `git pull --ff-only` で更新できる。

### 初回だけ

VS CodeのターミナルをPowerShellにし、リポジトリのルートで実行する。

```powershell
py -3 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r reports/ab-saw-figures/requirements.txt
```

### 図を出力する

配布された `ABSAW_figures_code.zip` をダウンロードし、展開せずに指定する。下の例はWindowsのDownloadsに置いた場合。ZIP同梱の作図スクリプトは指定せず、このリポジトリのスクリプトを実行する。

```powershell
.\.venv\Scripts\python.exe reports/ab-saw-figures/plot_report_figures.py --archive "$env:USERPROFILE\Downloads\ABSAW_figures_code.zip" --font "C:/Windows/Fonts/YuGothM.ttc"
```

CSVを展開して使う場合は、`--archive` の代わりに `--data "CSVを置いたフォルダ"` を指定する。必要なファイルは `paired_samples.csv` と `cycle46_samples.csv`。日本語フォントが自動で見つかれば `--font` は省略できる。出力先を変える場合は `--output "出力フォルダ"` を指定する。

## 入力と出力

| 図 | ファイル名 | 入力CSV |
|---|---|---|
| 1 実占有率と末端結合率 | `01_bond_fraction` | `paired_samples.csv` |
| 2 末端結合率と最大連結成分割合 | `02_largest_component` | `paired_samples.csv` |
| 3 実占有率と平均クラスターサイズ | `03_weighted_cluster` | `paired_samples.csv` |
| 4 最大連結成分内外のC4・C6密度 | `04_cycle_density` | `cycle46_samples.csv` |
| 5 末端結合率と最大連結成分の格子占有率 | `05_largest_volume_vs_bonding` | `paired_samples.csv` |

出力先の既定値は `reports/ab-saw-figures/figures/`。各図をPNGとSVGで保存する。

入力CSVは報告と同じ3サイズ・61占有率・各100試料を想定する。両表の試料キーの一致と、許可／禁止の対応を検査し、条件別に平均と標準誤差を求める。目標占有率は試料の照合に使う。図1・3の横軸には試料ごとの実占有率 φ = 21N/L³ の条件平均を用いる。図4とその補足の横軸には、実際の分子数 N から計算した分子数密度 ρ = N/L³ の条件平均を用いる。図4では各試料で閉路数を領域内の分子数で割り、分子1個あたりの閉路数を求めてから条件内で平均する。図中の軸名は測定量の名前を示し、試料間平均と標準誤差の定義は本文で説明する。図と入力CSVはGitに追加せず、作図コードと手順を管理する。

### 図5とサイズ別出力

図5の縦軸は、全格子点に占める最大成分の占有点の割合 S1。先生の定義 S1 = 21N1/L³ に合わせ、各試料で実占有率と P_max（N1/N）の積を求めてから平均する。横軸は条件ごとの平均末端結合率 p。割合や結合率は0〜1の値で表示し、横・縦の誤差棒はそれぞれの標準誤差。従来の図2の縦軸は全分子に占める最大成分の割合 P_max。

作図コマンドの末尾に `--separate` を付けると、並べた図に加えて図1・2・3・5をサイズ別に出力する。保存先は `figures/by_size/L32/`、`figures/by_size/L64/`、`figures/by_size/L128/`。単独図の縦軸はそのサイズのデータに合わせるため、目盛りを確認して図同士を比較する。図4はもともと L = 128 のみ。

## ERATO公開シンポ資料のトレース

資料は水高将吾「Tetra-PEG型SAWネットワークのゲル化転移」（2026年7月22日）。以下の番号はPDFのページ順。

| 頁 | 今回の出力 | 元データと読み方 |
|---|---|---|
| 5・6 | `05_06_largest_component_views` | 同じ試料の最大成分を実座標と分子グラフで並べる。右はA/Bで分けた模式配置で、同一分子対の結合を1辺にまとめる。左は成立した末端結合をすべて描く。 |
| 7 | `07_ab_mean_field` | スライドの4腕AB平均場。Aの比率をrとして、pA = p/(2r)、pB = p/[2(1−r)]。閾値は (2/3)√(r(1−r))。末端消費数がA/Bで等しいので p ≤ 2 min(r, 1−r)。閾値が到達可能な混合比0.1〜0.9を表示。 |
| 8 | `08_ab_saw_vs_mean_field_r050` | 既存の等混合・多重結合許可試料と r=0.5 の平均場を、全分子を分母とする成分割合で比較。先生の r=0.3 の計算例と比較するには、新しいAB-SAW試料が必要。 |
| 10 | `10_before_finite_size_scaling` | 既存の3サイズ。実占有率×P_maxで定義したS1と、最大成分を1個除く平均クラスターサイズをp軸で表示。各点は同一の目標占有率における試料平均、縦の誤差棒は標準誤差。スケーリング前の確認図。 |

VS CodeのWSLターミナルで、リポジトリのルートから次を実行する。追加データを指定しない場合は7頁の理論図のみを出力する。

```bash
python reports/ab-saw-figures/plot_erato_trace.py \
  --demo-structure \
  --paired-samples "/mnt/c/Users/takak/Documents/ChatGPT/ネットワーク科学・複雑ネットワーク/slides/paired_samples.csv" \
  --font "/mnt/c/Windows/Fonts/YuGothM.ttc"
```

出力先は `reports/ab-saw-figures/figures/erato_trace/`。 `--demo-structure` はリポジトリ付属の小規模な可視化用試料を使う。先生の図の占有率や成分サイズで可視化する場合は、このオプションを外し、同じ試料の `--trajectories PATH` と `--bonds PATH` を指定する。

10頁のデータ崩壊は、臨界点と指数を確認後に `--scaling PC BETA GAMMA NU` を追加すると作図できる。必要なら `--p-window P_MIN P_MAX` で変換前のpの表示範囲を指定する。利用する測定量はS1と最大成分を1個除く平均クラスターサイズ。横軸は (p−pc)L^(1/ν)、縦軸はそれぞれ S1 L^(β/ν)、Sfin L^(−γ/ν)。与えた値での表示であり、フィットや普遍性の判定は行わない。

9頁・補足の相境界には混合比を変えた試料が要る。11・12頁の次数保存ランダム化と平均残り結合数には、A/B別の結合次数分布と混合比ごとの臨界点の推定が必要。7頁の平均場の閾値曲線だけから、AB-SAWの相境界は求まらない。

## AB平均場の試料生成（VS Code）

4腕AB平均場の理論曲線とは別に、有限個の分子を使った平均場ネットワークの試料を生成できる。リポジトリのルートで、設定ファイルを指定して実行する。Pythonの標準ライブラリだけで動く。

```bash
python scripts/run_ab_mean_field.py --config configs/experiments/ab-mean-field.json
```

初期設定は5,000分子、混合比0.3・0.5、末端結合率9点、各20試料で計360試料。条件を変えるときはconfigを複製して次の項目を編集し、実行時にそのファイルを指定する。

各条件100試料の設定も用意してある。次のコマンドはVS CodeのWSLターミナルで6並列にし、18条件で計1,800試料を生成する。

```bash
python scripts/run_ab_mean_field.py \
  --config configs/experiments/ab-mean-field-100.json \
  --workers 6
```

条件単位に最大6プロセスで計算し、1つの実行フォルダへ集約する。並列数はseedやCSVの行順を変えない。試料ごとの結合一覧を保存する設定では `--workers 1` を使う。

100試料の既存結果を活かして末端結合率の範囲を広げるには、`--config` に次のファイルを順に指定する。既存18条件はどちらにも含めていない。

- `configs/experiments/ab-mean-field-extend-common.json`：r=0.3・0.5共通でp=0を追加し、p=0.30〜0.36を既存点と合わせて0.005刻みにする。追加46条件・4,600試料。
- `configs/experiments/ab-mean-field-extend-r050.json`：r=0.5だけをp=0.65〜1.00まで広げる。追加8条件・800試料。r=0.3の上限はp=0.60。

3回分を合わせると72条件・7,200試料になる。2つの追加実行を同時に開始すると最大12ワーカーになるため、PCで6並列に抑えるときは順に実行する。

| 設定 | 意味 |
|---|---|
| `model` | 平均場ランナーの識別子 `ab_mean_field` |
| `molecule_counts` | 全分子数Nのリスト。格子サイズLは使わない |
| `mixing_ratios` | Aの混合比rのリスト。A分子数を整数に丸め、実際の混合比も出力する |
| `target_ps` | 全末端結合率pの設定値のリスト。結合本数は floor(2Np)。有限試料でA/B各末端数を超える条件はエラー |
| `samples_per_condition`, `seed` | 各条件の試料数と基準seed |
| `save_bonds` | true にすると試料ごとの末端結合を `bonds.csv.gz` に出力 |

成立結合数と同じ本数の末端をA側・B側から一様に非復元抽出し、無作為に1対1で対応させる。同じ分子対の多重結合を許可する。試料の各腕を独立に選ぶ理論モデルに対して、有限系で結合本数を固定した実装である。空間座標や分子配置の排除条件は使わない。横軸のpは入力から決まるので、AB-SAWのように格子占有率を設定してpを測る実験とは制御変数が異なる。比較に使う成分割合は共通の `Pmax = N1/N`。

結果は `data/ab-mean-field/<実行時刻>/` に保存する。`samples.csv` は1試料1行で実際のp、A/B別末端結合率、最大・第2成分、Pmax、平均クラスターサイズを出力する。`summary.csv` は1条件1行で平均・SE・有効試料数を出す。保存した `config.json` と `run_metadata.json` で実行条件を確認できる。別の保存先を使うなら、まだ存在しないパスを `--output` で指定する。

AB-SAWの空間シミュレーションは従来のC版とその設定で実行する。平均場ランナーはAB-SAWの設定ファイルを読み込まない。

### 平均場試料を資料7・8頁の図に重ねる

`plot_mean_field_samples.py` は平均場ランナーの `summary.csv` を1本以上受け取る。ファイル名は任意。複数の実行結果を追加するときは、同じ N・目標混合比・目標結合率の条件を重複して指定できない。

```bash
python reports/ab-saw-figures/plot_mean_field_samples.py \
  --summary "data/ab-mean-field/先の実行日時/summary.csv" "data/ab-mean-field/高結合率側の実行日時/summary.csv" \
  --ab-saw-paired "/mnt/c/Users/takak/Documents/ChatGPT/ネットワーク科学・複雑ネットワーク/slides/paired_samples.csv" \
  --font "/mnt/c/Windows/Fonts/YuGothM.ttc"
```

- `07_mean_field_theory_and_samples`：資料7頁の臨界曲線と、(p) に対する巨大成分割合の理論曲線・有限試料の最大成分割合。(r=0.3) の理論は (p=0.60) まで。
- `08_ab_saw_vs_mean_field_with_samples_r050`：`--ab-saw-paired` を指定すると出力。等混合・多重結合許可のAB-SAW、同混合比の平均場理論と平均場試料を、全分子を分母とした割合で比べる。平均場試料はAB-SAWのpの測定範囲内に表示する。資料のr=0.3の比較には同混合比のAB-SAWデータが必要。

点は条件ごとの平均。縦の誤差棒は標準誤差。平均場の点には `Pmax_mean` と `Pmax_se` を使う。出力は `reports/ab-saw-figures/figures/erato_trace/` のPNGとSVG。


### 混合比と臨界末端結合率（資料8頁右）

`plot_critical_conversion_vs_mixing_ratio.py` は、平均場の理論曲線とAB-SAW試料の有限サイズピークを同じ図に描く。`--paired` に実行設定の混合比と比較用試料CSVを指定する。

```bash
project="/mnt/c/Users/takak/Documents/ChatGPT/ネットワーク科学・複雑ネットワーク"
python reports/ab-saw-figures/plot_critical_conversion_vs_mixing_ratio.py \
  --paired 0.5 "$project/slides/paired_samples.csv" \
  --font "/mnt/c/Windows/Fonts/YuGothM.ttc"
```

サイズ・目標占有率ごとに、多重結合許可の `cluster_weighted_excl_one_allow` を試料間で平均する。その平均が最大の測定点を選び、同じ測定点での `p_allow` の平均をプロットする。走査端や同率の最大値は、ピーク位置を確定できないためエラーにする。縦軸の値は有限サイズのピーク位置であり、無限サイズの臨界点には外挿していない。

別の混合比で同じ列構成の試料CSVを取得したら、混合比とパスの組を `--paired` で追加できる。出力は `figures/erato_trace/08_critical_conversion_vs_mixing_ratio.{png,svg}`。

## AB-SAWの混合比走査（資料8頁右）

等混合の既存データに加えるため、既存のC版 `demo_network` を多重結合許可のまま実行する。パイロット設定は混合比0.3、0.4、L=64、128、目標占有率0.30〜0.70（0.04刻み）、各条件20試料（計880試料）。混合比はC版のA型選択確率で、試料ごとの実混合比も保存する。ピークを挟む濃度範囲を確認した後、必要な濃度域を細かく測る。

```bash
make build/demo_network
python scripts/run_ab_saw_mixing.py --workers 6 --output data/ab-saw-mixing/pilot
```

試料のseedは混合比・サイズ・目標占有率・試料番号から生成し、繰り返し実行や並列数の変更で変わらない。既存の等混合試料とのseed対応は想定していない。実行中は試料ごとのJSONを保存する。中断後は同じコマンドで再開できる。設定・C実行ファイル・集計コードを変更した実行は別の出力先を指定する。完了時に `samples_r0.3.csv` と `samples_r0.4.csv` を作る。各行に分子数、結合率、最大・第2成分、最大成分を1個除いた平均クラスターサイズを記録する。

各サイズでピークが測定範囲に収まったら、等混合の既存CSVも重ねて作図する。

```bash
project="/mnt/c/Users/takak/Documents/ChatGPT/ネットワーク科学・複雑ネットワーク"
python reports/ab-saw-figures/plot_critical_conversion_vs_mixing_ratio.py \
  --paired 0.3 data/ab-saw-mixing/pilot/samples_r0.3.csv \
  --paired 0.4 data/ab-saw-mixing/pilot/samples_r0.4.csv \
  --paired 0.5 "$project/slides/paired_samples.csv" \
  --font "/mnt/c/Windows/Fonts/YuGothM.ttc" \
  --output data/ab-saw-mixing/pilot/figures
```



### 各条件100試料の細密走査

パイロットで得られたピークの周辺を0.01刻みで走査する。`sweeps` は混合比とサイズごとに別の目標占有率を設定する形式。

| 混合比 | L=64 | L=128 |
| --- | --- | --- |
| 0.3 | 0.50〜0.58 | 0.46〜0.54 |
| 0.4 | 0.42〜0.50 | 0.42〜0.50 |

36条件×100試料。パイロットと異なるseed名前空間・保存先で生成し、既存の `r=0.5` は作図時に再利用する。試料CSVと途中結果は指定した出力先に保存する。

```bash
make build/demo_network
python scripts/run_ab_saw_mixing.py \
  --config configs/experiments/ab-saw-mixing-fine.json \
  --workers 6 \
  --output data/ab-saw-mixing/fine-100
```

作図には上記のパイロット用コマンドの `data/ab-saw-mixing/pilot` を `data/ab-saw-mixing/fine-100` に置き換える。ピークが走査端に出た場合は、端の外側に目標占有率を追加してピークを挟めるか確認する。



### 資料8頁右に近い体裁と混合比全域の予備走査

単一の格子サイズを描くには、作図コマンドに `--reference-size 128` を加える。平均場を破線、観測点とその間を結ぶ線を赤で表示し、別名の `08_critical_conversion_vs_mixing_ratio_reference.{png,svg}` を出力する。

既測定の0.30、0.40、0.50に加え、0.20、0.25、0.35、0.45、0.55、0.60、0.65、0.70、0.75、0.80を L=128 で予備走査する。目標占有率0.38〜0.74を0.04刻み、各条件20試料に設定し、各混合比でピークを挟める範囲を探す。

```bash
make build/demo_network
python scripts/run_ab_saw_mixing.py \
  --config configs/experiments/ab-saw-mixing-arc-pilot.json \
  --workers 6 --output data/ab-saw-mixing/arc-pilot
```

予備走査の全点を一度に確認するには、既存3件の `--paired` を含むコマンドを次のように実行する。走査端に最大値がある条件は、最大値の目標占有率をログに表示する。

```bash
project="/mnt/c/Users/takak/Documents/ChatGPT/ネットワーク科学・複雑ネットワーク"
fine=data/ab-saw-mixing/fine-100
arc=data/ab-saw-mixing/arc-pilot
extra=()
for csv in "$arc"/samples_r*.csv; do
  name=${csv##*/}
  ratio=${name#samples_r}
  extra+=(--paired "${ratio%.csv}" "$csv")
done
python reports/ab-saw-figures/plot_critical_conversion_vs_mixing_ratio.py \
  --paired 0.3 "$fine/samples_r0.3.csv" \
  --paired 0.4 "$fine/samples_r0.4.csv" \
  --paired 0.5 "$project/slides/paired_samples.csv" \
  "${extra[@]}" --reference-size 128 --skip-unbracketed \
  --font "/mnt/c/Windows/Fonts/YuGothM.ttc" --output "$arc/figures"
```



### 混合比を0.01刻みにした細密走査

`ab-saw-mixing-dense.json` は L=128、混合比0.20〜0.80を0.01刻みで測る。既測定の混合比では観測されたピーク占有率を中心とし、追加する混合比では隣り合う既測定ピークの目標占有率を直線で結んで走査窓の中心を決める。各中心の前後0.04を占有率0.01刻みで測る。直線で決めるのは走査窓だけで、作図に使うピーク値は各混合比で独立に測定する。

各条件100試料、61混合比×9占有率で計54,900試料。20試料と100試料の系列を混ぜず、全条件を新しいseed名前空間で実行する。中断後は同じコマンドで試料単位の途中結果から再開できる。

```bash
make build/demo_network
python scripts/run_ab_saw_mixing.py \
  --config configs/experiments/ab-saw-mixing-dense.json \
  --workers 6 --output data/ab-saw-mixing/dense-100
```

完了後、VS Codeで計算に使ったWSL環境のリポジトリを開き、統合ターミナルで次を実行する。作図用のPython環境にMatplotlibが入っていなければ、先に `python3 -m pip install -r reports/ab-saw-figures/requirements.txt` を実行する。

```bash
python3 reports/ab-saw-figures/plot_critical_conversion_vs_mixing_ratio.py \
  --samples-dir data/ab-saw-mixing/dense-100 \
  --reference-size 128 --both --skip-unbracketed \
  --font /mnt/c/Windows/Fonts/YuGothM.ttc \
  --output data/ab-saw-mixing/dense-100/figures
```

`--samples-dir` は指定フォルダ直下の `samples_r*.csv` を読み込む。図8・9をPNGとSVGで出力し、読み込んだ混合比のうち何点を作図したかを表示する。この細密走査では読み込んだ混合比は61点になる。日本語フォントがPython実行環境に登録済みなら `--font` は省略できる。

`作図から除外` と表示された混合比では、占有率の走査端または同率の測定点で平均クラスターサイズが最大になっている。ログの占有率を基に必要な側の走査を追加する。



### ピーク占有率と混合比・末端結合率（資料9頁）

資料8頁の `--reference-size 128` を指定した作図コマンドに `--occupancy-panels` を追加すると、資料9頁のAB-SAWの2パネルを出力する。横軸は、平均加重クラスターサイズが最大になる目標占有率の条件で、実占有率を試料間平均した値。左図は全混合比について縦軸に目標混合比を、右図は資料と同じく標準表示で r≤0.5 の条件について縦軸に同じ試料の平均全末端結合率を置く。

予備走査の10本と既存の3本を使う作図コマンド、および細密走査の61本を使うコマンドの両方で利用できる。出力ファイル名は `09_peak_occupancy_mixing_ratio_and_conversion.{png,svg}`。ピーク位置は有限サイズの転移指標として表示する。相の分類と実験系の挿入図には別途データが必要。
