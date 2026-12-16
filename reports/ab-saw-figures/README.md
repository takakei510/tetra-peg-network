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
| 1 目標占有率と末端結合率 | `01_bond_fraction` | `paired_samples.csv` |
| 2 末端結合率と最大連結成分割合 | `02_largest_component` | `paired_samples.csv` |
| 3 目標占有率と加重平均クラスターサイズ | `03_weighted_cluster` | `paired_samples.csv` |
| 4 最大連結成分内外のC4・C6密度 | `04_cycle_density` | `cycle46_samples.csv` |
| 5 末端結合率と最大連結成分の格子占有率 | `05_largest_volume_vs_bonding` | `paired_samples.csv` |

出力先の既定値は `reports/ab-saw-figures/figures/`。各図をPNGとSVGで保存する。

入力CSVは報告と同じ3サイズ・61占有率・各100試料を想定する。両表の試料キーの一致と、許可／禁止の対応を検査し、条件別に平均と標準誤差を求める。図4の密度は先に各試料で閉路数を領域内の分子数で割ってから平均する。図と入力CSVはGitに追加せず、作図コードと手順を管理する。

### 図5とサイズ別出力

図5の縦軸は、全格子点に占める最大成分の占有点の割合 S1。先生の定義 S1 = 21N1/L³ に合わせ、各試料で実占有率と P_max（N1/N）の積を求めてから平均する。横軸は条件ごとの平均末端結合率 p。図では両軸を%で表示し、横・縦の誤差棒はそれぞれの標準誤差。従来の図2の縦軸は全分子に占める最大成分の割合 P_max。

作図コマンドの末尾に `--separate` を付けると、並べた図に加えて図1・2・3・5をサイズ別に出力する。保存先は `figures/by_size/L32/`、`figures/by_size/L64/`、`figures/by_size/L128/`。単独図の縦軸はそのサイズのデータに合わせるため、目盛りを確認して図同士を比較する。図4はもともと L = 128 のみ。
