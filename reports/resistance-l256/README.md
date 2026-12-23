# AB-SAW 電気抵抗解析 L256

L192の本計算に使った軽量版を基に、系サイズを256に変更したランチャーです。
目標占有率0.10〜0.70を0.01刻み、各条件100試料（seed 3〜102）、計6,100試料を計算します。
出力の `actual_phi` が解析に使う実占有率です。

生成器と抵抗ソルバーは L192 と同じ
[コミット 0cf226696fdce8f275e4ac9cb98fcc7c3ffb6595](https://github.com/takakei510/tetra-peg-network/tree/0cf226696fdce8f275e4ac9cb98fcc7c3ffb6595)
を使います。腕の長さ5、A分子の生成確率0.5、x方向の両境界1層に電極、
各結合の抵抗1、電位差1の条件を引き継ぎます。
実行時に生成器の専用Git worktreeを準備します。

## デスクトップPCの WSL (Ubuntu) で実行

デスクトップPCの VS Code で Ubuntu の WSL ウィンドウを開き、統合ターミナルで実行します。
L256専用のフォルダへクローンします。2回目以降は既存のフォルダに移動します。

```bash
git clone --branch codex/resistance-l256 --single-branch \
  https://github.com/takakei510/tetra-peg-network.git "$HOME/tetra-peg-network-L256"
cd "$HOME/tetra-peg-network-L256"
python3 -m venv ~/.venvs/absaw-l256
source ~/.venvs/absaw-l256/bin/activate
python -m pip install numpy scipy
```

Git、Cコンパイラ、make、Python venvが必要です。
Ubuntuで不足している場合は `sudo apt install git build-essential python3-venv` で導入できます。
再開時は同じ仮想環境を使います。

最初に高占有率側の1条件を1並列で実行します。ここで計算する100試料も本計算に入ります。

```bash
runner="$PWD/reports/resistance-l256/run_resistance_L256_compact.py"
result_dir="$HOME/absaw-results/study-L256-compact"
mkdir -p "$result_dir"
set -o pipefail
python -u "$runner" --output "$result_dir" --phi-start 70 --phi-stop 70 --jobs 1 \
  2>&1 | tee -a "$result_dir/launcher.log"
```

残りの条件は、同じ出力先へ分割して実行できます。
ターミナルを開き直した場合は、リポジトリへ移動して仮想環境を有効にし、上記の `runner` と `result_dir` を設定します。
以下は2並列での例です。`--jobs` は同時に走らせる占有率条件の数です。
高占有率の実行中のメモリを見て調整してください。
同じ出力先では、前のコマンドが終了してから次を実行します。

```bash
for range in '10 29' '30 49' '50 69'; do
  read -r lo hi <<< "$range"
  python -u "$runner" --output "$result_dir" --phi-start "$lo" --phi-stop "$hi" --jobs 2 \
    2>&1 | tee -a "$result_dir/launcher.log" || break
done
```

中断した場合は同じ設定・出力先で該当区間を再実行します。
完了済み試料には既存結果を使います。失敗として記録された試料を再試行する場合は
`--retry-failed` を付けます。個別のログは `shards/phiXX/run.log` にあります。

## ノートPCへ持ち帰るファイル

- `resistance_samples.csv` — 試料ごとの抵抗、コンダクタンス、実占有率、計算状態
- `resistance_summary.csv` — 占有率条件ごとの集計
- `parallel-study.json` — 実行条件とコード・生成器の記録
- `shards/` — 試料の圧縮グラフ `graph.npz`、配置結果、実行ログ。ネットワークを使う再解析や再開に必要

CSVでの解析は先頭の3ファイルで行えます。グラフもノートPC側で再解析する場合は
`shards/` を含めてコピーしてください。
全区間の完了後、試料CSVがヘッダーを除いて6,100行あることと、
集計CSVで未完了や数値計算失敗の件数を確認します。
