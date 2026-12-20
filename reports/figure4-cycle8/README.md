# Figure 4 · L=128 のC8本計算

既存のH2・C4・C6と同じ61走査条件・各100試料を再生成し、最大連結成分の内外で長さ8の単純閉路を数える。分子対の多重辺を1辺にまとめ、回転と周回方向の重複を除く。各試料の分子数、最大連結成分、H2、C4、C6を元データと照合してから試料別結果を保存する。

## VS Codeで実行

1. リポジトリのルートにある figure4-cycle8.code-workspace を開く。
2. ローカルの報告資料 ABSAW_report_figures_20261220.zip を展開せずに data/figure4-cycle8/reference.zip として置く。
3. Python 3.9以降で python -m pip install "matplotlib>=3.6,<4" "numpy>=1.22,<3" を実行する。図の日本語には Yu Gothic、Meiryo、Noto Sans CJK JP などが必要。
4. 多重結合設定に対応する AB-SAW の実行ファイル demo_network.exe を build フォルダに置く。ソースから作る場合は別の作業ツリーで codex/ab-saw-no-multiple-bonds を開き、そこで make build/demo_network を実行する。Linuxでは生成された build/demo_network を計算用ワークスペースの build にコピーする。このブランチのベースにある main の生成器は allow_multiple_bonds 設定に対応していない。
5. コマンドパレットから「Tasks: Run Task」→「Figure 4: run / resume C8 (6100 samples)」を選ぶ。

別の端末から同じ出力先に同時に起動すると、再開用ファイルが競合する。停止した場合は同じタスクで照合済みの試料を再利用する。実行ファイル・計数コード・入力の同一性をハッシュで確認する。並列度はタスクの --workers の値を変更する。

## 出力

data/figure4-cycle8/results/ に C8の試料別CSV、H2・C4・C6・C8の集計CSV、完成図 full/figure4_cycle_density.png とSVGを出力する。縦軸は領域内の分子数で割った閉路数、横軸は実測分子数密度、誤差棒は試料間の標準誤差。プレビューでは本計算と別のファイルに出力する。

試料データ、計算結果、実行ファイルはローカルで管理する。
