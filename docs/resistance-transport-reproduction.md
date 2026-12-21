# AB-SAWの貫通率とコンダクタンス

試料別CSVから、実占有率に対する電極間の貫通率とコンダクタンスを再作図します。

## Windows・VS Codeでの再作図

以下はPowerShellで実行できます。クローン済みの場合は、既存の作業に影響しないよう別フォルダに取得しても構いません。

~~~powershell
git clone --branch docs/resistance-japanese-comments https://github.com/takakei510/tetra-peg-network.git
cd tetra-peg-network
python -m pip install numpy matplotlib
python scripts/analysis/plot_resistance_transport.py "C:\path\to\study" ".\transport_figures" --quantity conductance
~~~

入力フォルダには、同じ実験の `resistance_samples.csv`、`settings.json`、`study.json` を置きます。入力データは共有された実験結果フォルダから取得してください。PNG、SVG、条件別集計CSV、試料数の記録が出力されます。WindowsではMS GothicやYu Gothicなど、利用可能な日本語フォントが選ばれます。

提出図を再現するときは、上のクローン後に `git checkout --detach dbd128547aa1c1032ce6e3bf55a5c3b480348fe4` を実行すると、作図コードの版を固定できます。

## 図とコード

- [試料別CSVの再集計と2図の作図](../scripts/analysis/plot_resistance_transport.py)では、各試料の実配置分子数 N から占有率 `21*N/L**3` を求めます。
- [電位・電流と実効コンダクタンスの計算](../scripts/analysis/analyze_resistance.py)は、両端面に固定電位を与え、枝電流と電極の総電流を求めます。
- [一括実験と元の集計](../scripts/analysis/resistance_study.py)は、試料ごとの抵抗網解析を実行し、試料別CSVを保存します。

図1の縦軸は、正常試料に占める貫通試料の割合（貫通率）です。提出図の各点は同じ条件の100試料から求めています。この観測割合は、モデル上の貫通確率の推定値です。提出図では貫通率を点で示し、信頼水準0.95のWilson信頼区間は集計CSVに保存します。図2は、`G_eff = I_total / ΔV` の全正常試料での算術平均を示します。誤差棒は標準誤差です。非貫通と電極接点なしの正常試料をゼロとし、計算失敗は件数を別に記録します。

無次元実効電気伝導率の図は、`--quantity conductivity` を指定すると出力できます。これは従来の既定値です。

## 格子点数と分子数で割ったコンダクタンス

```powershell
python scripts/analysis/plot_resistance_transport.py "C:\path\to\study" ".\normalized_conductance_figures" --quantity normalized-conductance
```

`conductance_per_lattice_site` はソルバーで求めた試料全体のコンダクタンスを格子点数 `L**3` で、`conductance_per_molecule` は実配置分子数 `N` で割った図です。横軸は実占有率 `phi=21*N/L**3` です。各点は全正常試料の算術平均を示し、誤差棒は標準誤差です。集計CSVの `conductance_per_site_mean`、`conductance_per_site_se`、`conductance_per_molecule_mean`、`conductance_per_molecule_se` にそれぞれ保存します。

`G_eff/N = (21/phi) * (G_eff/L**3)` なので、同じ実占有率でのサイズ間比較には共通の倍率がかかります。これらは格子点数と分子数による規格化です。幾何補正した電気伝導率の計算には電極間距離と断面積の比を使います。

## WSL・VS Codeで規格化した2図を再作図する

VS CodeでWSLに接続し、Ubuntuのターミナルで以下を実行します。初回は別ディレクトリにクローンします。

```bash
git clone --branch docs/resistance-japanese-comments https://github.com/takakei510/tetra-peg-network.git ~/tetra-peg-transport-normalized
cd ~/tetra-peg-transport-normalized
python3 -m venv .venv
source .venv/bin/activate
python -m pip install numpy matplotlib
```

Ubuntuにvenvや日本語フォントがない場合は、`sudo apt install python3-venv fonts-noto-cjk` で導入してください。作図スクリプトには生成済みの入力を渡します。入力フォルダには、同じ実験の `resistance_samples.csv`、`settings.json`、`study.json` の3ファイルを置いてください。入力をWSL内に置く場合は、たとえば以下のように実行します。

```bash
MPLBACKEND=Agg python scripts/analysis/plot_resistance_transport.py \
  "$HOME/ab-saw-data/resistance-study" "$PWD/normalized_conductance_figures" \
  --quantity normalized-conductance
```

Windowsにあるデータも読み込めます。たとえば `C:\Users\ユーザー名\Downloads\resistance-study` の場合、上の第1引数を `"/mnt/c/Users/ユーザー名/Downloads/resistance-study"` に変更してください。パスに空白や日本語がある場合も引用符で囲みます。実行後はVS Codeのエクスプローラーで出力フォルダを開くと、2図のPNG・SVGと集計CSVを確認できます。

## 系の一辺 L で割ったコンダクタンス

上と同じ入力フォルダとPython環境を使い、`--quantity conductance-per-L` を指定します。

```bash
MPLBACKEND=Agg python scripts/analysis/plot_resistance_transport.py \
  "$HOME/ab-saw-data/resistance-study" ./conductance_per_L_figures \
  --quantity conductance-per-L
```

出力は `conductance_per_L.png` と `conductance_per_L.svg` です。条件別CSVの `conductance_per_L_mean` と `conductance_per_L_se` は、非貫通試料を0として含めた \(G_{\mathrm{eff}}/L\) の算術平均と標準誤差です。
