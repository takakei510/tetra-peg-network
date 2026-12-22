# AB-SAW報告書（2026年12月21日）の作図データ

報告書の図2、図2補足、図4(a)〜(c)を、掲載した集計CSVから再作図できます。

- [作図コード](plot_report.py)
- [図に使用した集計CSV](plot_data.csv)

## VS CodeのWSLターミナルで実行する

```bash
git clone --branch codex/figure-report-20261221 https://github.com/takakei510/tetra-peg-network.git
cd tetra-peg-network
python3 -m venv .venv
source .venv/bin/activate
python -m pip install numpy matplotlib
python reports/figure-report-20261221/plot_report.py
```

既存の仮想環境がある場合は、それを有効にして実行してください。
出力先の既定値は report-figures-output です。図をPNGとSVGで保存します。
日本語フォントを指定する場合は --font にフォントファイルのパスを渡します。
WSLとWindowsでは、利用できる場合はメイリオを使います。

## 集計CSVの内容

| section | condition / series | x | y |
|---|---|---|---|
| figure2 | 多重結合の許可・禁止 / L | 末端結合率 | 最大連結成分割合 |
| figure2_peak | 多重結合の許可・禁止 / L | 平均クラスターサイズのピークに対応する末端結合率 | 空欄 |
| figure2_mean_field | 空欄 / 平均場試料の分子数 | 末端結合率 | 最大連結成分割合 |
| figure4_regions | 最大連結成分の内外 / 閉路種別 | 分子数密度 N/L³ | 該当領域の分子あたりの閉路数 |
| figure4_bond_axis | 空欄 | 分子数密度 N/L³ | 末端結合率 |
| figure4_total | 空欄 / 閉路種別 | 実占有率 21N/L³ | 全分子あたりの系全体の閉路数 |
| figure4_reference | cluster_peak_phi | 平均クラスターサイズのピークに対応する実占有率 | 空欄 |

誤差棒を示す系列の se は縦軸の標準誤差です。n は集計に用いた試料数です。
図4(c)のAB-SAWは71条件・配置完了7,096試料の集計です。
格子の閉路数の係数は [Micheletti, Marenduzzo & Orlandini（2011）の公開PDF 24ページ](https://arxiv.org/pdf/1103.4222#page=24)、
ボンドパーコレーションの臨界値は [Wang et al.（2013）](https://doi.org/10.1103/PhysRevE.87.052107) を参照しました。
