# 波動関数の読み方：6 つの解析

[English](WAVEFUNCTION_ANALYSIS.md)

`.wfn`・`.wfx` ファイルには、計算で得た占有軌道が入っており、そこから電子密度が求まります。MoleditPy にはこのファイルを読むプラグインが 6 つあり、それぞれ別の問いに答えます。このページでは、何が表示され、どう読むかを説明します。プラグインの選び方、ファイルの作り方、設定は Wiki の[波動関数解析ガイド](https://github.com/HiroYokoyama/moleditpy-plugins/wiki/Wavefunction-Analysis-JP)を見てください。

| 知りたいこと | 量 | プラグイン | ダウンロード |
| :--- | :--- | :--- | :--- |
| どの原子が、どのように結合しているか | ρ の臨界点 | QTAIM Analyzer | [ダウンロード](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=QTAIM%20Analyzer) |
| 弱い相互作用はどこにあるか | RDG（reduced density gradient） | NCI Analyzer | [ダウンロード](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=NCI%20Analyzer) |
| 2 つの部分はどこで相互作用しているか | δg_inter | IGMH Analyzer | [ダウンロード](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=IGMH%20Analyzer) |
| 電荷や極性基はどこに近づくか | 静電ポテンシャル（ESP） | ESP Analyzer | [ダウンロード](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=ESP%20Analyzer) |
| 結合・孤立電子対・殻はどこにあるか | 電子局在化関数（ELF） | ELF Analyzer | [ダウンロード](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=ELF%20Analyzer) |
| どの原子が反応するか | 福井関数、デュアル記述子 | Fukui Function Analyzer | [ダウンロード](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=Fukui%20Function%20Analyzer) |

右端の列のリンクで Plugin Explorer が開き、最新版をダウンロードできます。[Plugin Installer](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=Plugin%20Installer) を使えば、MoleditPy の中からインストールと更新ができます。

単位は、特に書かない限り原子単位です。以下の数値は、各プラグインのサンプルファイルから得たものです。

## 1. QTAIM：電子密度のトポロジーから見る結合

![キュバンの臨界点とボンドパス](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_qtaim_analyzer/main/img/qtaim_analyzer.png)

*キュバン：結合臨界点 20 個（緑）、環臨界点 6 個（赤）、かご臨界点 1 個（青）。*

臨界点は、ρ の勾配がゼロになる点です [1]。結合臨界点は結合した 2 原子を結ぶ経路の上に、環臨界点は環の中に、かご臨界点はかごの中にあります。結合臨界点での値から、結合の種類がわかります。

| | 共有結合 | 閉殻相互作用（イオン結合、水素結合、ファンデルワールス） |
| :--- | :--- | :--- |
| ρ | 大きい | 小さい |
| ∇²ρ | ふつう負 | 正 |
| H | 負 | ほぼゼロか正 |
| \|V\|/G | 2 より大きい | 1 より小さい |
| 水二量体の O–H | ρ = 0.374、∇²ρ = −2.69、\|V\|/G = 11.5 | |
| 水二量体の O···H | | ρ = 0.022、∇²ρ = +0.096、\|V\|/G = 0.84 |

境目の値は局所ビリアル定理から決まります。\|V\|/G が 1 を超えると H が負に、2 を超えると ∇²ρ が負になります。1〜2 は閉殻相互作用から共有結合へ移る領域で [8]、強い水素結合や多くの金属–配位子結合がこれに当たります。極性の強い結合では∇²ρ が正になることもあるので、複数の値を合わせて判断してください。ボンドパスは密度の高い道筋を示すもので、それだけで安定化相互作用があるとは言えません。

原子の領域（ベイスン）で積分すると電荷が得られます。非局在化指標は 2 原子が共有する電子数で、無極性の単結合で約 1、極性があるとそれより小さくなります。計算方法は [How the Critical Points and Basins Are Calculated](AIM_CALCULATION.md)（英語）にあります。

## 2. NCI：系全体の弱い相互作用

![積み重なったアデニン–チミン対の NCI 等値面](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_nci_analyzer/main/img/nci_3d.png)

*積み重なった 2 組のアデニン–チミン対：水素結合は青、スタッキングは緑、環内部のひずみは赤。*

RDG は、相互作用する原子の間で小さくなります。これは共有結合でも弱い接触でも同じです [2]。弱い接触では密度が低いので、密度のカットオフ（0.05）で弱い接触だけを残します。等値面がその場所を示し、色はρ にヘッセ行列の第 2 固有値 λ₂ の符号を付けた値を示します。

| 色 | sign(λ₂)ρ | 意味 |
| :--- | :--- | :--- |
| 青 | はっきり負 | 水素結合などの強い引力 |
| 緑 | ゼロ付近 | ファンデルワールス接触、スタッキング |
| 赤 | はっきり正 | 立体反発、環の中心 |

散布図では、相互作用の 1 つ 1 つが、RDG の小さい所まで伸びる「スパイク」になります。スパイクの横軸の位置が強さの目安です。色は指定した範囲で変わるので、図どうしは同じ範囲で比べてください。

## 3. IGMH：指定したフラグメント間の相互作用

![積み重なったアデニン–チミン対の IGMH 等値面](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_igmh_analyzer/main/img/igmh_3d.png)

*同じ系で 4 分子をそれぞれフラグメントにした例。分子間の相互作用だけが残ります。*

IGMH は、系全体の密度勾配と、Hirshfeld 分割で得た各部分の密度勾配を比べます [3]。δg_inter は異なるフラグメントの原子どうしが、δg_intra は同じフラグメントの原子どうしが相互作用する場所で大きくなります。NCI と違って両者を分けられるので、分子内の接触が図に混ざりません。色の意味は NCI と同じです。表には各原子の寄与が出ます。

δg は、各部分の密度勾配がどれだけ打ち消し合うかの尺度で、エネルギーではありません。

## 4. ESP：近づいてくる分子が感じるもの

![ベンゼンの電子密度面上の ESP](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_esp_analyzer/main/img/esp_3d.png)

*ベンゼン、ρ = 0.001：環の上は負（−20.6 kcal/mol）、水素は正（+14.6 kcal/mol）。*

静電ポテンシャルは、分子をそのままにして正の単位電荷をその点に置いたときのエネルギーです。ふつうは ρ = 0.001 a.u. の面上で表示します [4]。

- **極小（V_min）** は孤立電子対や π 電子系にあり、陽イオンや水素結合ドナーを引きつけます。
- **極大（V_max）** は酸性の水素や σ ホール（たとえば C–I 結合の延長上）にあります。
- 表には面積と、正・負それぞれの平均と分散が出ます。溶解度や沸点などの物性との相関に使われる値です [9]。

イオンでは面全体が同じ符号になることがあり、その場合は面上での差だけに意味があります。ほかの図と比べるときは、色の向きを確かめてください。このプラグインの既定は、赤が負です。

## 5. ELF：電子が局在する場所

![ベンゼンの ELF 等値面](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_elf_analyzer/main/img/elf_3d.png)

*ベンゼン、ELF = 0.80：外側が C–H 結合、環の上が C–C 結合。*

![ベンゼンの分子面での ELF](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_elf_analyzer/main/img/elf_2d.png)

*同じ関数を環の面で見たもの。*

ELF は 0〜1 の値をとります [5]。1 に近い所では電子対がよく局在しており、内殻・結合・孤立電子対に当たります。0.5 は一様な電子ガスの値です。低い所が、殻や領域の境目になります。

ELF が表すのは局在の度合いで、電子の数ではありません。原子から遠い場所では、電子がほとんどなくても 1 に近づくことがあります。このような離れた殻に化学的な意味はなく、3D 表示では除いています。

## 6. 福井関数：分子が反応する場所

![ホルムアルデヒドのデュアル記述子](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_fukui_analyzer/main/img/fukui_3d.png)

*ホルムアルデヒド、デュアル記述子 Δf = ±0.005：正が青、負が赤。*

福井関数は、構造を固定したまま電子数を変えたときに、電子密度がどう変わるかを表します [6]。定義は微分ですが、このプラグインでは一般的な近似として、電子 1 個分の差を使います。そのため、2 つまたは 3 つの状態のファイルが必要です。

| 関数 | 差 | 大きい所を攻撃するもの |
| :--- | :--- | :--- |
| f⁺ | ρ(N+1) − ρ(N) | 求核剤 |
| f⁻ | ρ(N) − ρ(N−1) | 求電子剤 |
| f⁰ | (f⁺ + f⁻)/2 | ラジカル |
| Δf | f⁺ − f⁻ | 正なら求核剤、負なら求電子剤 [7] |

ホルムアルデヒドの原子ごとの値は、C で f⁺ = 0.41、Δf = +0.24、O で f⁻ = 0.47、Δf = −0.19 です。求核剤は炭素に付加し、H⁺ などの求電子剤は酸素に結合することに対応します。

これらの値が表すのは、フロンティア軌道の密度が支配する反応の最初の段階です。電荷、立体障害、溶媒の効果は含みません。

## 7. 組み合わせて使う

- **水素結合・スタッキング：** NCI か IGMH で場所を見て、QTAIM の結合臨界点の ρ を比較用の数値にします。
- **ハロゲン結合：** 単独の分子の σ ホールを ESP で、錯体での接触を IGMH か NCI で見ます。
- **珍しい結合：** ρ・∇²ρ・非局在化指標を QTAIM で、電子対の位置を ELF で見ます。
- **反応性：** 遠くからの接近は ESP、軌道支配の部分は福井関数で見ます。

どの量もエネルギーではありません。相互作用の強さを論じるときは、相互作用エネルギーも計算してください。

## リポジトリ

ソースコード、サンプルファイル、Multiwfn との比較は各リポジトリにあります。不具合は、そこの Issue で報告できます。

- [QTAIM Analyzer](https://github.com/HiroYokoyama/moleditpy_qtaim_analyzer)
- [NCI Analyzer](https://github.com/HiroYokoyama/moleditpy_nci_analyzer)
- [IGMH Analyzer](https://github.com/HiroYokoyama/moleditpy_igmh_analyzer)
- [ESP Analyzer](https://github.com/HiroYokoyama/moleditpy_esp_analyzer)
- [ELF Analyzer](https://github.com/HiroYokoyama/moleditpy_elf_analyzer)
- [Fukui Function Analyzer](https://github.com/HiroYokoyama/moleditpy_fukui_analyzer)
- [WFN/WFX Opener](https://github.com/HiroYokoyama/moleditpy_wfn_opener)

## 参考文献

1. R. F. W. Bader, *Chem. Rev.* **1991**, 91, 893. [doi:10.1021/cr00005a013](https://doi.org/10.1021/cr00005a013)
2. E. R. Johnson, S. Keinan, P. Mori-Sánchez, J. Contreras-García, A. J. Cohen, W. Yang, *J. Am. Chem. Soc.* **2010**, 132, 6498. [doi:10.1021/ja100936w](https://doi.org/10.1021/ja100936w)
3. T. Lu, Q. Chen, *J. Comput. Chem.* **2022**, 43, 539. [doi:10.1002/jcc.26812](https://doi.org/10.1002/jcc.26812)
4. J. S. Murray, P. Politzer, *WIREs Comput. Mol. Sci.* **2011**, 1, 153. [doi:10.1002/wcms.19](https://doi.org/10.1002/wcms.19)
5. A. D. Becke, K. E. Edgecombe, *J. Chem. Phys.* **1990**, 92, 5397. [doi:10.1063/1.458517](https://doi.org/10.1063/1.458517)
6. R. G. Parr, W. Yang, *J. Am. Chem. Soc.* **1984**, 106, 4049. [doi:10.1021/ja00326a036](https://doi.org/10.1021/ja00326a036)
7. C. Morell, A. Grand, A. Toro-Labbé, *J. Phys. Chem. A* **2005**, 109, 205. [doi:10.1021/jp046577a](https://doi.org/10.1021/jp046577a)
8. E. Espinosa, I. Alkorta, J. Elguero, E. Molins, *J. Chem. Phys.* **2002**, 117, 5529. [doi:10.1063/1.1501133](https://doi.org/10.1063/1.1501133)
9. J. S. Murray, K. E. Riley, T. Brinck, *Crystals* **2024**, 14, 995. [doi:10.3390/cryst14110995](https://doi.org/10.3390/cryst14110995)
