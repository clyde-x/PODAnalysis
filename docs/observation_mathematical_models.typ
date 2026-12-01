// Native Typst math throughout. No LaTeX macros or escaped TeX spacing.
// A space ends an attachment before an argument, e.g. P_i^s (t), x_j (t).
// Native operators include sqrt(), overline(), sum, product, mat(), cases().
// Standalone Typst source. Compile with:
// typst compile observation_mathematical_models.typ observation_mathematical_models.pdf
#set document(
  title: "星载 GNSS 观测质量指标与数学模型",
  author: "BerneseRinexAnalysis",
  description: "与当前观测分析程序对应的指标定义、数学公式、算法口径和结果解释",
)
#set page(
  paper: "a4",
  margin: (x: 21mm, top: 19mm, bottom: 19mm),
  header: align(right, text(size: 8pt, fill: rgb("#64717a"))[BerneseRinexAnalysis · 数学模型]),
  footer: context align(center, text(size: 8pt)[#counter(page).display("1")]),
)
#set text(font: ("Microsoft YaHei", "SimSun"), size: 10.5pt, lang: "zh")
#set par(justify: true, leading: 0.62em, spacing: 0.8em)
#set heading(numbering: "1.1")
#set math.equation(numbering: "(1)")
#show heading.where(level: 1): set text(size: 16pt, weight: "bold")
#show heading.where(level: 2): set text(size: 11.5pt, weight: "bold")
#set table(
  inset: 5pt,
  stroke: 0.4pt + rgb("#cbd2d7"),
  align: (left, horizon),
)
#let small(body) = text(size: 9pt, fill: rgb("#46545e"), body)
#let median = math.op("median")
#let variance = math.op("Var")
#let rank = math.op("rank")
#let std = math.op("STD")

#align(center)[
  #text(size: 23pt, weight: "bold")[星载 GNSS 观测质量指标与数学模型]
]
#v(5pt)
#small[2026 年 11 月 18 日]

本文说明单台星载接收机定轨前分析的数学基础。内容覆盖采样连续性、收星与可见性、信号强度、跟踪弧长、周跳、GF 相位噪声、多路径、CMC、电离层延迟变化率、两种单站三次差精度，以及参考轨道辅助的 PDOP。每项指标均说明其计算对象和可用于识别的观测特征。

= 观测模型与基础方法

== 基本观测方程

在同一卫星、接收机和信号下，将载波相位由周换算为米。下式把频率无关的几何距离、钟差和传播项记为 $g$，把频率相关的硬件延迟、多路径和其他未建模误差记入 $b$、$m$ 或 $epsilon$。

$ P_i^s (t) = g^s (t) + I_i^s (t) + b_(P,i)^s (t) + m_(P,i)^s (t) + epsilon_(P,i)^s (t) $

$ Phi_i^s (t) = lambda_i L_i^s (t)
  = g^s (t) - I_i^s (t) + lambda_i N_i^s
  + b_(L,i)^s (t) + m_(L,i)^s (t) + epsilon_(L,i)^s (t) $

$ lambda_i = frac(c, f_i),
  quad I_i = frac(K, f_i^2),
  quad g^s = rho^s + c (delta t_r - delta t^s) + T^s $

$P_i$ 为伪距，单位 m；$L_i$ 为 RINEX 载波相位，单位 cycle；$Phi_i$ 为米制相位；$lambda_i$ 为波长；$N_i$ 为弧段内的模糊度参数。$I_i$ 采用码延迟为正、相位超前为负的符号约定。$T$ 为非色散传播项。

== 观测组合

*GF：去几何相位组合（Geometry-free）*

$ G=Phi_1-Phi_2
  =I_2-I_1+lambda_1 N_1-lambda_2 N_2+e_G. $

$G$ 的单位为 m。频率无关的几何距离、公共钟差被消去，保留电离层、模糊度及频率相关残差。

*宽巷相位与窄巷伪距*

$ Phi_W=frac(f_1 Phi_1-f_2 Phi_2, f_1-f_2)
  =lambda_W (L_1-L_2),
  quad lambda_W=frac(c, f_1-f_2), $

$ P_N=frac(f_1 P_1+f_2 P_2, f_1+f_2). $

$Phi_W$ 和 $P_N$ 的单位均为 m。

*MW：Melbourne–Wübbena 组合*

$ W=frac(Phi_W-P_N, lambda_W)
  =L_1-L_2-frac(f_1 P_1+f_2 P_2, (f_1+f_2) lambda_W). $

$W$ 的单位为宽巷 cycle，理想模糊度项为 $N_1-N_2$，其余包含硬件偏差、多路径及噪声。它用于跟踪弧内稳定中心并检测跳变。

*MP：伪距多路径组合*

$ M_i=P_i-frac(f_i^2+f_j^2, f_i^2-f_j^2) Phi_i
  +frac(2 f_j^2, f_i^2-f_j^2) Phi_j, quad i != j. $

$M_i$ 的单位为 m，消去几何项和一阶电离层，保留目标频率的码多路径、两频相位多路径、噪声及模糊度常量。后文按弧去均值后计算 RMS。交换目标频率 $i,j$ 可得到另一频率的伪距多路径组合。

*由 GF 导出的电离层组合与 IOD*

$ J_1=frac(f_2^2, f_1^2-f_2^2) G,
  quad J_2=frac(f_1^2, f_1^2-f_2^2) G. $

由 $I_i=frac(K, f_i^2)$ 可知，$J_i$ 包含对应频率的 $I_i$、模糊度常量和残差，单位为 m。后文的 IOD 是连续弧内 $J_i$ 对时间的一阶差分，单位为 m/s。

#block(breakable: false)[
*时间差分与星间差：两种三次差精度的基础*

对单信号观测 $x_k$ 定义一阶差分和三次差

$ Delta x_k=x_k-x_(k-1),
  quad Delta^3 x_k=x_k-3x_(k-1)+3x_(k-2)-x_(k-3). $

同系统、同信号的目标星与参考星先构成星间差 $z_k^s=x_k^s-x_k^r$。两种归一化残差分别为

$ r_(D,k)=frac(Delta^3 x_k, sqrt(20)),
  quad r_(R,k)^s=frac(Delta^3 z_k^s, sqrt(40)). $
]

== 时间与坐标系统

RINEX 和 SP3 按文件声明读取时标，参考轨道和姿态 CSV 使用 UTC。内部时间统一到 GPS 连续时间轴，GPS 与 UTC 之间按历元对应的闰秒转换，图表统一显示 UTC。

接收机和卫星位置均采用 ECEF 地固坐标，单位为 m，轨道插值和 PDOP 几何计算在同一坐标系下完成。

== 轨道插值

*卫星精密轨道*

精密星历原始节点直接取值，节点之间采用 Lagrange 多项式插值。给定 $n$ 个节点 $(t_j,bold(r)_j)$，有

$ bold(r)(t)=sum_(j=0)^(n-1) bold(r)_j ell_j (t),
  quad ell_j (t)=product_(m=0,m!=j)^(n-1) frac(t-t_m, t_j-t_m). $

程序以 Neville 递推求值：

$ bold(P)_(j,0) (t)=bold(r)_j, $

$ bold(P)_(j,q) (t)=
  frac((t-t_j) bold(P)_(j+1,q-1) (t)
    -(t-t_(j+q)) bold(P)_(j,q-1) (t), t_(j+q)-t_j). $

插值窗口取目标时刻两侧最多各四点，并按可用节点自适应缩小；两点时为线性插值。对于 5 min 间隔的精密星历，覆盖范围内的 1 Hz 卫星位置由精密轨道插值得到。

*接收机参考轨道*

参考轨道按 ECEF 的三个分量作线性插值：

$ bold(r)_r (t)=(1-alpha)bold(r)_r (t_a)+alpha bold(r)_r (t_b),
  quad alpha=frac(t-t_a, t_b-t_a). $

其中 $t_a$、$t_b$ 为目标时刻两侧的轨道节点。

卫星位置依次采用本地精密星历、CODE 最终产品、CODE 快速产品，再由本地或下载的广播星历补充。报告记录各类星历的使用情况。

= 历元连续性与输入合并

原始连续性按各文件的记录顺序计算相邻历元的时间间隔：零间隔表示重复，负间隔表示倒序，超过标称步长的间隔提示缺测或采样率变化。空观测历元保留，事件记录排除。

合并连续性先将同一接收机各文件的历元排序去重，再检查相邻间隔，因此可以发现跨文件接缝的中断；互补观测合并，冲突字段留空并记录。两套统计均只受时间窗口限制，输出间隔散点图和频数直方图。

标称步长用于判断缺测和切弧。三次差与双频差分窗口要求采样严格连续，遇到中断或步长变化时重新开始。

= 收星数、可见性与信号强度

== 收星数

系统、卫星和信号配置筛选后先进行双频预筛选：同星同历元至少两个不同载波频率，每频均有同信号的有效伪距和载波相位，同频不同跟踪码只算一个频率。收星数、可见性、弧长、观测质量、精度和 PDOP 共用通过筛选的卫星；后续再按各指标应用强度、LLI、周跳及伪距一致性规则。

逐历元统计双频合格卫星数，按星座和合计给出时序与分布直方图，同一卫星只计一次，零收星历元也保留。双频比例为合格卫星历元数除以预筛选前至少一个选中观测字段有效的卫星历元数，合计按卫星历元加权。历元连续性使用原观测时间序列。收星数下降可提示双频跟踪中断，能否计算 PDOP 还取决于卫星位置是否可用及其几何分布。

== 可见性

可见性图显示各卫星、各信号的有效载波观测时段；强度着色图还要求同星、同信号、同历元的强度字段有效。图中的断点和颜色变化可帮助识别跟踪中断、强度衰减和失锁。

== 信号强度

标准载噪密度比以 dB-Hz 表示，反映载波相对于噪声的强弱。精度分析默认采用 41 dB-Hz 门限；文件头声明为接收机原始强度的数据保留原单位并跳过该门限。

= 连续跟踪弧长

按卫星将有效观测划分为跟踪弧，默认在相邻有效观测相隔至少六个采样周期时切弧，接收机中断和步长变化也会切弧。弧长取首末历元时间差再加一个采样周期，允许范围内的短缺测也计入持续时间。

弧长按 0–10、10–30、30–60、60–100、100–300、300–500 和大于 500 s 分箱，前六箱右端点计入本箱。直方图用实心颜色区分星座，柱高为弧数，百分比以全部星座总弧数为分母；短弧过多通常提示跟踪碎片化。

= 周跳检测

MW 和 GF 的定义见 1.2 节。MW 用于检测偏离稳定中心的跳变，GF 用于补充识别相位变化；检测到周跳后重新开始当前弧段。

== 程序采用的递推量和门限

令当前弧内已有 $n-1$ 个合格样本，记前一历元的递推均值和尺度为 $overline(W)_(n-1)$、$sigma_(n-1)$。

$ overline(W)_n = overline(W)_(n-1) + frac(W_n-overline(W)_(n-1), n), $

$ sigma_n^2 = sigma_(n-1)^2
  + frac((W_n-overline(W)_(n-1))^2-sigma_(n-1)^2, n). $

#block(breakable: false)[
程序采用更新后均值构造 MW 判据

$ abs(W_n-overline(W)_n) >= 4 sigma_(n-1). $
]

初始尺度为 0.3 cycle，短弧前一次判定的参考尺度为 0.15 cycle；检测到跳变后重启弧段。

== GF 补充判据与逐星统计

$ G_k=Phi_(1,k)-Phi_(2,k). $

MW 未触发且 GF 有足够历史记录时，检验

$ abs(G_k-G_(k-1)) > 0.15 " m". $

MW 和 GF 联合识别双频观测跳变。图中“周跳比”为有效双频观测数除以检测周跳数，无周跳时按程序约定显示为零；数值越大表示平均每次周跳之间的有效观测越多。


= GF 相位噪声

== 计算方法

对 1.2 节定义的米制 GF 组合取三次差，输出

$ r_(G,k) = frac(Delta^3 G_k, sqrt(40)). $

先按采样连续性和 MW/GF 周跳切弧，每个窗口包含四个严格连续历元。两频码和相位均须有效，并筛去两频伪距相差超过 100 m 的历元。


= 伪距多路径组合

MP 的定义见 1.2 节。该组合消去几何项和一阶电离层，仍包含码多路径、相位噪声和弧段常量。对每个严格连续且无检测周跳的弧段分别去均值：

$ m_(i,k)^star=M_(i,k)-overline(M)_(i,A), quad k in A. $

其中 $A$ 为当前弧段。将各弧残差合并计算 RMS，衡量码相位不一致和多路径波动。

= CMC 与电离层延迟变化率

== CMC 的含义及实际输出

CMC 为同频伪距减米制载波相位。

$ C_(i,k)=P_(i,k)-Phi_(i,k)
  =2I_(i,k)-lambda_i N_i+B_(i,k)+e_(C,i,k). $

$B$ 表示码与相位硬件偏差差值，$e_C$ 表示多路径和噪声差。几何距离、共同钟差在组合中抵消。

相邻历元的归一化差分

$ r_(C,i,k)=frac(C_(i,k)-C_(i,k-1), sqrt(2)). $

因未除以采样间隔，$r_C$ 单位为 m。稳定弧段的固定模糊度和常量偏差可在差分中消去。若原始 $C$ 是独立等方差噪声，$sqrt(2)$ 用于补偿一阶差分的噪声放大；电离层变化和多路径仍保留。

CMC 使用码相位齐全的双频观测，筛去 $abs(P_2-P_1)>30$ m 的历元；采样断点和 $abs(r_C)>1000$ m 的跳变触发切弧。

CMC 差分用于识别码相位不一致、伪距突变和电离层快速变化。

== 电离层延迟变化率

由 1.2 节的电离层组合 $J_i$ 计算连续历元间的变化率：

$ R_(I,i,k)=frac(J_(i,k)-J_(i,k-1), t_k-t_(k-1)). $

IOD 即 $R_I$，单位 m/s，按 MW/GF 周跳切弧，并筛去 $abs(P_2-P_1)>100$ m 的历元。

IOD 反映电离层延迟的变化速度；两个频段的结果来自同一 GF 组合按各自频率缩放。

= 三次差观测精度

== 直接三次差

对单颗卫星、单个观测码的四个等间隔历元构造

$ r_(D,k)=frac(x_k-3x_(k-1)+3x_(k-2)-x_(k-3), sqrt(20)). $

$x=P_i$ 时残差单位为 m，$x=L_i$ 时为 cycle。三次差消去二次及以下时间趋势，用于估计观测中的高频波动。

三次差系数平方和为 20。在独立白噪声模型下，除以 $sqrt(20)$ 后，残差与原观测噪声具有相同方差：

$ variance(Delta^3 epsilon)=20sigma_x^2,
  quad variance(r_D)=sigma_x^2. $

同历元、同信号至少四颗卫星的残差中位数另作共模序列输出，用于显示公共扰动。

== 参考星三次差

#block(breakable: false)[
在同系统、同信号内先对目标星 $s$ 和参考星 $r$ 作星间差，再作时间三次差：

$ z_k^s=x_k^s-x_k^r,
  quad r_(R,k)^s=frac(Delta^3 z_k^s, sqrt(40)). $
]

星间差减弱接收机公共项。在两星噪声等强且独立的白噪声模型下，星间差使方差翻倍，三次差再放大 20 倍，因此以 $sqrt(40)$ 归一化。

参考星选择当前可用且全窗口合格覆盖最多的卫星，覆盖相同时按卫星号选取。每个四历元窗口使用同一颗参考星，并输出其使用区间。

== 数据筛选

两种方法均按采样连续性、LLI 和同信号强度筛选观测，断点后重新构造窗口。标准强度默认门限为 41 dB-Hz，接收机原始强度数据跳过该门限。

对候选残差用 MAD 识别离群点：

$ m=median(r_k),
  quad "MAD"=median(abs(r_k-m)), $

$ T=max(T_0,6 times 1.4826 "MAD"). $

伪距取 $T_0=10$ m，载波取 $T_0=0.5$ cycle，剔除偏离中位数超过 $T$ 的残差。

== 统计口径

以保留残差的标准差 STD 表示观测精度：

$ overline(r)=frac(1, N) sum_(k=1)^N r_k,
  quad std(r)=sqrt(frac(1, N) sum_(k=1)^N (r_k-overline(r))^2). $

逐星分别统计，按信号汇总时合并所有卫星的保留残差，分母均为样本数 $N$。同时给出样本数与离群率，用于比较两种方法的结果。

载波精度从 cycle 换算为 m 时，乘以对应信号的波长：

$ sigma_(Phi,i)=lambda_i sigma_(L,i). $

= 基于参考轨道的 PDOP

== 观测几何与设计矩阵

在历元 $t$，以参考轨道 ECEF 位置 $bold(r)$ 为接收机位置，匹配被观测卫星的 ECEF 位置 $bold(r)^s$。单位视线向量为

$ bold(u)^s=frac(bold(r)^s-bold(r), norm(bold(r)^s-bold(r))). $

当前模型采用三个位置改正量和一个接收机钟差距离量，设计矩阵第 $s$ 行取

$ H_s=mat(-u_x^s, -u_y^s, -u_z^s, 1),
  quad delta bold(x)=mat(delta x;delta y;delta z;c delta t). $

#block(breakable: false)[
在卫星观测等权假设下

$ Q=(H^T H)^(-1). $
]

至少四颗双频合格且匹配了位置的卫星，且 $rank(H^T H)=4$ 时计算。对应的卫星位置从精密或广播产品取得。

== DOP 指标

$ "PDOP"=sqrt(Q_(11)+Q_(22)+Q_(33)), $

$ "TDOP"=sqrt(Q_(44)),
  quad "GDOP"=sqrt(Q_(11)+Q_(22)+Q_(33)+Q_(44)). $

#block(breakable: false)[
三者均无量纲。若各距离观测误差独立同分布，标准差为 $sigma_0$，则形式协方差为 $sigma_0^2 Q$，三维位置形式均方根尺度为

$ sigma_"3D"=sigma_0 "PDOP". $
]

PDOP 描述观测几何对位置误差的放大程度，数值越小表示几何条件越好。

== 结果统计

分别计算各星座和多系统合计的 PDOP，采用等权的三维位置加一个接收机钟差模型。输出均值、中位数、P95 和有效历元比例；参考轨道缺测、卫星不足或几何秩不足时记录对应状态。

P95 为有效 PDOP 的第 95 百分位数，使用相邻排序值之间的线性插值计算。

= 姿态与指标联合解释

== 姿态

按原始时间戳绘制 roll、pitch、yaw 角度时序，并检查 UTC 与 `gps_seconds` 的一致性。姿态曲线用于对照观测异常发生时的航天器姿态变化。

== 不同指标揭示的内容

#table(
  columns: (1.2fr, 2.4fr),
  table.header([指标], [主要解释对象]),
  [历元间隔与收星数], [数据连续性与观测资源变化。],
  [跟踪弧长], [持续跟踪能力与观测碎片化程度。],
  [MW／GF 周跳检测], [双频观测跳变和失锁特征。],
  [GF 相位噪声], [双频相位组合的高频波动。],
  [多路径与 CMC], [码相位组合的一致性、多路径、残余电离层和观测噪声。],
  [IOD], [由相位 GF 推得的频率相关延迟变化率，固定模糊度在弧内差分中消除。],
  [两种三次差 STD], [单信号观测精度与参考星共模抑制效果。],
  [PDOP], [观测几何对位置误差的放大程度。],
)



#pagebreak()
= 实现对应与参考资料

== 与源码的对应关系

#table(
  columns: (1.15fr, 2.5fr),
  table.header([内容], [当前实现]),
  [读取与历元整理], [`bernese_precheck/inputs.py`、`timebase.py`],
  [连续性与图表], [`output.py`、`quality.py`],
  [跟踪弧长], [`tracking_arcs.py`],
  [周跳、GF 相位噪声], [`vendor/cycleSlip.py`、`vendor/noise.py`],
  [多路径、CMC、IOD], [`vendor/multipath.py`、`vendor/CMC.py`、`vendor/IOD.py`],
  [单站精度与 MAD], [`vendor/precision_direct.py`、`vendor/precision_reference.py`],
  [PDOP 与星历], [`pdop.py`、`products.py`、`broadcast.py`、`vendor/dop_geometry.py`],
)

本文依据上述源码在 2026 年 11 月 18 日的实现整理。

== 参考资料

1. 用户提供的软件使用手册，第 5 章 Mathematical Model，第 22–24 页。本文借鉴其按指标组织公式的方式，公式符号、差分归一化与统计定义按当前代码重新整理。
2. #link("https://gssc.esa.int/navipedia/index.php/Combination_of_GNSS_Measurements")[ESA Navipedia · Combination of GNSS Measurements]。双频组合与观测单位的背景资料。
3. #link("https://gssc.esa.int/navipedia/index.php/Detector_based_in_code_and_carrier_phase_data:_The_Melbourne-W%C3%BCbbena_combination")[ESA Navipedia · Melbourne–Wübbena combination]。MW 宽巷组合及基于均值和尺度的跳变检测。
4. #link("https://gssc.esa.int/navipedia/index.php/Positioning_Error")[ESA Navipedia · Positioning Error]。线性模型、协方差和 DOP 的基本关系。
5. #link("https://typst.app/docs/reference/math/")[Typst 数学排版参考]。本文 `.typ` 源码采用原生数学语法，无在线包导入。

== 编译与移植

本文件为独立 Typst 源码。安装 Typst CLI 后，在文档目录执行

```sh
typst compile observation_mathematical_models.typ observation_mathematical_models.pdf
```

中文字体依次尝试 Microsoft YaHei 和 SimSun。迁移到其他系统时，可在文档开头修改字体列表；数学字体使用编译器默认的数学字体。本文直接编译为 PDF，日常分析报告仍由既有 Python 入口生成。


