// Standalone, precompiled appendix. Native Typst math; report code only embeds PNGs.
#set document(title: "观测分析核心公式附录", author: "BerneseRinexAnalysis")
#set page(width: 170mm, height: 235mm, margin: 6mm)
#set text(font: ("Microsoft YaHei", "SimSun"), size: 10pt, lang: "zh")
#set par(leading: .55em, spacing: .65em)
#set heading(numbering: none)
#show heading.where(level: 1): set text(size: 15pt)
#show heading.where(level: 2): set text(size: 11pt)
#set math.equation(block: true)
#let med = math.op("median")
#let std = math.op("STD")

$P_i$ 为伪距（m），$L_i$ 为相位（cycle），$f_i$ 为载波频率，$c$ 为光速；必要时将相位转为长度单位 $Phi_i=lambda_i L_i$，$lambda_i=c/f_i$。下标 $k$ 表示历元。

== 1. GF、MW 与周跳
GF（Geometry-Free，几何无关）组合，是双频载波相位观测值之差，消去消去几何距离和公共钟差，主要剩下电离层延迟和模糊度信息。MW（Melbourne-Wübbena）组合利用双频载波相位和伪距观测值构造宽巷（Wide Lane）模糊度，对宽巷周跳敏感。程序以 MW 偏离递推均值达到上一历元尺度的 4 倍，或有足够历史记录时 GF 相邻变化超过 0.15 m，识别周跳。
$ G=Phi_1-Phi_2, quad lambda_W=frac(c,f_1-f_2), $
$ W=L_1-L_2-frac(f_1 P_1+f_2 P_2,(f_1+f_2)lambda_W). $

== 2. 三次差与GF 相位噪声
三次差消去二次及以下的时间趋势，反映双频相位的高频波动。
$ Delta^3 x_k=x_k-3x_(k-1)+3x_(k-2)-x_(k-3)$

对GF组合值计算三次差，归一化结果为等效单观测噪声估计，单位 m。
$ quad r_(G,k)=frac(Delta^3 G_k,sqrt(40)). $

== 3. 伪距多路径
消去几何项和一阶电离层，在连续无周跳弧内去均值后统计 RMS（m）。主要反映目标频率的码多路径和噪声，也包含两频相位噪声。
$ M_i=P_i-frac(f_i^2+f_j^2,f_i^2-f_j^2)Phi_i
    +frac(2f_j^2,f_i^2-f_j^2)Phi_j, quad i != j. $

== 4. CMC 差分
伪距减载波相位的历元间差分，几何项与固定模糊度在差分中消去；剩余包含电离层变化、码多路径和噪声，揭示码相位不一致与伪距突变。
$ C_(i,k)=P_(i,k)-Phi_(i,k), quad r_(C,i,k)=frac(C_(i,k)-C_(i,k-1),sqrt(2)). $

== 5. 电离层延迟变化率 IOD
基于GF组合观测量，连续无周跳弧内的差分消去固定模糊度，反映电离层延迟的变化速度（m/s）。
$ J_1=frac(f_2^2 G,f_1^2-f_2^2), quad J_2=frac(f_1^2 G,f_1^2-f_2^2), quad
  "IOD"_(i,k)=frac(J_(i,k)-J_(i,k-1),t_k-t_(k-1)). $

== 6. 直接与参考星三次差
$ r_(D,k)=frac(Delta^3 x_k,sqrt(20)), quad
  r_(R,k)^s=frac(Delta^3 (x_k^s-x_k^r),sqrt(40)). $
$x$ 为单信号伪距或相位，$s,r$ 为同系统同信号的目标星、参考星。每个四历元窗口使用同一参考星。三次差抑制平滑趋势，星间差进一步削弱接收机公共项。

三次差系数平方和为 20；两星等强且独立的白噪声在星间差后方差翻倍，因此分别以 $sqrt(20)$、$sqrt(40)$ 归一化。合并各星保留残差的 STD 衡量高频观测波动：伪距单位 m，相位单位 cycle。

== 8. PDOP
PDOP 无量纲，表示几何对观测误差的放大程度，越小表示几何条件越好；至少四颗卫星且几何满秩时计算。

接收机与卫星的 ECEF 位置分别为 $bold(r)$、$bold(r)^s$，单位视线向量、设计矩阵行以及最终的 PDOP 计算公式为：
$ bold(u)^s=frac(bold(r)^s-bold(r),norm(bold(r)^s-bold(r))), quad
  H_s=mat(-u_x^s,-u_y^s,-u_z^s,1). $
$ Q=(H^T H)^(-1), quad "PDOP"=sqrt(Q_(11)+Q_(22)+Q_(33)). $

