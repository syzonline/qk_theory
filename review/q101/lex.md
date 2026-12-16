# Q101　同一主方向可以选出不同的对偶证书

**反例。** 在同一组 12 条互异、等权的实秩一测量上，两条联合连续流都能从 $G_0=0$、宽度 6、拼接矩阵满列秩的初值出发，得到同一个最优乘积方向。但它们的归一化梯度极限分别为
$$
\Gamma=\operatorname{diag}(1,1,-1/4),\qquad Z=\operatorname{diag}(1,1,0).
$$
在所有测量的凸包内，$Z$ 是按降序奇异值作字典序最小化的唯一解。第一条轨迹因此否定该选解猜想。两条轨迹的第三个打分奇异值分别为 $m^{1/4+o(1)}$ 和 $m^{o(1)}$，其中 $m$ 为最小训练分差。这个差别在[全局核范数最优](tame.md)与[完整对偶收敛](dual-limit.md)均成立时仍会发生。

以下证明适用于等权指数损失、等权成对 logistic 或把全部比较放在一个组内的等权 softmax。§§1–5 先用显式不变区域证明反例，再变换为秩一测量。§6 另证初始打分完全相同且因子可以任意接近。秩一版本允许一般实向量，未要求它们来自符号立方体的翻转掩码。

## 1　三条对称测量

令
$$
L=\begin{pmatrix}1&0&2\\0&-1&0\\2&0&0\end{pmatrix},\qquad
X_+=\Gamma+L,\quad X_-=\Gamma-L,\quad X_0=Z .
$$
对每条测量，前两个对角元之和等于 2。因此 $Z/2$ 是单位间隔可行点，$Z$ 本身在凸包内且算子范数为 1，故单位间隔最小核范数为 1。对任何凸组合，算子范数至少为 1。若恰为 1，前两个对角元必须均为 1，对应两行和两列的其余元都必须为零。因此前两个奇异值均为 1，第三个奇异值最小为 0，且只能由 $Z$ 实现。

令 $W=[U\ V]$，$G=U^\top V$。在[归一化时钟](dual-rate.md) $s$ 下，
$$
M=\pi_+X_++\pi_-X_-+\pi_0 Z=\operatorname{diag}(1,1,-\ell)+\beta L,\qquad
\ell=(1-\pi_0)/4,\qquad \beta=\pi_+-\pi_- .
$$
其中 $\pi_i$ 是第 $i$ 行归一化梯度权重。因 $M$ 对称，
$$
W_\pm=(U\pm V)/2,\quad C=W_+^\top W_+,\quad D=W_-^\top W_-,\qquad
W_\pm'=\pm W_\pm M,\qquad
C'=MC+CM,\quad D'=-MD-DM .\tag{1}
$$
$G$ 的对称部分恰为 $C-D$，所以只需看这两个 Gram 阵。记
$$
u=\langle C-D,\Gamma\rangle,\quad I=\langle C-D,L\rangle,\qquad
m_\pm=u\pm I,\qquad m_0=u+(C_{33}-D_{33})/4 .
$$
由权重定义得
$$
\beta=(1-\pi_0)\frac{-\sinh I}{\cosh I+\delta e^{-u}},
\qquad
\delta=\begin{cases}1&\text{成对 logistic},\\0&\text{指数或同一组 softmax}.\end{cases}\tag{2}
$$

## 2　一个选中 $\Gamma$ 的不变区域

取
$$
A=C_{11},\qquad B=C_{22},\qquad x=C_{13},\qquad
r=x/A,\quad y=C_{33}/A,\quad T=r^2 A,\quad \kappa=-I/r .
$$
下面验证取 $\epsilon=10^{-3}$ 时，区域
$$
\boxed{\quad
0<r\le\epsilon,\quad y\le\epsilon,\quad
T\ge100,\quad \operatorname{tr}D\le\epsilon T,\quad
3/8\le\kappa\le11/24
\quad}\tag{3}
$$
正向不变。只要求 Gram 阵半正定，故 $y\ge r^2$，$C_{33}\ge T$。初始化例子见 §3。

### 2.1　区域内的权重

有 $A\ge10^8$。用 $\|L\|_{\rm op}\le3$ 和 $I=-\kappa r$ 得
$$
B=A+4x+\kappa r-\langle D,L\rangle,\qquad
1\le B/A\le1.005,\qquad
u\ge(2-\epsilon/4-\epsilon^3)A .
$$
因此全部分差都大于 $A$，$m_0-u\ge(1-\epsilon)T/4$。成对 logistic 权重在此处介于对应指数权重的一半和全量之间，其余两种损失归一化后就是指数权重。故
$$
0<\pi_0\le e^{-(1-\epsilon)T/4}<10^{-6},\qquad
0<\beta/r\le\kappa,\qquad
|\beta/r-\kappa|<10^{-3}.\tag{4}
$$
最后一式由 (2) 及 $z-z^3/3\le\tanh z\le z$ 对 $z\ge0$ 成立而得，取 $z=\kappa r$，误差至多 $\kappa(\pi_0+z^2/3+e^{-u})$。

### 2.2　各边界上的速度

由 (1) 逐项求导，
$$
\begin{aligned}
(\log A)'&=2(1+\beta)+4\beta r,\\
(\log r)'&=-(1+\ell)-\beta-4\beta r+2(\beta/r)(1+y),\\
y'&=-2(1+\ell+\beta+2\beta r)y+4\beta r .
\end{aligned}\tag{5}
$$
代入 (4)，有 $-0.51\le(\log r)'\le-0.32$ 且 $(\log T)'\ge0.98$。在 $y=\epsilon$ 处 $y'<0$。又
$$
(\operatorname{tr}D)'\le(2\ell+6\beta)\operatorname{tr}D\le0.503\operatorname{tr}D.
$$
所以 $\operatorname{tr}D/T$ 严格向内。$r$ 的下界在任何有限时段都严格为正。

为控制最窄的约束 $I=-\kappa r$，用 (1) 得
$$
\begin{aligned}
I'&=2I-4(1+\ell)x+4(D_{11}-D_{22})+4(3-\ell)D_{13}
   +2\beta\operatorname{tr}((C+D)L^2),\\
Q&=\operatorname{tr}((C+D)L^2)/A
  =5+B/A+4r+4y+\operatorname{tr}(DL^2)/A .
\end{aligned}\tag{6}
$$
有 $6\le Q\le6.014$。两个单独的 $D$ 项合计绝对值至多为 $10\operatorname{tr}D$，因为 $2|D_{13}|\le\operatorname{tr}D$。于是
$$
\left|I'/x-(-5+12\kappa)\right|
\le 2\kappa/A+\pi_0+10\epsilon r+2Q\cdot10^{-3}+2\kappa(Q-6)<0.03 .
$$
在 $\kappa$ 的下端与上端，$-5+12\kappa$ 分别为 $-1/2$ 与 $1/2$。由
$\kappa'=-A(I'/x)-\kappa(\log r)'$，
相应速度分别为正与负。所有边界均已检查，(3) 正向不变。矩阵 $M$ 一致有界，方程 (1) 可延续到任意有限 $s$。

## 3　极限与第三坐标上的贡献

令 $r_0=1/2000,\ A_0=10^9,\ x_0=r_0 A_0,\ T_0=r_0^2 A_0=250$。取
$$
C_0=\begin{pmatrix}
 A_0&0&x_0\\
 0&A_0+4x_0+(5/12)r_0&0\\
 x_0&0&2T_0
\end{pmatrix},\qquad D_0=I_3/100 .\tag{7}
$$
这两个矩阵正定，且严格满足 (3)。将 $W_+(0),W_-(0)$ 分别取为 $C_0,D_0$ 的正定平方根，放在互不相交的上、下三行，其余补零。以 $U=W_++W_-,\ V=W_+-W_-$ 恢复因子。宽度为 6，$[U\ V]$ 可逆，所以 $UU^\top-VV^\top$ 的正负惯性指数均为 3，满足条件 (I)。在三测量问题中，严格满足 (3) 且拼接矩阵可逆的初值构成非空开集。

由 (5)，$r\to0,T\to\infty$，故 (4) 给 $\pi_0\to0,\beta\to0$，即 $M\to\Gamma$。还可算出第三坐标为何能使 $Z$ 对应的权重消失。由 $y'\le-2y+4\beta r$ 得 $y\to0$。于是 $B/A\to1$，$Q\to6$，$\beta/r-\kappa\to0$，由 (6) 得
$$
\kappa'/A=5-12\kappa+o(1).
$$
因 $\int A\,ds=\infty$，在 $5/12$ 的每个固定邻域外，换用此积分为时钟的速度最终指向该邻域且绝对值有正下界。因此
$$
\kappa\to5/12,\qquad (\log r)'\to-5/12,\qquad (\log T)'\to7/6 .
$$
直接微分得 $(C_{33}-T)'=-2(\ell+2\beta r)(C_{33}-T)$，且 $D_{33}=o(T)$。于是
$$
G_{33}\sim T=\frac{C_{13}^2}{C_{11}}=e^{(7/6+o(1))s} .\tag{8}
$$

特别地，对 (7) 的互不相交初始化，(1) 保持两个行支撑不交，也保持 $\{1,3\},\{2\}$ 分块。故 $G=C-D$，$G/m\to Z/2$，因为 $m\sim 2A$，$D=o(A)$。同时由[增长率定理](dual-rate.md)和 $M\to\Gamma$，
$$
\sigma_3(G)=e^{(1/2+o(1))s}=m^{1/4+o(1)} .
$$
式 (8) 中的 $G_{33}$ 比最小奇异值大得多。它的首项来自第一坐标与第三坐标的交叉项。因而即使 $\langle G,Z-\Gamma\rangle=G_{33}/4\to+\infty$，也不能由固定的第三坐标读出剩余奇异值的最小化规律。

## 4　同一数据选中 $Z$ 的初始化

改取 $C_0=D_0=I_3$，仍按 §3 的互不相交方式初始化。此时 $G_0=0$，拼接矩阵仍可逆。对角形式及前两个对角元相等使 $I=0$，由 (2) 得 $\beta=0$，故这个子空间不变。写 $v=\int_0^s\ell(t)\,dt$，则
$$
G=\operatorname{diag}(e^{2s}-e^{-2s},e^{2s}-e^{-2s},e^{-2v}-e^{2v}).
$$
若 $v$ 有界，则 $m_\pm-m_0$ 有界，两类权重的比值最终有正下界，$\ell$ 也有正下界，矛盾。故 $v\to\infty$，$m_\pm-m_0\to+\infty$，从而 $\pi_0\to1$，$M\to Z$。于是 $v=o(s)$，仍有 $G/m\to Z/2$，但 $\sigma_3(G)\to\infty$ 且 $\sigma_3(G)=m^{o(1)}$。

## 5　每条测量都取秩一

令 $R=\operatorname{diag}(1,-1,1)$，$b=1-3\sqrt2/4$。用下表分别产生 $Y=uv^\top$。

| 目标 | $u^\top$ | $v^\top$ |
|---|---|---|
| $X_+$ | $(1,0,b)$ | $(2,1,4-2b)$ |
| $X_-$ | $(0,1,-4)$ | $(1,2,1/16)$ |
| $X_0$ | $(1,2,0)$ | $(1,1/2,0)$ |

把每行目标替换为四条测量
$$
Y,\qquad Y^\top,\qquad RYR,\qquad RY^\top R .
$$
四条的平均恰为目标矩阵。全部 12 条互异且各为秩一，前两个对角元之和仍然是 2。$Z$ 是最后四条的平均，因此 §1 的可分性、最优值和唯一字典序最小矩阵的证明均保持。

对 §§3–4 给定的两条轨道，$G=G^\top=RGR$，故每个四元组的分差完全相同。对应的四条归一化权重相等，总和正好是原来那一条的权重。对同组 softmax，这一步使用归一化后共同分母消去。故在时钟 $s$ 下，两条已构造的轨道也都严格满足新数据的方程，由解的唯一性得证。这里对秩一数据使用具体的两个初值，§3 的开集结论仅用于三条对称测量。

## 6　初始分数与能量相同，唯一最优方向上的零分差却最终异号

仍按 §3 的互不相交方式，取任意 $a_0>0$，令
$$
C_0=D_0=a_0\operatorname{diag}(1,1+\delta_0,1),\qquad \delta_0\ge0 .
$$
始终有 $G_0=0$ 和 (I)。当 $\delta_0=0$，§4 的对角轨迹仅多一个因子 $a_0$，同一证明得到 $M\to Z$。以下证明**每个 $\delta_0>0$ 都有 $M\to\Gamma$**。初始因子的整体尺度和两组初始因子间的绝对、相对距离均可任意小。这一节使用已证的全局间隔方向，与 §2 的显式不变区域相互独立。

**匹配初始能量。** 给定任意 $S_0>0$，对两条轨迹分别取 $a_0=S_0/[2(3+\delta_0)]$。由上下三行分开的初始化，
$$
\|U_0\|_F^2=\|V_0\|_F^2=\operatorname{tr}(C_0+D_0)=S_0,
\qquad \|W_0\|_F^2/2=S_0 .
$$
取正定平方根的同一分支，令 $\delta_0\downarrow0$，两组初值之差趋零。这个比较固定了初始打分和能量，允许因子的列 Gram 阵不同。

### 6.1　一个保持严格符号的量

记 $P=D_{22}-D_{11}-2D_{13}$。由 (1)、(6)，
$$
\begin{aligned}
P'&=-2P+2\beta(D_{22}+3D_{11}+2D_{33}+2D_{13})
          -2(1-\beta+\ell)D_{13},\\
I'&=2I-4(1+\ell)x-4P+4(1-\ell)D_{13}+2\beta A Q,\\
x'&=(1+\beta-\ell)x+2\beta(A+C_{33}),\\
D_{13}'&=-(1+\beta-\ell)D_{13}-2\beta(D_{11}+D_{33}).
\end{aligned}\tag{9}
$$
初始 $x=D_{13}=I=0$，$P=a_0\delta_0>0$，所以 $I'(0)<0$。在 $I<0$ 时，$\beta>0$，后两式保证 $x>0,D_{13}<0$。第一式中括号非负，因为 $2|D_{13}|\le D_{11}+D_{33}$。故 $P'\ge-2P$，$P>0$。若 $I$ 首次回到零，则 $\beta=0$，第二式给 $I'<0$，矛盾。因此上述严格符号对所有 $s>0$ 成立，且 $x'\ge3x/4$。

### 6.2　主方向和剩余增长量的比较

由[全局定理](tame.md)，$G/m$ 收敛到核范数为 1 的可行矩阵 $Y$。因 $\langle Y,Z\rangle\ge1$，核范数对偶取等，$Y$ 是支撑在前两个坐标上的半正定矩阵。确切地，薄奇异分解的每个正奇异值对 $(p,q)$ 都有 $p^\top Zq=1$，故 $p=q=Zq$。由 $G=RGR$，$Y$ 只能是对角阵，两个约束 $\langle X_\pm,Y\rangle\ge1$ 又强制 $Y=Z/2$。由 $S=\|W\|_F^2/2=\operatorname{tr}(C+D)$ 且 $m/S\to1$，对比 $\operatorname{tr}G=\operatorname{tr}(C-D)$ 得
$$
\operatorname{tr}D=o(m),\qquad A\sim B\sim m/2,\qquad
r,y\to0,\qquad Q\to6.
$$
此外 $\beta\to0$，因为[完整对偶极限](dual-limit.md)的算子范数为 1，前两个对角元为 $1\pm\lim\beta$。

令 $H=-I-3r/10$。在 $H\le0$ 时，(2) 给 $0<\beta/r\le3/10$。因此充分晚时在该区域内，(9) 给
$$
I'/x\le -4(1+\ell)+2Q\beta/r\le-0.3 .
$$
又由 (5) 得 $|r'|\le C r$，所以 $H'\ge0.2x$，用到 $x=Ar$ 且 $A\to\infty$。由于 $x'\ge3x/4$，$H$ 必在有限时间变为正，且此后无法向下越过零。由 (2) 及 $u\to\infty$，
$$
\frac{\beta}{r}\ge 4\ell\,\frac{\tanh(3r/10)}{r(1+e^{-u})}\ge1.15\ell
$$
最终成立。故 (5) 与 $y\ge r^2$ 给出
$$
(\log T)'=-2\ell+4(\beta/r)(1+y-r^2)\ge2.6\ell .\tag{10}
$$
另一方面，在坐标 $1,3$ 上配方并用 $1-\beta\ge0$ 得
$$
M\succeq-(\ell+4\beta^2)I_3,\qquad
(\log\operatorname{tr}D)'\le2\ell+8\beta^2\le(2+32\beta)\ell .
$$
最后一步用 $\beta\le4\ell$。必有 $\int\ell\,ds=\infty$。否则上式使 $D$ 有界，于是 $m_0-u=(C_{33}-D_{33})/4$ 有统一下界。因 $\min(m_+,m_-)\le u$ 且全部分差趋正无穷，$1-\pi_0$ 有严格正下界，矛盾。

由 (10) 及 $\beta\to0$ 得 $T\to\infty$ 且 $\operatorname{tr}D/T\to0$。所以 $m_0-u\ge(T-\operatorname{tr}D)/4\to\infty$，由归一化权重公式 $\pi_0\to0$，即 $M\to\Gamma$。对这两个零打分初值，分块结构仍保持，故 §5 原样适用。

### 6.3　唯一最优解与未训练比较

**十二条秩一测量的最优解唯一。** 对任一单位间隔核范数最优解 $Y$，§5 的各四元组取平均给出 §§1–2 的三条约束。由 §6.2 的对偶取等，$Y$ 支撑在前两个坐标上、半正定且迹为 1。$X_+,X_-$ 的平均约束分别为 $2Y_{11}\ge1,\ 2Y_{22}\ge1$，故两个对角元均为 $1/2$。不预设 $Y=RYR$。在最后一个四元组中，$Y$ 与 $uv^\top$ 和 $Ruv^\top R$ 的内积分别为
$$
1+\tfrac52 Y_{12},\qquad 1-\tfrac52 Y_{12}.
$$
两者都至少为 1，迫使 $Y_{12}=0$。这就证明 $Y=Z/2$ 是唯一最优解。这里只对十二条测量断言唯一性，原来的三条对称约束允许前两维有非零交叉项。

**测试。** 取未训练的秩一测量 $X_{\rm test}=e_3e_3^\top$，要求正分差。两条轨迹的 $G/m$ 都收敛到 $Z/2$，从这个极限读出的测试分差均为零。实际分差则满足
$$
\langle G,X_{\rm test}\rangle=G_{33}
\longrightarrow
\begin{cases}
-\infty,&\delta_0=0,\\
+\infty,&\delta_0>0 .
\end{cases}\tag{11}
$$
第一行由 §4 的 $v\to\infty$ 直接得到。第二行由 §6.2 的 $G_{33}\ge T-\operatorname{tr}D$ 得到。故同一条测试比较在前一条轨迹上最终严格误选，在后一条轨迹上最终严格选对。

还可给出第二行的发散幂次。由 $\beta\to0$、$\pi_0\to0$、$u\to\infty$ 及 (2)，有 $I\to0$ 且 $\beta/r=(1+o(1))\kappa$。由 $\operatorname{tr}D/x=(\operatorname{tr}D/T)r=o(1)$，(6) 给出
$$
I'/x=-5+o(1)+(12+o(1))\kappa .
$$
在 $\kappa'/A=-I'/x-(\kappa/A)(\log r)'$ 中，$\kappa/A=-I/x\to0$，而 (5) 给 $|(\log r)'|\le C(1+\kappa)$。因此 $\kappa'/A=5+o(1)-(12+o(1))\kappa$，同 §3 可得 $\kappa\to5/12$。结合 §6.2 中已经证明的 $r,y\to0,\ T\to\infty,\ \operatorname{tr}D/T\to0$，轨迹最终进入 (3)。于是 (8) 给 $G_{33}=m^{7/12+o(1)}$，用到 $\log m=2s+o(s)$。

### 6.4　还可以保持初始不平衡矩阵完全相同

另取 $a>0,\delta>0$，先令 $C_0=D_0=a\operatorname{diag}(1,1,1+\delta)$，再把同一组因子的第二、三列同时交换，即将 $U_0,V_0$ 同时右乘置换矩阵。前一个初值仍满足 §4 的对称条件，第三个对角元只多出固定因子 $a(1+\delta)$，所以仍有 $M\to Z$ 及 $G_{33}\to-\infty$。交换后 $C_0=D_0=a\operatorname{diag}(1,1+\delta,1)$，完全符合 §6.1–6.2 的条件，得到另一种符号。交换不改变 $U_0U_0^\top,V_0V_0^\top$，因而保持 $G_0=0$、初始能量和守恒差 $\Delta$。训练行和测试行的坐标次序始终固定。这组初值说明，即使同时给定 $G_0$ 和 $\Delta$，仍不能确定测试行最终的符号。

**复核。** [精确代数脚本](../checks-indep/q101_lex.py)核对 (5)–(6)、(8)–(10) 中的微分式、边界常数、初值、等能量与换列恒等式，以及秩一四元组。见[输出](../checks-indep/out/q101_lex.txt)。
