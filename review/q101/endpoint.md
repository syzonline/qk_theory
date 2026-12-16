# Q101　最优线段的端点能否被选中

**恢复整条最优线段后，(I) 排除两个端点。** 这是[满秩定理](full.md)的推论。以下保留独立的端点排除法和违背 (I) 时的对照。

**完整硬层的独立判据。** 对未扰动的两组掩码样本，设初值满足[定理 A 的不平衡条件 (I)](flow.md)，且硬行投影凸包含 $\mathcal W=\{I,T\}^\perp$ 中以零为心的开球。若某个端点真是联合流的极限，缺失组必须以严格较慢的幂次增长，且其下一阶乘积的秩至多为组宽减二。完整硬层和组宽至多 2 的情形都能排除这种可能。只要求零点在低维凸包的相对内部不足以使用这里的证明。

**原 32 份 $k=16$ 样本若选中端点，充分晚时必有严格误选。** 这个条件结论适用于每个满足 (I) 的初值。在每个充分晚的时刻，最差测试分差都为负，且绝对值趋于无穷。因而在已知达到全局核范数方向时，最终每项严格答对与选中线段内点等价。原文的具体初值已有[有限时间判据](face.md)直接保证选中内点。本页的条件推论可用于反证，不能据此声称 (I) 下存在走向端点的轨道。若放开 (I)，[秩受限初值](rank-endpoint.md)能在同样的 32 份数据上精确选到端点。其未激活组的分差保持有界，与这里的发散机制不同。

## 1　必要的第二个增长尺度

组宽记为 $n$，$d=2n,\ \gamma=1/d$。为与时间变量 $s$ 区分，查询记作 $\sigma$。行矩阵
$$
X_i=\sigma(\sigma\odot\mathbf1_m)^\top/2
$$
对应两组均至少翻一位的合法掩码，训练用等权 logistic 联合流。取任一待排除的端点，把它的非零组叫作 $A$，另一组叫作 $B$。假设
$$
G/\min_i\langle X_i,G\rangle\to\operatorname{diag}(2I_n,0),\qquad
G/S\to\operatorname{diag}(I_n/n,0),\qquad
S=(\|U\|_F^2+\|V\|_F^2)/2.
$$
前式由[定理 A](flow.md)蕴含后式。活跃集 $I_*$ 为恰翻一个 $A$ 位的行，允许翻多个 $B$ 位。定义多面体
$$
K_A=\left\{q\in\Delta(I_*):\ X_q=\sum_iq_i X_i=
\begin{pmatrix}\gamma I_n&0\\0&C_q\end{pmatrix}\right\}.
$$
每个 $\operatorname{tr}C_q\ge1/2=n\gamma$。硬行内点条件等价于硬行凸包含 $\gamma I+\mathcal W$ 中以 $\gamma I$ 为心的某个相对开球。特别地 $K_A$ 中有 $q^0$ 满足 $X_{q^0}=\gamma I$ 且对每条硬行严格为正。可分别为每条行取含它的凸表示再平均。

**端点必要条件。** 用 $ds/dt=\sum_i(1+e^{\langle X_i,G\rangle})^{-1}$。存在 $0<\mu<\gamma$ 和尺度 $b=e^{\mu s+o(s)}$，使
$$
\boxed{\qquad
\frac{G_{BB}}{b^2}\to H_B,\quad
1\le\operatorname{rank}H_B\le n-2,\quad
\min_{q\in K_A}\langle C_q,H_B\rangle=\frac\mu2>0 .
\qquad} \tag{1}
$$
进度 $\alpha=\operatorname{tr}G/d=e^{2\gamma s+o(s)}$，所以 $b^2=\alpha^{\mu/\gamma+o(1)}$。本页的 $b$ 是因子残差尺度，与[定理 R](face.md)表示组间偏移的 $b$ 含义不同。

### 1.1　从因子残差得到正增长

沿用[定理 B §§2–6](residual.md)的符号。$Z=\lim W/\|W\|_F$，$W=[U\ V]$。用隐藏层旋转选取
$$
\widetilde W=aZ+H,\qquad H\perp Z,\quad HZ^\top=ZH^\top,\qquad
b=\sqrt{1+\|H\|_F^2},\quad x=H/b,\quad\varepsilon=b/a .
$$
$Z_U=Z_V=[R/\sqrt{2n},0]$，$R^\top R=I_n$，$L=I-RR^\top$。记 $J_i=J(X_i)$ 为对称提升，$V_i=Z(J_i-\gamma I)$，$\ell_i(x)=\langle V_i,x\rangle$，$f_i(x)=\langle xJ_i,x\rangle/2$。活跃行的分差精确为
$$
m_i=\gamma a^2/2+a\ell_i(H)+f_i(H).
$$
取 $\Psi=-\log\sum_{i\in I_*}\exp(-a\ell_i(H)-f_i(H))$，记相应概率为 $p$，$u=\Psi/b^2$。

定理 B 原来反设主方向次优。这里的端点是全局最优，所以需要重新核对该前提的用处。该文 §§2–6 唯一需要余块谱下界之处是 §3 的 $\|D_H\|_F\ge c>0$。其证明只要求每个 $q\in K_A$ 的余块范数一致远离零，这里有 $\|C_q\|_{\rm op}\ge\gamma$。其余使用的是 (I) 的单侧 Gram 下界、主方向对齐、弧长有限和指数尾部，均由定理 A 及该文的原证明给出。因此该文式 (5)–(13) 和 §6 的时间窗结论均成立。特别地，
$$
\begin{gathered}
a=e^{\gamma s+o(s)},\quad\varepsilon\to0,\quad
\lambda=b'/b\to\mu=2\lim u\in(0,\gamma],\qquad
v^2=\|x'\|_F^2+\lambda^2/b^2,\quad \int^\infty v^2\,ds<\infty,\\
m_i\ge\gamma a^2/2+u b^2\quad(i\in I_*),\qquad
u\le f_q(x)\quad(q\in K_A). \tag{2}
\end{gathered}
$$
最后两式直接来自单项指数下界及 Gibbs 变分式。

**只有缺失组能占据下一阶。** 定理 B §4 给出 $-\min_i\ell_i(x)=O(\varepsilon)$。用 $q^0$ 的严格正权知所有硬行 $\ell_i(x)=O(\varepsilon)$。而一阶乘积
$$
D(x)=Z_U^\top x_V+x_U^\top Z_V
$$
的 $BB$ 块为零，迹为 $\langle Z,x\rangle=0$，故在 $\mathcal W$ 内，满足 $\langle X_i,D(x)\rangle=\ell_i(x)$。内点给出 $\|D(x)\|_F=O(\varepsilon)$。平衡守恒给 $xJ_0Z^\top+ZJ_0x^\top=O(\varepsilon)$，$J_0=\operatorname{diag}(I,-I)$。由此和 $xZ^\top$ 对称，
$$
\|x-\Pi_{\mathcal N}x\|_F=O(\varepsilon),\qquad
\mathcal N=\{z:z=Lz,\ z_{U,A}=z_{V,A}=0\}. \tag{3}
$$
确切地，取这些线性方程的零误差版本。交叉块给 $R^\top x_{U,B}=R^\top x_{V,B}=0$，对称和平衡的非对角块给 $Lx_{U,A}=Lx_{V,A}=0$。对 $A_1=R^\top x_{U,A}, B_1=R^\top x_{V,A}$，对称和平衡给 $B_1=A_1^\top$，而 $D(x)_{AA}=0$ 给 $B_1=-A_1^\top$。所以共同零空间就是 $\mathcal N$，在其正交补上逆有界。

定理 B §6 说明，任取固定长度的时间窗，$x$ 起点与 $p$ 窗口均值的联合聚点 $(x_*,q_*)$ 满足 $\|x_*\|_F=1,\ x_*\in\mathcal N,\ q_*\in K_A$ 及
$$
x_*J(X_{q_*})=\mu x_*,\qquad
\min_{q\in K_A} f_q(x_*)= f_{q_*}(x_*)=\mu/2 . \tag{4}
$$
第一式投影到 $\mathcal N$ 后去掉了该文式 (1) 中的锥项，因为 $LV_i=0$。

## 2　排除两个增长指数相等

先给出一个独立的端点排除条件。令 $M(s)=F/\sum_i w_i$ 为实际归一化梯度。**若充分晚时 $\operatorname{sym}M\succeq0$，则不能选中端点。**

事实上，$m=\min_i m_i\le\operatorname{tr}G/d\le S/d$，第一步用硬行凸组合。又 $\langle G,M\rangle\le m+C$，因为最终 $m>0$，每一项超出最小分差的部分在加权平均中至多 $2(m_i-m)e^{-(m_i-m)}$。所以
$$
S'=2\langle G,M\rangle\le2\gamma S+C,\qquad \|W\|_F\le C'e^{\gamma s}. \tag{5}
$$
在某个固定晚时刻 $s_0$ 令 $\Phi(s_0)=I$，$\Phi'=\Phi J(M)$，于是 $W(s)=W(s_0)\Phi(s)$。由[定理 A 式 (3a)](flow.md)，$\|\Phi\|_{\rm op}\le C e^{\gamma s}$。

按[行列式判据](residual.md)的和差坐标，令 $\Phi^\top$ 作用于初值 $(P,Q)=(I,0)$ 的 $d$ 个列解，$S_M=\operatorname{sym}M$。则
$$
D=P^\top P-Q^\top Q,\qquad D'=2(P^\top S_M P+Q^\top S_M Q),\qquad D\succeq I.
$$
由 $D\preceq P^\top P$ 得 $PD^{-1}P^\top\succeq I$，从而
$(\log\det D)'\ge2\operatorname{tr}M\ge2$。$D$ 每个特征值均至多 $C e^{2\gamma s}$，而行列式至少 $e^{2(s-s_0)}$。由于 $d\gamma=1$，最小特征值也至少为 $c e^{2\gamma s}$。于是 $\Phi^\top$ 在某个 $d$ 维子空间上最小伸长率至少 $c' e^{\gamma s}$，即 $\sigma_d(\Phi)\ge c'e^{\gamma s}$。

这里还须把第 $d$ 个奇异值传给 $W$。由 $(\Phi\Phi^\top)J_0(\Phi\Phi^\top)=J_0$，所有奇异值大于 1 的左奇异向量张成的空间上，$J_0$ 双线性型恒为零。由 (I)，$W(s_0)$ 在该空间上的最小伸长率有一致正下界，见[定理 A §2.1](flow.md)。故 $\sigma_d(W)\ge c''e^{\gamma s}$。结合 (5)，这与端点的极限因子秩只有 $n$ 矛盾。

**若 $\mu=\gamma$，上述条件会自动成立。** 在 (4) 中取 $q^0$ 得
$$
\gamma/2\le f_{q^0}(x_*)=\gamma\langle x_{*,U},x_{*,V}\rangle\le\gamma/2 .
$$
因此 $x_{*,U}=x_{*,V}$。又 $K_A$ 的 $C_q$ 包含 $\gamma I_n$ 在迹为 $1/2$ 的仿射空间中的邻域，这只需在硬行内球里扰动 $BB$ 块。最小化式 (4) 迫使 $x_{*,U,B}^\top x_{*,V,B}=I_n/(2n)$。这对每个聚点成立，所以 $f_i(x)\to\gamma/2$ 对每条硬行成立。由 (2)，所有硬行 $a\ell_i(H)/b^2\ge-o(1)$，与 $q^0$ 配对又恰为零，故逐项趋零。由内点，
$$
G=D_0+o(b^2),\qquad D_0=a^2\gamma I_A+b^2\gamma I_B . \tag{6}
$$
这里 $I_A,I_B$ 是两组的坐标投影。已用到 $G=a^2 Z_U^\top Z_V+abD(x)+b^2 x_U^\top x_V$。

两侧 Gram 阵 $A_U=U^\top U, K_V=V^\top V$ 也等于 $D_0+o(b^2)$。例如 $\|(GG^\top)^{1/2}-D_0\|_F\le\sqrt2\|G-D_0\|_F$，这是对 $J(G),J(D_0)$ 取谱绝对值得到的。在两个对称阵的左右特征基中，Frobenius 距离的平方是特征值差平方乘基变换元素平方的和，取绝对值后不会增大。再由守恒量，$A_U^2-GG^\top=U^\top\Delta U=O(a^2)$。解平方根差的 Sylvester 方程，因 $(GG^\top)^{1/2}\succeq c b^2 I$，差为 $O(a^2/b^2)=o(b^2)$，最后一步用两个指数均为 $\gamma>0$。$K_V$ 同理。

令 $Y=\Pi_{\mathcal W}G$，用[定理 R](face.md)的硬行势函数 $\phi(Y)$。由 (6)，$Y=o(b^2)$，每条非硬行比所有硬行至少多 $c b^2$ 分差。于是
$$
M(s)=I/d-\nabla_{\mathcal W}\phi(Y)+O(e^{-c' b^2}),\qquad
Y'=-P_{D_0}\nabla_{\mathcal W}\phi(Y)+o(b^2),
$$
其中 $P_{D_0}(H)=D_0 H+H D_0$，使用了 $G'=A_U M+M K_V$、$P_{D_0}$ 保持 $\mathcal W$ 和 $a^2e^{-c' b^2}=o(b^2)$。由于 $P_{D_0}\succeq 2\gamma b^2 I$，任一正势差子水平之外均有 $\phi'\le-c b^2$（常数可依赖子水平）。这里用到硬行内点保证 $\phi$ 的子水平集有界、$\phi$ 严格凸，且梯度在该区域远离零，见定理 R 的证明。因此 $Y\to Y_*$，$M(s)\to I/d$。这就满足本节开头的条件，排除了 $\mu=\gamma$。

## 3　较慢的因子方向收敛，且至少再缺两秩

### 3.1　将时间窗结论加强为单个方向

现在 $0<\mu<\gamma$，所以 $\varepsilon$ 和 $b^{-2}$ 均指数下降。为了判定每个充分晚时刻的误选，不能只证明存在一个低秩聚点。下面证明 $x$ 有唯一极限。

取 $y=\Pi_{\mathcal N}x/\|\Pi_{\mathcal N}x\|_F$，由 (3) 得 $y-x=O(\varepsilon+b^{-2})$。令 $q$ 为 $p$ 到 $K_A$ 的欧氏投影。对某个 $\tau>0$，记 $h=e^{-\tau s}$，可使以下估计同时成立，
$$
\begin{aligned}
u'&\ge\tfrac12 v^2-Ch,\\
\|p-q\|+|\lambda-2u|+|f_q(y)-u|&\le C h(1+v),\\
\left\|yJ(X_q)-2 f_q(y)y\right\|_F&\le C(v+h).
\end{aligned} \tag{7}
$$
前两行分别用[定理 B 式 (7)–(11)](residual.md)和 $\operatorname{dist}(p,K_A)\le C\|V_p\|$，其中 $|\varepsilon'|\le C\varepsilon$。第三行把该文式 (6) 的 $H'$ 方程除以 $b$ 投到 $\mathcal N$。$V_p$ 的投影为零，旋转项被 $C\varepsilon v$ 加超指数误差控制，$yJ(X_q)$ 已在该空间中，$\|x'\|_F\le v$。用前两行换掉 $p,\lambda$ 即得。

设 $K_A$ 的有限顶点为 $q^j$，写 $g_j(y)=f_{q^j}(y)$。$q=\sum \pi_j q^j$ 是某个凸组合。在 $v\le1$ 的时刻，(2)、(3)、(7) 给
$$
g_j(y)\ge u-Ch,\qquad
\sum_j\pi_j g_j(y)=u+O(h).
$$
取 $J=\{j:\pi_j\ge\sqrt h\}$，则 $J$ 非空，其上每项 $g_j(y)=u+O(\sqrt h)$。删除其余权重再归一化为 $\widehat\pi$，改动至多 $O(\sqrt h)$。考虑解析函数
$$
P_J(z,\omega)=\sum_{j\in J}\omega_jg_j(z),\qquad
z\in\mathcal N,\ \|z\|_F=1,\quad \sum_{j\in J}\omega_j=1 .
$$
在 $(y,\widehat\pi)$，有 $P_J=u+O(\sqrt h)$，其流形梯度至多为 $C(v+\sqrt h)$。其中球面分量用 (7) 第三行，仿射空间分量用 $g_j(y)$ 的共同近似值。$\omega$ 可取整个仿射空间，估计点则始终在紧单纯形内。

由[有限维解析 Łojasiewicz 梯度不等式，Feehan 与 Maridakis 定理 2.9(1)](https://archive.mpim-bonn.mpg.de/id/eprint/468/1/preprint_2015_44.pdf#page=19)，有某个 $1/2\le\vartheta<1$ 使
$$
|u-\mu/2|^\vartheta\le C(v+h^{\vartheta/2}).
$$
具体地，在 $P_J=\mu/2$ 的每个临界点取解析局部坐标用该不等式，非临界点由梯度下界即可。对上述紧集内该水平取有限覆盖，再对有限个 $J$ 取最大的指数，必要时增大到 $1/2$。因 $P_J\to\mu/2$，只需这些邻域。$v>1$ 时左侧有界，结论也成立。

置 $h_1=\sqrt h$，$w_1=\mu/2-u+C_1 h_1$。由 (7) 和上式，取 $C_1$ 足够大，有
$$
-w_1'\ge c(v^2+h_1),\qquad
w_1^\vartheta\le C(v+\sqrt{h_1}).
$$
故 $w_1$ 严格递减到零，且 $-(w_1^{1-\vartheta})'\ge c'v$，即 $\int^\infty v\,ds<\infty$。这就证明了 $x\to x_*$。

### 3.2　排除只剩一个奇异方向的情形

令 $H_B=x_{*,U,B}^\top x_{*,V,B}$。由 (3)–(4)，$G_{BB}/b^2\to H_B$ 且 $\min_{q\in K_A}\langle C_q,H_B\rangle=\mu/2$。写 $x_{*,U,B},x_{*,V,B}$ 的对应行为 $u^\top,v^\top$。对任一时间窗乘子极限 $q_*$，
$$
C_{q_*}v=\mu u,\qquad C_{q_*}^\top u=\mu v .
$$
因此两组行之间是等距对应，$\operatorname{rank}H_B=\operatorname{rank}x_*=r\ge1$。例如对任意两行，分别用两个等式即得对应内积相等。$C_{q_*}$ 有至少 $r$ 个奇异值为 $\mu$。因 $\operatorname{tr}C_{q_*}\ge n\gamma>n\mu$，有 $r<n$。

若 $r=n-1$，$C_{q_*}$ 在已指定的 $n-1$ 对方向上完全确定，剩余一维到一维的映射为一个标量，其绝对值至少 $n\gamma-(n-1)\mu>\gamma$。所有满足 (4) 的 $q_*$ 构成凸集，所以该标量同号。于是提升 $J(X_{q_*})$ 有共同的最大特征直线，与其正交补之间有一致正谱隙，补空间的最大特征值至多为 $\gamma$。

取小的固定 $\Delta s>0$。由时间窗结论及紧性，每个充分晚的窗口的实际 $M$ 均值到这一族的距离趋零。列向量方程 $z'=J(M)z$ 的单步演化因此为 $I+\Delta s\,J(X_{q_*})+O((\Delta s)^2)+o(1)$，其中候选可随窗口改变。按[定理 B §7 式 (16)](residual.md)，先取充分小步长再取充分晚起点，最大特征直线方向的分量不小于补空间分量这一锥前向保持。直线分量的增长指数严格大于 $\gamma$，与 (5) 和[定理 A 式 (3a)](flow.md)矛盾。故 $r\le n-2$，(1) 得证。

**静态排除判据。** 如果对每个秩至多 $n-2$ 的 $B$ 块矩阵 $H_0$ 均有 $\min_{q\in K_A}\langle C_q,H_0\rangle\le0$，则该端点不可能被选中。$n\le2$ 时仅用秩已经排除。完整硬层满足此条件，甚至可处理每个奇异矩阵。取非零右核向量 $z$，令 $\sigma_B=\operatorname{sign}z$，零坐标任取符号。均匀独立取 $A$ 组符号与被翻的一个 $A$ 位，独立地以 $|z_j|/\|z\|_1$ 的概率翻一个 $B$ 位 $j$。所得硬行平均在 $K_A$ 中且 $C_q=\sigma_B z^\top/(2\|z\|_1)$，与 $H_0$ 的内积为零。交换两组同理。因此完整硬层不需要事先知道选中的组间偏移来排除端点。

## 4　对原始抽样训练集，端点意味着真正的误选

### 4.1　有限的成对检查

在 $B$ 中任取两个不交的非空集合 $S_1,S_2$，在各集合上各指定一组符号 $\tau_1,\tau_2$，各自整体变号算同一种。对每个 $i\in A$，寻找两条训练行，均满足

1. $A$ 组恰翻 $i$，$B$ 组只翻 $S_1\cup S_2$ 内的非空子集。
2. 若翻到了 $S_l$ 中任一位，则该行查询在整个 $S_l$ 上等于 $\tau_l$ 或 $-\tau_l$。
3. 两行的相对符号 $(\sigma_i\sigma_j)_{j\ne i}$ 逐项相反。

两行的 $B$ 组掩码允许不同。这个判据使用端点的全部活跃行，包含一部分在内点不活跃的三位及更多位翻转。

**结论。** 若这些检查全部成功，且满足本页开头的假设，那么选中上述端点就蕴含
$$
\boxed{\quad
\min_{j\in B,\ \sigma\in\{\pm1\}^d}
\sigma_j\sigma^\top G_j
\le -c b^2 \qquad\text{在每个充分晚时刻成立}
\quad} \tag{8}
$$
其中 $c>0$ 可以依赖轨迹。实际单比特分差为左侧表达式的一半。这里没有固定误选查询，也不要求轨迹的每位误选集合最终不变。

**证明。** 若 (8) 不成立，取一列趋于无穷的时刻使所有 $B$ 位的所有分差均至少 $-o(b^2)$。逐列对所有相对符号取最坏值得
$$
G_{jj}\ge\sum_{k\ne j}|G_{kj}|-o(b^2)\qquad(j\in B).
$$
由 (1)，$H_B$ 弱列对角占优、对角非负，并且零空间至少二维。

记 $D=H_B^\top$。对行指标 $j$，若 $D_{jk}\ne0$ 且 $k\ne j$ 就画边 $j\to k$。任取非零核向量，选绝对值最大的坐标。由弱行对角占优，最大绝对值沿所有出边保持，所经各行均达对角占优等号。因此从此点可达的某个无出边强连通分量 $S$ 上，各坐标绝对值都相同且非零。记其符号为 $\tau$，有
$$
D_{S,S}\tau=0,\qquad D_{S,S^c}=0 .
$$
单独一个零行也允许。再取非零核向量，使它在 $S$ 内指定的一点为零，因零空间至少二维可行。该向量不可能在 $S$ 内取得非零的最大绝对值，由强连通性即可。对它重复上述步骤，得到与 $S$ 不交的第二个分量。这给出了检查中的 $S_1,S_2$ 和符号。

对 $j\in S_1\cup S_2$，极限的对角占优等号和先前的不等式合起来迫使 $\sum_{k\in A}|G_{kj}|=o(b^2)$。因此在选出的检查行上，每个翻到的 $B$ 位都只有 $o(b^2)$ 的原始分差，因为在相应分量上 $\sigma_B$ 与核符号相同或相反，且该行在分量外为零。把这两条训练行的分差相加，$A$ 位的非对角部分恰好抵消，总和为 $G_{ii}+o(b^2)$。两行都在 $I_*$ 内，用 (2) 得
$$
G_{ii}\ge\gamma a^2+(\mu-o(1))b^2 .
$$
对 $i\in A$ 求和应得 $\operatorname{tr}G_{AA}\ge a^2/2+(n\mu-o(1))b^2$。然而一阶乘积的 $AA$ 迹精确为零，且由 (3)，$\operatorname{tr}G_{AA}=a^2/2+o(b^2)$。矛盾即证 (8)。

### 4.2　32 份八位样本的核验

[内半径证书](inradius.md)已逐份核对硬行内点。组宽 4 时，两分量大小按无序可为 $(1,1),(1,2),(1,3),(2,2)$，连同符号分别有 $6,24,16,12$ 种。对两个可能端点和每组 4 个目标位，[整数程序](../checks-indep/q101_endpoint.py)在[固定输入](../checks-indep/out/q101_inputs.npz)上穷举
$32\cdot2\cdot4\cdot58=14848$ 个条件。各条件至少有 35 条候选行，且至少有一对相反的相对符号，见[逐份核验结果](../checks-indep/out/q101_endpoint.csv)。在 `review/checks-indep` 下运行

```sh
/usr/bin/python3 -IB q101_endpoint.py > out/q101_endpoint.csv
```

这项离散核验只证明 (8) 的条件在这些抽样数据上成立。对已经由[定理 F](face.md)保证位于内点的具体轨迹，无须假设它们实际出现过端点行为。
