# Q101　有满秩最优解时，联合学习一定选到满秩解

**定理 H。** 若单位分差的最小核范数问题有任意一个满秩最优解，满足 (I) 的联合流选中的极限解也满秩。允许矩形、非等奇异值和多解。相同结论适用于[固定步长定理](gd.md)给出的离散更新。用到的满秩条件在静态问题上检查，既不需要预知极限，也不要求最优解唯一。

对等宽掩码，一旦 $I/d$ 在硬行凸包内，极限就是对称正定矩阵。**若另知所有最优解在 $I+\tau T$ 上，就有 $|\tau|<1$，每项单比特测试最终都严格正确。** 单有 $I/d$ 属于凸包，不能从正定性推出逐列对角占优。下面分开给出两项检查。

[任意秩推广](max-rank.md) · [全局间隔](tame.md) · [奇异值增长率](dual-rate.md) · [速度的半代数近似](pointwise.md) · [等宽内球的另一证明](interior.md)

## 1　从满秩可行最优解到最高增长率

使用[增长率定理](dual-rate.md)的设置、损失和时钟 $s$。或取[插值定理](interpolation.md)式 (1) 的轨迹，直接包括[离散更新插值](gd.md)。记
$$
G=U^\top V,\quad W=[U\ V],\quad S_W=\|W\|_F^2/2,\quad
m=\min_i\langle G,X_i\rangle,\qquad
W'=WJ(M)+E,\quad \|E\|=o(S_W^{-1/2}).
$$
$M$ 是训练行的归一化加权平均。使用指数权重时，真实分组或 logistic 梯度到它的差已计入 $E$。下文矩阵范数无下标时用 Frobenius 范数，常数可以依赖维度。

不妨 $d=d_1\le d_2$。已知 $m/S_W\to\gamma>0,\ G/m\to G_*$，最优核范数为 $1/\gamma$。将某个满秩最优解乘以 $\gamma$，选两侧正交坐标写成 $[A\ 0]$，其中 $A\succ0,\ \operatorname{tr}A=1$。于是
$$
\langle [A\ 0],M(s)\rangle\ge\gamma,\qquad
M_*=\gamma[I_d\ 0]. \tag{1}
$$
第二式因为[对偶增长率](dual-rate.md)给出的证书是凸组合且 $\|M_*\|_{\rm op}=\gamma$。在 $A$ 的每个特征方向上都必须取等，便确定了全部 $d$ 行。于是 $J(M_*)$ 有 $d$ 个正特征值，全部等于 $\gamma$。定理给出
$$
\sigma_d(W)=e^{\gamma s+o(s)},\qquad
1+\sigma_{d+1}(W)=e^{o(s)},
\qquad\text{前 }d\text{ 维右奇异空间趋于 }\mathcal P=\{(x,x,0)\} . \tag{2}
$$
缺少的奇异值按零计。另有一个不含次指数损失的上界。因 $\langle G,M\rangle\le m+C$、$m\le\gamma\|G\|_*\le\gamma S_W$，
$$
S_W'=2\langle G,M\rangle+o(1)\le 2\gamma S_W+C,\qquad
\|W\|\le C e^{\gamma s} . \tag{3}
$$
目标是把 (2) 第一式加强到 $\sigma_d(W)\ge c e^{\gamma s}$。单靠增长指数不够，例如多除一个 $s$ 就会丢失归一化极限中的秩。

## 2　分块方程与绝对可积误差

取固定正交坐标，依次用 $(x,x,0)/\sqrt2,\ (x,-x,0)/\sqrt2,\ (0,0,y)$ 表示两侧列空间的直和。记
$$
W^\top=\binom{P}{Q},\qquad
J(M)=\begin{pmatrix}S&C^\top\\C&D\end{pmatrix},\qquad
J(M_*)=\begin{pmatrix}\gamma I&0\\0&D_*\end{pmatrix},\qquad
D_*=\operatorname{diag}(-\gamma I,0).
$$
其中 $P$ 有 $d$ 行。若 $M=[M_1\ M_2]$，则 $S=\operatorname{sym}M_1,\ C=(\operatorname{skew}M_1;\ M_2^\top/\sqrt2)$，$D=D^\top$。由 (1)，$\langle A,S-\gamma I\rangle\ge0$。定义
$$
B=PP^\top,\qquad T=QP^\top B^{-1},\qquad R=Q-TP .
$$
于是 $RP^\top=0$。由 (2)，$\lambda_{\min}(B)\ge e^{2\gamma s-o(s)},\ T\to0,\ 1+\|R\|=e^{o(s)}$。具体地，$W^\top$ 的前 $d$ 个左奇异向量在 $\mathcal P$ 上的投影最小伸长率趋于 1，故有 $B$ 的下界。其张成空间是某个趋零斜率的线性图，按这个图预测 $Q$ 的残差至多 $O(\sigma_{d+1}(W))$。最小二乘的 $T$ 使残差更小，且与上述斜率之差至多为残差上界的两倍除以 $\sigma_d(P)$。

直接对 $P'=SP+C^\top Q+E_P,\ Q'=CP+DQ+E_Q$ 求导，$E_P,E_Q$ 来自 $E^\top$。得到
$$
\begin{aligned}
 B'&=L B+B L^\top,\qquad
 L=S+C^\top T+E_P P^\top B^{-1},\\
 T'&= C+DT-TS-T C^\top T+\epsilon,\qquad
 \epsilon=(E_Q-TE_P)P^\top B^{-1}+(RR^\top C+R E_P^\top)B^{-1}.
\end{aligned}\tag{4}
$$
第二式使用 $R(P')^\top=RR^\top C+R E_P^\top$。含 $E$ 的项及 $\epsilon$ 皆为 $O(e^{-2\gamma s+o(s)})$。

此处使用[速度近似命题](pointwise.md)的第一部分，**无需逐时收敛的加强证明**。存在同一基点 $b(s)$（球内情形可以是 $z(s)$）的半代数函数 $\widehat M,\widehat W$，满足
$$
\widehat M\to M_*,\qquad \int^\infty\|M-\widehat M\|\,ds<\infty,\qquad
1+\|W-\widehat W\|=e^{o(s)} . \tag{5}
$$
基点趋于满维半代数型。这里只用其一个后果，即所取函数的任一有界半代数组合都有极限，标量函数的符号最终固定。满秩在这里很重要，保证近似覆盖 $M$ 全部行或全部列。

在 $\widehat W$ 上做同样的最小二乘得到 $\widehat T$。由 (2) 和上述残差估计，$\widehat P$ 的最小奇异值也至少为 $e^{\gamma s-o(s)}$，$\widehat Q-T\widehat P$ 至多次指数增长。故
$$
\|\widehat T-T\|\le \|\widehat Q-T\widehat P\|/\sigma_d(\widehat P)
\le e^{-\gamma s+o(s)} .
$$
将 $\widehat M$ 的块记作 $\widehat S,\widehat C,\widehat D$。以后用 $\equiv$ 表示两侧之差的范数在充分晚的尾段绝对可积。因涉及的块全都有界，由 (4) 得
$$
 L-\gamma I\equiv \widehat S-\gamma I+\widehat C^\top\widehat T,\qquad
 T'\equiv \widehat C+\widehat D\widehat T-\widehat T\widehat S-
  \widehat T\widehat C^\top\widehat T . \tag{6}
$$


## 3　不能丢掉次指数因子

对有界半代数近似有一个有用的观察。若 $V'=H(b(s))+e(s)$，$V$ 收敛、$e$ 绝对可积，则 $H$ 也绝对可积。因为每个分量最终不变号，且积分有有限极限。将其用于 (6) 第二式，得到右侧的半代数表达式绝对可积。

令 $a=\|\widehat C\|+\|\widehat T\|$，$K=\gamma I-D_*\succ0$。若 $\int a=\infty$，则 $a$ 最终为正，$\widehat C/a,\widehat T/a$ 有极限。用 (6) 第二式右侧除以 $a$，由绝对可积性知极限必为零。于是
$$
\widehat C=K\widehat T+o(a),\qquad
\widehat C^\top\widehat T=\widehat T^\top K\widehat T+o(a^2). \tag{7}
$$
同时 $\widehat T/a$ 的极限非零。若 $\int a<\infty$，则 $\widehat C^\top\widehat T$ 已经绝对可积。

考察
$$
\beta=\|\widehat S-\gamma I\|+a^2 .
$$
反设 $\int\beta=\infty$。按半代数性，有极限
$$
 H_0=\lim\frac{\widehat S-\gamma I}{\beta},\qquad
 Z_0=\lim\frac{\widehat T}{\sqrt\beta},\qquad
 \kappa=\lim\frac{a^2}{\beta},\qquad \|H_0\|+\kappa=1.
$$
$\langle A,H_0\rangle\ge0$，否则与 $\langle A,S-\gamma I\rangle\ge0$ 以及 $\int\|S-\widehat S\|<\infty$ 矛盾。若 $\kappa=0$，$\widehat C^\top\widehat T/\beta\to0$。若 $\kappa>0$，必有 $\int a=\infty$，由 (7) 得 $Z_0\ne0$。两种情形下都得到
$$
 L-\gamma I=\beta(H_*+o(1))+e(s),\qquad \int^\infty\|e(s)\|\,ds<\infty,\qquad
 H_*=H_0+Z_0^\top K Z_0 . \tag{8}
$$
**对称矩阵 $H_*$ 有严格正的最大特征值。** 若 $\kappa>0$，其与 $A\succ0$ 内积严格正。否则 $H_*=H_0\ne0$，内积非负的非零对称矩阵不可能半负定。

另一方面，令 $Y'=(L-\gamma I)Y$，在某个晚时刻 $s_0$ 取 $Y(s_0)=I$。由 (4)，
$$
e^{-2\gamma (s-s_0)}B(s)=Y(s)B(s_0)Y(s)^\top .
$$
式 (3) 和 $B(s_0)\succ0$ 保证 $Y$ 有界。式 (8) 却迫使 $Y$ 无界。确切地，取 $J'=eJ$ 的可逆矩阵解且 $J(\infty)=I$，可先用单位初值再右乘极限的逆，因为绝对可积性保证解与逆都有极限。将 $Y$ 左乘 $J^{-1}$，再用 $\int_{s_0}^s\beta$ 为时钟，即得系数趋于 $H_*$ 的线性系统。记其最大特征值为 $\lambda>0$，按该特征空间与正交补把一个列解写作 $(u,v)$。充分晚时锥 $\|v\|\le\|u\|$ 前向不变，因为在非零边界上 $(\|u\|^2-\|v\|^2)'$ 至少为两倍谱隙乘 $\|u\|^2$ 加 $o(\|u\|^2)$。锥内 $\|u\|'\ge\lambda\|u\|/2$。若没有补空间，直接用增长界。从充分晚的任意非零锥内初值出发都发散。这与基本解有界矛盾。

所以 $\int\beta<\infty$。由 (6) 得 $\int\|L-\gamma I\|<\infty$，于是 $Y$ 有可逆极限，$e^{-2\gamma s}B$ 有正定极限。$W$ 的第 $d$ 个奇异值至少为 $\sigma_d(P)\ge c e^{\gamma s}$。由 $\Delta=UU^\top-VV^\top$ 有界及[增长率定理式 (10)](dual-rate.md)，$W^\top W=2J(G)_++O(1)$，故 $\sigma_d(G)\ge c'e^{2\gamma s}$。结合 (3) 及 $m/S_W\to\gamma$，$G_*$ 满秩。证毕。

还得到 $e^{-2\gamma s}G$ 有满秩极限，因为 $T\to0$、$R$ 至多次指数增长。对分块梯度，$\int\|S-\gamma I\|\,ds$ 与 $\int\|C\|^2\,ds$ 均有限。此时[方向对齐](interpolation.md) §2.2 与满秩已蕴含 $M\to M_*$。

## 4　掩码上的两项静态检查

设 $d=2n,\ T_0=\operatorname{diag}(I_n,-I_n)$，两组迹满足 $\operatorname{tr}_A X_i,\operatorname{tr}_B X_i\ge1/2$，硬行集 $\mathcal H=\{i:\operatorname{tr}X_i=1\}$。

1. 若 $I/d\in\operatorname{conv}\{X_i:i\in\mathcal H\}$，则 $I$ 可行且核范数最小，所有最优解均有 $\|G\|_*=\operatorname{tr}G=d$，故对称半正定。定理 H 保证极限正定。反过来，若 $I$ 是最优解，由核范数在 $I$ 处的梯度 $I$ 和线性约束的一阶最优性，必有这个硬行凸组合。
2. 令 $\mathcal V=\{Y=Y^\top:\langle Y,I\rangle=\langle Y,T_0\rangle=0\}$。在第 1 项成立时，若硬行投影在 $\mathcal V$ 内包围零，即 $\min_{i\in\mathcal H}\langle X_i,Y\rangle<0$ 对任意非零 $Y\in\mathcal V$ 成立，则任一最优解的 $\mathcal V$ 分量为零。因其迹为 $d$ 且每条硬行上 $T_0$ 配对为零，非零分量会违反一个约束。整条 $I+\tau T_0,\ |\tau|\le1$ 都可行并最优。极限正定便给出 $|\tau|<1$。

这里第二项只需在对称子空间上检查。八位时维数是 34，全矩阵的去两维空间则为 62。若只知道两项之一，不能合并使用结论。例如只取两组各一个比特、硬行查询只用 $(1,1)$ 和 $(1,-1)$，此时两项都满足。把组宽扩到 2，若只检查第一项，允许两组内部有未被分辨的自由度。一个具体反例见下一段。

取 $d=4$，只用掩码 $\{1,3\},\{2,4\}$，各配全部查询。硬行均值为 $I/4$。矩阵
$$
I+t\operatorname{diag}(1,-1,-1,1),\qquad |t|<1 ,
$$
都正定最优且一般不在两组线段上。若要从正定最优性本身推出严格测试正确，还可用更直接的反例。取同维的掩码 $\{1,3\},\{2,4\}$，只保留 $\sigma_1\sigma_2=\sigma_3\sigma_4$ 的全部查询。每个二阶交叉矩为零，所以均值仍为 $I/4$。对
$$
G=\begin{pmatrix}
1/4&2/5&0&0\\2/5&1&0&0\\0&0&7/4&-2/5\\0&0&-2/5&1
\end{pmatrix}
$$
两块都正定，全部训练分差恰为 1，核范数为 4。第一列不占优，存在严格误选。[实际轨道](selection.md) §2 还给出从相同零打分出发的两个满足 (I) 的初值，分别精确选中这个矩阵和 $I$。

## 5　方阵连续流的简短证法

只需 §4 第一项时，可绕过 §§2–3 和 [一般最大秩证明](max-rank.md)。取满足 (I) 的连续流，使用**真实**归一化权重，所以 $W'=WJ(M)$。由 $I$ 最优，$\gamma=1/d$，且[增长率定理](dual-rate.md)的极限证书 $M_*=I/d$，因为 $\operatorname{tr}M_*\ge1$ 而 $\|M_*\|_{\rm op}=1/d$。据[超差时间界](pointwise.md) §1，
$$
E=\{s:\|M-\gamma I\|_{\rm op}>\gamma/8\}
$$
总长度有限。以下不需要 $M$ 逐时收敛。

将[端点证明 §2](endpoint.md)的基本解 $\Phi$ 从充分晚的 $s_0$ 启动，取 $\Phi(s_0)=I$。在和差坐标中，$\Phi^\top$ 作用在 $(I,0)^\top$ 上的分块满足
$$
P'=S P-A Q,\quad Q'=A P-S Q,\quad S=\operatorname{sym}M,\quad A=\operatorname{skew}M.
$$
对任意固定非零 $x$，令 $q=\|Qx\|/\|Px\|$。在 $1/4\le q\le1/2$ 上，
$$
q'\le \|A\|_{\rm op}(1+q^2)-2\lambda_{\min}(S)\,q .
$$
在 $E$ 外右端严格负，在 $E$ 内至多为固定的 $C>0$。令 $|E\cap[s_0,\infty)|<1/(4C)$。从 $q=0$ 出发不可能穿过此带。若分母先为零，则分子非零（基本解可逆），此前必已穿过该带。故全程 $q\le1/2$，对每个 $x$ 均成立。

记 $D=P^\top P-Q^\top Q\succeq3P^\top P/4\succ0$。直接求导得 $D'=2(P^\top S P+Q^\top S Q)$。在 $E$ 外 $S\succ0$，且 $PD^{-1}P^\top\succeq I$，故
$$
(\log\det D)'\ge2\operatorname{tr}M\ge2.
$$
在 $E$ 内，$P^\top P,Q^\top Q\preceq 4D/3$，所以上式左端有一致下界。积分得 $\det D\ge c e^{2s}$。由[端点证明式 (5)](endpoint.md)及其后对基本解的估计，$\|\Phi\|_{\rm op}\le C'e^{\gamma s}$。因 $d\gamma=1$，$D$ 的最小特征值也至少为 $c'e^{2\gamma s}$。于是 $\sigma_d(\Phi)\ge c''e^{\gamma s}$。同一证明中由 (I) 在零锥上的一致下界可将此估计传给 $W$。故归一化极限因子秩至少为 $d$，平衡性给出 $\operatorname{rank}G_*=d$。在 §4 第二项下，这就排除了两个端点。
