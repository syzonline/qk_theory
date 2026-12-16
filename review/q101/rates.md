# Q101 与 Q102　哪些对称方向会让联合流收敛得慢

**定理 S。** 设联合 logistic 流确实趋于一个满秩核范数最大间隔解，且每条活跃约束都可以取正乘子。维持这些等式不变的扰动中，**反对称成分占比最小**的那个方向给出慢指数 $\kappa$。占比要在最优矩阵的极分解坐标中、按两侧 Gram 算子对应的内积计算。在下述 $0<\kappa<1$ 条件下，归一化矩阵的偏差为 $O(\alpha^{-\kappa})$。在该解的收敛域内，除去 Lebesgue 零测集，其阶恰为 $\alpha^{-\kappa}$。这里用 $\alpha$ 表示进度时要求极限矩阵的迹为正，证明中使用更一般的进度 $a$。

原试点 $k=1,2,4$ 的 96 份数据全部满足条件，最小指数在 $0.03696$ 和 $0.29874$ 之间。同一批数据的直接流方向误差是 $\Theta(1/\alpha)$。精确的 $\kappa$ 来自约束与解的几何，无需用两个检查点拟合。即使两种流同方向，联合流仍可慢得多，见[任意慢指数的二维秩一例子](slow.md)。

## 1　定理的完整表述

使用[定理 A](flow.md)的等权有限可分问题，允许重复样本。设 $m=\min_i\langle X_i,G\rangle\to\infty$ 且 $G/m\to G_N=QP$，其中 $Q$ 正交、$P\succ0$。先将 $G,X_i,U$ 分别换成 $Q^\top G,Q^\top X_i,UQ$，不改变分差和梯度流。下文均在旋转后坐标中推导。因此最优解为 $P$，核范数梯度为 $I$。假定存在
$$
\mathcal I=\{i:\langle P,X_i\rangle=1\},\qquad
I=\sum_{i\in\mathcal I}\lambda_i X_i,\qquad \lambda_i>0.
$$
设 $n=\operatorname{tr}P=\sum\lambda_i$，$a=\operatorname{tr}G/n$。定义
$$
\mathcal V=\operatorname{span}\{X_i:i\in\mathcal I\},\quad
\mathcal E=\mathcal V^\perp,\quad
L H=PH+HP,\quad (D,H)_P=\langle D,L^{-1}H\rangle .
$$
$\mathcal E$ 中的矩阵无迹。记 $\mathcal B$ 为按 $(\cdot,\cdot)_P$ 到 $\mathcal E$ 的正交投影，$\Pi$ 为按 Frobenius 内积到 $\mathcal V$ 的正交投影。若 $\mathcal E\ne0$，令
$$
Tz=\mathcal B\operatorname{skew} z\quad(z\in\mathcal E),\qquad
\boxed{\quad
\kappa=\lambda_{\min}(T)=\min_{0\ne z\in\mathcal E}
 \frac{\|\operatorname{skew}z\|_P^2}{\|z\|_P^2} .
\quad} \tag{1}
$$
$L$ 与转置交换，故 $T$ 在此内积下自伴，谱在 $[0,1]$。$\kappa>0$ 等价于 $\mathcal E$ 不含非零对称矩阵。若有这样的矩阵，沿它在 $P$ 附近的两向小扰动都保持正定、迹和可行性，故解不唯一。反向由[局部几何 §2](local.md)成立。又由该文式 (5)，式 (1) 的分子是核范数二次变分的一半。

设 $0<\kappa<1$。存在 $v\in\ker(T-\kappa I)$ 使
$$
\boxed{\quad
G/a=P+a^{-\kappa}v+o(a^{-\kappa}),\qquad
G/m=P+a^{-\kappa}v+o(a^{-\kappa}).
\quad} \tag{2}
$$
在固定数据、宽度下，满足该主阶极限的初值中，$v=0$ 的集合在整个因子初值空间中为零测集。此结论针对环境空间的 Lebesgue 测度，不能直接断言每个存档初值或限制在对称子流形上的随机初值均有 $v\ne0$。

令 $m_*=\min_{i\in\mathcal I}\langle X_i,y_*\rangle\le0$。因严格正乘子，等号成立当且仅当 $y_*=0$。归一化核范数间隔比 $r=n m/\|G\|_*$ 满足
$$
1-r=-\frac{m_*}{a}+\frac{\|\operatorname{skew}v\|_P^2}{n}\,a^{-2\kappa}+o(a^{-2\kappa}). \tag{3}
$$
若 $\kappa<1/2$，首项通常由慢方向的二次代价决定。若 $\kappa>1/2$ 且 $m_*<0$，则 $1/a$ 项占主导。$\kappa=1/2$ 时系数相加。

若 $\mathcal E=0$ 或 $\kappa=1$，则 $G/m-P=O(1/a)$，详见 §5 末。最优面使 $\kappa=0$ 时不能借用 (2)。[定理 R](face.md)讨论的是这个不同的情形。

## 2　活跃行确定有界的分差残差

令 $Y=G-aP$，$y=\Pi Y\in\mathcal V_0=\mathcal V\cap I^\perp$，$z=\mathcal B Y/a\in\mathcal E$。有
$$
G/a=P+z+(1-\mathcal B)y/a . \tag{4}
$$
因为 $Y-y\in\mathcal E$。已知 $a/m\to1$，$z\to0$ 且 $y=o(a)$。定义
$$
\phi(y)=\log\sum_{i\in\mathcal I}e^{-\langle X_i,y\rangle},\qquad
M(y)=\frac{\sum_{i\in\mathcal I}e^{-\langle X_i,y\rangle}X_i}
           {\sum_{i\in\mathcal I}e^{-\langle X_i,y\rangle}} .
$$
在 $\mathcal V_0$ 上 $\phi$ 强制趋于无穷，Hessian 处处正定。事实上，任一非零方向与各行的内积在 $\lambda_i/n$ 正权平均下为零，且不能全零。由单位球紧性得到一致线性增长，协方差公式给出正定性。存在唯一极小点 $y_*$，因 $\langle P,M\rangle=1$，故 $M(y_*)=I/n$。零维空间取 $y=y_*=0$。

令 $w_i=(1+e^{\langle G,X_i\rangle})^{-1}$，$\widetilde M=\sum_i w_i X_i/\sum_j w_j$。从[定理 A §2.3](flow.md)，满秩极限给出 $\widetilde M\to I/n$。非活跃行与最小分差有线性间隔，logistic 权重与指数权重相对误差指数小，故某个 $c>0$ 使
$$
\widetilde M=M(y)+O(e^{-ca}) .
$$
于是 $\nabla_{\mathcal V_0}\phi(y)\to0$。凸性及一致线性增长排除 $y$ 无界，故 $y\to y_*$。特别地
$$
m=a+\min_{i\in\mathcal I}\langle X_i,y\rangle=a+O(1).
$$
这个结论不要求对偶乘子唯一。

## 3　从因子更新导出慢方程

令 $u=y-y_*$、$D=M(y)-I/n$、$W=[U\ V]$、$C=W/\sqrt a=[C_U\ C_V]$，$\Delta=UU^\top-VV^\top$ 为守恒量。记 $A=U^\top U/a$、$K=V^\top V/a$。精确恒等式为
$$
A^2=(G/a)(G/a)^\top+C_U^\top\Delta C_U/a,\qquad
K^2=(G/a)^\top(G/a)-C_V^\top\Delta C_V/a .
$$
由 $\|C_U\|_{\rm op}^2=\|A\|_{\rm op}$ 得 $A$ 有界，$K$ 同理，进而 $A,K\to P$。定义 $N=A\widetilde M+\widetilde M K,\ h=\operatorname{tr}N/n$。则 $\dot a=a h\sum_iw_i$，$h\to2/n$，可在晚期使用 $a$ 作时钟。由 (4) 和[极分解微分式 (5)](local.md)，在 $P$ 处
$$
D_G\left[(GG^\top)^{1/2}+(G^\top G)^{1/2}\right][z]=2\operatorname{sym}z .
$$
因此
$$
N=\tfrac2n P+\tfrac2n\operatorname{sym}z+L D+O(\xi^2+1/a),
\quad h=\tfrac2n+O(\xi^2+1/a),\qquad \xi=\|u\|_F+\|z\|_P .
$$
这里 $\langle P,D\rangle=0$，$\operatorname{tr}z=0$，两项均对 $h$ 无一阶贡献。对 $Y$ 有 $dY/da=N/h-P$。关键恒等式 $\mathcal B L D=0$ 来自 $D\in\mathcal V$，所以投影后快变量的一阶作用完全消失。以 $\tau=\log(a/a_0)$ 记时，
$$
\begin{aligned}
\frac{du}{da}&= -H u+\Pi\operatorname{sym}z+R_1,\\
\frac{dz}{d\tau}&=-Tz+R_2,\\
\frac{d C}{d\tau}&=C\big[J(\widetilde M)/h-I_{2d}/2\big],\qquad
J(B)=\begin{pmatrix}0&B\\ B^\top&0\end{pmatrix}.
\end{aligned} \tag{5}
$$
这里 $H u=(n/2)\Pi L\mathcal D u$，$\mathcal D=-D_y M(y_*)$ 是活跃行协方差。其像在 $\mathcal V\cap P^\perp$，在 $\mathcal V_0$ 上二次型正定。于是 $H$ 保持 $\mathcal V_0$，在 $\langle\cdot,\mathcal D\cdot\rangle$ 内积下正定自伴，因为
$\langle\mathcal D u,H u\rangle=(n/2)\langle\mathcal D u,L\mathcal D u\rangle$。

在 $\xi$ 小、$a$ 大、$\Delta,C$ 有界的邻域内，两项误差满足一致的可微估计
$$
\begin{aligned}
\|R_j\|&\le C_1(\xi^2+1/a),\\
\|\partial_{z,u}R_j\|&\le C_1(\xi+1/a),\qquad
\|\partial_{C,\Delta}R_j\|\le C_1/a .
\end{aligned} \tag{6}
$$
把 $A,K$ 定义为平方恒等式右侧的正定平方根，便可在独立变量的开邻域内求这些导数。平方根在正定紧集上光滑。活跃行分差为 $a+\langle X_i,y\rangle$，其余行至少多 $ca$。权重先同除 $e^{-a}$，误差及一阶导数仍为指数阶，可减小 $c$ 吸收 $a$ 的因子。对 $1/a=0$ 时的光滑主项作一阶 Taylor 展开即得 (6)。最后一式右乘矩阵为负半定常阵 $[J(I)-I_{2d}]/2$ 加 $O(\xi+1/a)$，其对 $z,u$ 的导数有界，对 $C,\Delta$ 的导数为 $O(1/a)$。

## 4　渐近阶与首项

设 $\mathcal E\ne0,\ 0<\kappa\le1$，取 $\kappa/2<\beta<\kappa$。给定 $\Delta$ 的任意有界邻域，取足够大的 $a_0$、足够小的 $\xi_0$。以下证明对这些初值一致成立。对任意仍在 §3 邻域中的有限区间定义
$$
U=\sup e^{\beta\tau}\|u\|,\qquad Z=\sup e^{\beta\tau}\|z\|_P .
$$
式 (5) 第一行的线性半群在 $a$ 时钟下按 $e^{-c(a-b)}$ 衰减。加权后卷积核的积分一致有界，因为对 $a\ge b\ge a_0$，$(a/b)^\beta\le e^{\beta(a-b)/a_0}$。第二行用 $\tau$ 时钟，核为 $e^{-\kappa(\tau-\sigma)}$。由 (6) 分别得到
$$
U\le C_2(\|u_0\|+Z+(U+Z)^2+1/a_0),\quad
Z\le C_2(\|z_0\|_P+(U+Z)^2+1/a_0).
$$
先把第二式代入第一式的线性项。由连续性，
$$
U+Z\le C_3(\xi_0+1/a_0)=:\epsilon . \tag{7}
$$
这里 $C$ 的有界性还可在任何满足 (7) 的局部区间内，由 §3 的平方恒等式和 $\Delta$ 的界直接推出。此时 $h$ 保持正下界，$\dot a$ 在 $a$ 的有限区间有正下界，故邻域内一致延拓至 $a\to\infty$。这也说明满足主阶极限的任一轨迹，在充分晚的横截面上具有同样收敛的开邻域。

当 $\kappa<1$，由 $2\beta>\kappa$ 和 (6)–(7)，$e^{\kappa\tau}R_2$ 可积。取 $P_\kappa$ 为最低特征空间的 $(\cdot,\cdot)_P$ 正交投影，则
$$
v=a_0^\kappa\left[P_\kappa z_0+
\int_0^\infty e^{\kappa s}P_\kappa R_2(s)\,ds\right]. \tag{8}
$$
在更大特征值方向上，同样加权后得到负指数核与可积函数的卷积，趋于零。因此 $a^\kappa z\to v$。由 (4) 及 $m=a+O(1)$ 得 (2)。若 $\kappa=1$，加权后 $1/a$ 产生至多线性于 $\tau$ 的增长，这里只得到 $O((\log a)/a)$，下一节再消去共振项。若 $\mathcal E=0$，直接由 $Y=y=O(1)$ 得结论。

用核范数在 $P$ 处的二阶 Taylor 展开，$G/a-P$ 的迹恒为零，故
$$
\|G/a\|_*=n+a^{-2\kappa}\|\operatorname{skew}v\|_P^2+o(a^{-2\kappa}).
$$
对 $0<\kappa<1$ 可在 (7) 中另取 $\beta>2\kappa-1$。于是 $m/a=1+m_*/a+O(a^{-1-\beta})$，给出 (3)。$v\ne0$ 时首项严格为正，因 $\|\operatorname{skew}v\|_P^2=\kappa\|v\|_P^2$。

原始时间下，$\dot a=(c_*+o(1))a e^{-a}$，常数 $c_*>0$ 来自 $h\to2/n$、$y\to y_*$ 和损失归一化。因此 $a=\log t+\log\log t+O(1)$。若 $\operatorname{tr}(QP)>0$，原坐标下的 $\alpha/a\to\operatorname{tr}(QP)/d>0$，两种进度给出相同的幂指数。

## 5　为什么除零测初值外首项非零

这一节要排除所有轨迹碰巧都落在更快的方向上。固定一条符合条件的轨迹，选一个很晚的横截面 $a=a_0$。在截面内对初值作微分，记为 $\delta$。取 §4 的带权上确界 $U_1,Z_1$，把 $u,z$ 分别换成 $\delta u,\delta z$，再令 $B_1=\sup\|\delta C\|+\|\delta\Delta\|$。先在任意有限区间上计算。由 (5)–(7)，
$$
\begin{aligned}
U_1&\le C_4\{\|\delta u_0\|+Z_1+\epsilon(U_1+Z_1)+B_1/a_0\},\\
Z_1&\le C_4\{\|\delta z_0\|+\epsilon(U_1+Z_1)+B_1/a_0\},\\
B_1&\le C_4\{\|\delta C_0\|+\|\delta\Delta\|+U_1+Z_1\}.
\end{aligned} \tag{9}
$$
前两式沿用 §4 的两个卷积界。第三式用 $C$ 方程的负半定常项，扰动系数 $O(\xi+1/a)$ 在 $\tau$ 下积分有界，强迫项由 $O(\|\delta z\|+\|\delta u\|+\|\delta\Delta\|/a)$ 控制，应用 Grönwall 即得。固定主轨迹上 $\Delta$ 的界，$C_4$ 可与截面位置无关。取 $\epsilon$ 小、$a_0$ 大，代入消去右侧的 $B_1$ 及 $Z_1$ 的线性项，再吸收小项。于是三量之和受初始四个微分范数之和的常数倍控制。

由 (6)–(7)，
$$
\|\delta R_2\|\le C_5\big[
(\epsilon e^{-\beta\tau}+1/a)e^{-\beta\tau}(U_1+Z_1)+B_1/a\big] .
$$
乘 $e^{\kappa\tau}$ 后仍可积，在截面局部对有界微分一致。这证明 (8) 关于截面初值为 $C^1$，且
$$
\big\|\delta(v/a_0^\kappa)-P_\kappa\delta z_0\big\|
\le C_6(\epsilon+1/a_0)
(\|\delta u_0\|+\|\delta z_0\|+\|\delta C_0\|+\|\delta\Delta\|). \tag{10}
$$

**截面上任意慢方向的微分都可以实现。** 令 $C_0$ 右乘 $\exp J(B)$，$B$ 为任意小的 $d\times d$ 矩阵。此变换精确保持 $\Delta$，因为 $J(B)$ 与 $\operatorname{diag}(I,-I)$ 反交换。固定分母 $a_0$，乘积 $G/a_0$ 关于 $B$ 在零点的导数为
$$
B\mapsto A B+B K .
$$
由 $A,K\to P\succ0$ 有一致有界的逆。由局部逆函数定理，对最低特征空间中任意小的 $D$，可精确地把 $G/a_0$ 变成 $G/a_0+D$。$\operatorname{tr}D=0$，故这仍在同一截面上。沿此参数化，$\delta z_0=\delta D,\ \delta u_0=0,\ \delta\Delta=0,\ \|\delta C_0\|\le C_7\|\delta D\|$。由 (10)，映射 $v/a_0^\kappa$ 在这些方向上的导数距恒等算子小于 $1/2$。因此它满射。

这样 $v=0$ 在该截面邻域内至多是正余维的 $C^1$ 子流形。流在有限时间光滑可逆，且 $\dot a>0$。把初值映到首次选定的局部截面交点并附上经过的时间，是局部微分同胚，沿同一轨迹的 (2) 系数不变。故原始初值邻域内例外集也为零测集。利用欧氏空间可数基，取可数子覆盖即可。这个论证没有假设 $\Delta$ 非奇异、因子平衡或拼接满列秩。

**端点 $\kappa=1$。** 此时 $\mathcal E$ 完全反对称，$\mathcal B$ 消去一切对称矩阵。特别地 $\mathcal B(A+K)=0$。再由 $\mathcal B L D=0$ 得
$$
R_2=\mathcal B[(A-P)D+D(K-P)]/h+O(e^{-ca}).
$$
因此 $\|R_2\|=O((\xi+1/a)\xi+e^{-ca})$，且
$\|\partial_{C,\Delta}R_2\|=O(\xi/a+e^{-ca})$。取 $\beta>1/2$，式 (8)–(10) 的加权积分仍收敛，$az\to v$，例外集同样为零测集。此时
$$
G-aP\to v+(1-\mathcal B)y_*,\qquad
a(G/m-P)\to v+(1-\mathcal B)y_*-m_*P .
$$
因 $\mathcal B P=0$，第二个极限投影后仍为 $v$。当 $\mathcal E=0$ 时，这两式直接由 §2 得出，此时取 $\mathcal B=0,v=0$，不作非零承诺。

## 6　直接流基准

换回原始坐标。对 $G_F$ 假设所有活跃行也有一组严格正的 Frobenius 乘子。取 $a_F=\langle G_F,G\rangle/\|G_F\|_F^2$。按直接流自己的活跃行定义 $\mathcal V_F$。由[定理 A](flow.md)，$a_F/m\to1$，且活跃行以外的归一化权重为 $O(e^{-c a_F})$。活跃行上 $\langle X_i,G_F\rangle=1$，因此 $\dot a_F/(\sum_i w_i)\to1/\|G_F\|_F^2$。对 $Y_F=G-a_F G_F$，其在 $\mathcal V_F^\perp$ 上的导数按 $a_F$ 计为指数小。其在 $\mathcal V_F\cap G_F^\perp$ 上的分量 $y_F$ 满足
$$
\frac{d y_F}{d a_F}
=-\|G_F\|_F^2\nabla\phi_F(y_F)+O(e^{-c a_F}) ,
$$
其中 $\phi_F$ 用该活跃集按 §2 定义。与 §2 相同，$\phi_F$ 强制趋于无穷且 Hessian 正定。小扰动下先进入任意极小点邻域，再由局部强凸性和指数核卷积得到指数收敛。因此 $Y_F$ 趋于有界常数，$G/m-G_F=O(1/a_F)$。若 $\operatorname{tr}G_F>0$，亦即 $O(1/\alpha)$。此处未要求活跃行张成全部训练行。

## 7　能直接读出的次主阶

对 $0<\kappa<1$，式 (5) 还有一个具体推论。由于 $R_1=o(a^{-\kappa})$，第一行与稳定指数核卷积给出
$$
\boxed{\quad
 y=y_*+a^{-\kappa}H^{-1}\Pi\operatorname{sym}v+o(a^{-\kappa}).
\quad} \tag{11}
$$
这可将积分在 $a/2$ 分开。前半段指数小，后半段乘以 $a^\kappa$ 后用有界收敛，得到积分 $\int_0^\infty e^{-Ht}dt=H^{-1}$。若 $v\ne0$，$\Pi\operatorname{sym}v$ 不会消失，否则 $\operatorname{sym}v\in\mathcal E$，由唯一性它为零，与 $\kappa<1$ 矛盾。

例如一个测试矩阵 $B$ 恰满足 $\langle B,P\rangle=0$。

- 若 $\langle B,v\rangle\ne0$，实际分差为 $a^{1-\kappa}\langle B,v\rangle+o(a^{1-\kappa})$。
- 若 $B\in\mathcal V$，则实际分差恰是 $\langle B,y\rangle$，先看 $\langle B,y_*\rangle$，再看 (11) 的系数。[四个平局](gap.md)属于常数项已严格为正的情况。
- 两种判据都未决定符号时，仍需更低阶的计算。

与命题 C 相同，可见空间中的修正由对称部分驱动，系数取决于数据曲率与 Gram 预条件。在此处，活跃等式完全看不见的慢偏差 $a^{1-\kappa}v$ 驱动 (11)。在[定理 R](face.md)中，不可见方向只剩对称的 $T$，主阶可以在最优面内移动。此时驱动来自有界的可见残差 $Y_*$，产生 $1/\alpha$ 修正。把 (1) 里的 $\kappa$ 直接置零或置一都不能推出命题 C。

## 8　原 96 份数据

[逐份区间](../checks-indep/out/q101_rates.csv)给出最慢指数的严格上下界。中位数按中间两项的均值计算。表内最小值和最大值按种子取极值。

| $k$ | 活跃等式的零空间维度 | 最小指数及种子 | 指数中位数 | 最大指数及种子 |
|---:|---:|---:|---:|---:|
| 1 | 10–20 | 0.05158742，123 | 0.13940014 | 0.24599591，112 |
| 2 | 7–15 | 0.06869768，122 | 0.15164443 | 0.27534890，103 |
| 4 | 3–12 | 0.03696377，116 | 0.12061718 | 0.29873030，119 |

每个数字的绝对舍入及包围误差至多 $2\times10^{-8}$。$G_N$ 的对称部分正定已由[代理目标证书](proxy.md)验证。$G_F$ 的迹为正也可由正乘子和每行的正迹得到。有关贡献边界见[速率文献对照](../q105/rates.md)。因此可使用原始进度 $\alpha$。

对已由[有限轨迹证书](validation.md)保证选中全局解的初值球，式 (2)–(3) 都成立。轨迹的首项系数还随初值改变。在每个球内按绝对连续分布抽初值，几乎必然有精确的 $\alpha^{-\kappa}$ 方向误差以及 $\alpha^{-2\kappa}$ 间隔比亏损。这个判断允许任意小的绝对连续扰动。若将 32 个种子的非负相对方向距离取算术平均，其渐近指数几乎必然是最小值，即上表第三列的指数。因而原 X101 在 $\alpha=64$ 至 $128$ 的局部斜率约 $0.27$ 只能描述那段进度。对于存档中心本身，本文没有逐个包围 (8) 的无穷积分。

直接流在全部 96 份数据上都有严格正活跃乘子，且 $y_{F,*}\ne0$。事实上，把全部活跃行按出现次数等权相加，若它与 $G_F$ 平行，与每条活跃行的内积应相同。[脚本](../checks-indep/q101_rates.py)逐份排除了该条件，即 $y_F=0$ 不是平衡点。因此直接流的非径向偏差有非零极限，归一化方向距离对每个初值恰为 $\Theta(1/\alpha)$。

**验证方法。** 在 [KKT 包围](certificates.md)中取一组活跃行基 $A$。程序验证基上乘子严格为正，其他所有取等或不能由间隔界排除的行都已由这组仿射方程推出，故张成空间确定。可给每条其余活跃行加入任意充分小的正权，并在基上作补偿，保留全部正权。重复行平分权重即可。直接流还用整数投影解核对所有基外非活跃约束严格松弛，以免影响平均行。

对核范数解，先取任意浮点列阵 $M$，以 Arb 包围 $M-A^\top(AA^\top)^{-1}AM$，再把每列对应的矩阵左乘 $Q^\top$ 得列阵 $Z$。令 $B=Z^\top L^{-1} Z$，$D=Z^\top\operatorname{skew} L^{-1}Z$，这里的算子按行展平。用[严格正定检验](gap.md)证明 $B\succ0$，列数与零空间维数相同，因此得到真正的基。对提议的上下界 $l,u$，验证 $D-lB\succ0$ 和某个显式列向量 $w$ 的 $w^\top(D-uB)w<0$。于是 $l<\kappa<u$。

在生成[静态候选](gap.md)后，进入 review/checks-indep 执行

~~~sh
python -IB q101_rates.py /tmp/q101/warm > out/q101_rates.csv
python -IB q101_slow.py > out/q101_slow.txt
~~~
