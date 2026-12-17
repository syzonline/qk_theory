# Q107　显式正则化路径能读出命题 C 的哪一部分

**X235、X236。** 在原报告分布上，两条正则化路径在 $15,51$ 两个坐标的差都给出 $4\lambda/(5\alpha)$。这个结论只比较同一进度的首个修正项。要在整个可见空间成立，联合流和核范数路径各自选到的组间方向还须满足 §3 的条件。即使硬层完整、初值平衡且各向同性，[每查询 28 键的样本](counterexamples.md)也会破坏全空间等式。

## 1　对象、尺度与结论

取[定理 R](face.md)的有限正权 logistic 损失 $L$ 和 $F=-\nabla L$。在固定数据上比较直接流 D、联合流 J 与下列两个全局最小点随 $\mu\downarrow0$ 形成的路径
$$
  \mathrm F:\ L+\mu\|G\|_F^2/2,\qquad
  \mathrm N:\ L+\mu\|G\|_* .
$$
每个对象分别取 $\alpha=\operatorname{tr}G/d$。记 $T=\operatorname{diag}(I_{d/2},-I_{d/2})$，$W=\{I,T\}^\perp$，$G=\alpha I+tT+Y$，$Y=\Pi_W G$，$b=t/\alpha$。这里 $t$ 是矩阵系数。训练时间另计。令 $\mathcal K=d\nabla^2_W\phi(Y_*)=2\mathcal H$，$\mathcal S_B Z=(BZ+ZB)/2$，$B=I+bT$。以下要求硬行凸包在 $W$ 上包围零，即 [条件 (1)](face.md)。

**Q107-P，CONFIRMED。** 在原八位分布 $|\gamma|\le1/4$（零权行删除）下，记 $\lambda=2\operatorname{artanh}\gamma$。直接流任意初值，联合流取原报告初值或任何保证极限方向 $B_J=I+b_JT,\ |b_J|<1$ 且 $\alpha\to\infty$ 的初值。前者由[配对定理](matching.md)保证，满足 [(I)](flow.md) 也足够。对每个对象有
$$
  Y=Y_*+e/\alpha+O(\alpha^{-2}),\qquad
  Y_*=\Pi_W[\lambda E_{15}+\log(1-\gamma^2)E_{55}].
$$

| 对象 | $e_{15}$ | $e_{51}$ | B 组对角 $e_{jj}$ |
|---|---:|---:|---:|
| D | 0 | 0 | 0 |
| J | $4\lambda/5$ | $4\lambda/5$ | $2(Y_*)_{jj}/(1-b_J)$ |
| F | $-32\lambda/15$ | $8\lambda/15$ | $-2(Y_*)_{jj}$ |
| N | $-4\lambda/3$ | $4\lambda/3$ | 0 |

A 组对角及其他坐标的 $e$ 均为零。两条流用[定理 R](face.md)和[完整硬层曲率](matching.md)即可。硬行的配权为 $\exp\langle\lambda E_{15}+\log(1-\gamma^2)E_{55},X\rangle$ 乘共同常数，消去倾斜后均匀。丢掉 $E_{55}$ 会改变可见对角残差。两条路径的证明如下。

## 2　如何在平坦方向上解出全局路径

证明同时适用于完整硬层、对各查询符号独立反转不变的对角例子，只要三位层两种组数 $(2,1),(1,2)$ 各有正权行。反转不变性可以在合并相同行后检查。原分布只要求同时反转第 1、5 位，其余位单独反转。固定子空间 $E$ 因而为对角加 $15,51$，对角例子取纯对角。损失对这些反转共轭不变，故在 $E$ 中两边梯度都属于 $E$。所有训练行张满矩阵空间，因为硬行张满 $T^\perp$，三位层有非零 $T$ 分量。所以 $L$ 严格凸。每个 $\mu>0$ 两问题都有唯一全局最小点且属于 $E$。

满秩时令 $Q_{\mathrm F}=G$，$Q_{\mathrm N}=\operatorname{polar}G$。只需在给定大 $\alpha$ 下求解
$$
   \widehat F:=dF/\operatorname{tr}F=dQ/\operatorname{tr}Q=:\widehat Q .
   \tag{1}
$$
两迹为正时，$\mu=\operatorname{tr}F/\operatorname{tr}Q$ 就给出完整凸 KKT。以下以 $u=1/\alpha$ 为小参数，在 $Y$ 和 $t$ 有界的邻域构造解。记 $M(Y)$ 为硬行按 $p_i e^{-\langle X_i,Y\rangle}$ 归一化后的均值。按行展开得
$$
 \widehat F=dM(Y)+O(e^{-\alpha/2}),\qquad
 \Pi_W dM(Y)=-\mathcal K(Y-Y_*)+O(\|Y-Y_*\|^2).
$$
各指数小量乘 $u$ 的任意固定负幂仍光滑平坦地延拓到 $u=0$。这是有限和的直接性质，将 $e^{-c/u}$ 在 $u\le0$ 置零即可。$Y_*$ 在 $E$ 中，$\mathcal K$ 保持 $E\cap W$ 且在其上可逆。

**核范数。** 特殊二阶块记为 $\left(\begin{smallmatrix}x&h\\j&z\end{smallmatrix}\right)$。大 $\alpha$ 下其行列式与所有单坐标块为正。极因子的二阶块为
$$
  \frac{1}{\sqrt{(x+z)^2+(h-j)^2}}
  \begin{pmatrix}x+z&h-j\\j-h&x+z\end{pmatrix}.
$$
其他块为单位阵。故 $\langle T,Q_{\mathrm N}\rangle=0$ **精确成立**，且 $\Pi_W\widehat Q_{\mathrm N}=u\operatorname{skew}Y+O(u^2)$。纯对角例子的极因子就是 $I$。

硬行对 $T$ 方向没有数据力。将 $\langle T,F\rangle=0$ 乘 $2e^{3\alpha/2}$，记
$$
 C_\pm(Y)=\sum_{\operatorname{tr}X_i=3/2,\ \langle T,X_i\rangle=\pm1/2}
             p_i e^{-\langle X_i,Y\rangle}.
$$
得到 $C_+(Y)e^{-t/2}-C_-(Y)e^{t/2}+O(e^{-\alpha/2})=0$。两常数严格正，包括原分布的端点。极限根为
$t_0=\log[C_+(Y_*)/C_-(Y_*)]$，在此处对 $t$ 的导数为 $-\sqrt{C_+C_-}$。联立 (1) 的 $E\cap W$ 投影，极限雅可比为分块下三角阵，对角块均可逆。隐函数定理给出 $t=t_0+O(u)$，$Y=Y_*-u\mathcal K^{-1}\operatorname{skew}Y_*+O(u^2)$。

**Frobenius。** 此时 $\widehat Q_{\mathrm F}=I+u(tT+Y)$。将 (1) 取 $T$ 的内积并除以 $du$，极限方程为 $-t=0$。同一论证给出 $t=O(\alpha e^{-\alpha/2})$，
$Y=Y_*-u\mathcal K^{-1}Y_*+O(u^2)$。

上述解在充分大进度上确实满秩，且 $\mu$ 分别渐近于 $e^{-\alpha+\phi(Y_*)}/d$ 与 $e^{-\alpha+\phi(Y_*)}/(d\alpha)$（依次 N、F）。由连续性覆盖充分小的正 $\mu$，唯一性排除其他分支。原分布在 $15,51$ 上的 $\mathcal K$ 矩阵为 $\frac18\left(\begin{smallmatrix}4&1\\1&4\end{smallmatrix}\right)$，在组内对角零和方向乘 $1/2$。取逆即得表中数值。

## 3　全空间等式的充要条件

**Q107-W，条件式 CONFIRMED。** 保留硬行内点和[定理 R](face.md)的间隔假设。记 $S=\operatorname{sym}Y_*$、$A=\operatorname{skew}Y_*$。允许任意固定正权重。假设 J 选到内部 $B_J$，N 也有内部方向 $G/\alpha\to B_N=I+b_NT$。后一个假设在 §2 的分布中已证，不能仅由硬行内点替代。用 $e=\lim\alpha(Y-Y_*)$ 表示首项系数，则
$$
 \mathcal K e_D=0,\quad \mathcal K e_J=\mathcal S_{B_J}^{-1} S,\quad
 \mathcal K e_F=-Y_*,\quad \mathcal K e_N=-\mathcal S_{B_N}^{-1} A .
 \tag{2}
$$
联合流一式允许非平衡初值。一般核范数路径若只知方向收敛，余项用 $o(1/\alpha)$。

**一般路径的补证。** 令 $l=\log(1/\mu)$。以 $lI$ 比较得两路径损失均为 $O(\mu l^2)$，最小分差至少 $l-O(\log l)$，硬行凸组合使 $\alpha$ 至少为该值。F 路径有 $\|G\|_F^2\le dl^2+O(1)$，从而 $G/\alpha\to I$。两路径均有 $Y=o(\alpha)$，非硬行相对硬行指数小，(1) 右侧趋于 $I$。于是 $M(Y)\to I/d$。由 $\phi$ 的线性增长与凸性，梯度在充分大的球外有正下界，故 $Y$ 有界并趋于 $Y_*$。对 N 在即时 $I+bT$ 处作[极因子微分](local.md)，$\Pi_W\widehat Q=u\mathcal S_{I+bT}^{-1}\operatorname{skew}Y+O(u^2)$，对 F 使用 $uY$。局部强凸先给 $Y-Y_*=O(u)$，再代回得到 (2)。

相减并利用对称与反对称正交，有
$$
\boxed{\ e_J-e_D=e_N-e_F\quad\Longleftrightarrow\quad
(\mathcal S_{B_J}^{-1}-\mathrm{Id})S=0,\qquad
(\mathcal S_{B_N}^{-1}-\mathrm{Id})A=0.\ }
$$
也就是，若 $b_J\ne0$，$S$ 必须仅跨组，若 $b_N\ne0$，$A$ 必须仅跨组。比较单个坐标时需将两项之和经 $\mathcal K^{-1}$ 后再读取该坐标。一般抽样会混合方向。原分布的跨组坐标构成独立曲率块，故总能读出 $4/5$。当 $\gamma\ne0$，全 $W$ 等式还要求 $b_J=0$。

即使在原分布，也不能对任意满足 (I) 的初值保证 $b_J=0$。固定 $0<b_0<1$，取 $U_0=\sqrt{a B_0}$、$V_0=U_0$，$B_0=I+b_0T$。令 $a\to\infty$，则[定理 F](face.md)中的 $g_0=O(1/a)$，归一化最小奇异值有正下界。固定足够小的 $\beta$，定理 F 的剩余弧长界趋零，故 $b_J$ 可任意接近 $b_0$。将 $U_0$ 乘以充分接近 1 的大于 1 的数，$\Delta\succ0$，严格入口及小弧长界保持。这个论证没有指定原报告某一固定轨迹的 $b_J$ 数值。

**Q107-S，REFUTED。** [等权八位构造](counterexamples.md)从平衡标量初值选到 $b_J>0$，$Y_*$ 是非零的 A 组对角零和矩阵。两条路径满足 §2，$\mathcal K(e_N-e_F)=Y_*$，而 $\mathcal K(e_J-e_D)=Y_* /(1+b_J)$。因此在同进度比较两种“流减路径”也得不到相同向量。这个反例保留硬行内点、标量初值和正权重，失效处是将实际选点的 $\mathcal S_{B_J}$ 换成了恒等算子。

### 3.1　何时能直接确定核范数路径的组间选点

令 $A_1,A_2$ 为 $A$ 的两个组内主块，$a_j=\|A_j\|_F$。沿任何内部极限子列，必须有
$$
 \frac{a_1}{1+b_N}=\frac{a_2}{1-b_N}.
 \tag{3}
$$
若恰有一个 $a_j$ 为正，内部选点不可能。若二者均正，则充分小的 $\mu$ 下核范数解唯一，且
$b_N=(a_1-a_2)/(a_1+a_2)$，式 (2) 的 N 路径余项可取 $O(\alpha^{-2})$。若二者均为零，(3) 没有选点信息，§2 便是一例。

**证明。** §3 的有界残差论证沿任一内部极限子列同样适用。记 $Q=\operatorname{polar}(I+bT+uY)$，则 $Q-I=u\mathcal S_{I+bT}^{-1}\operatorname{skew}Y+O(u^2)$。由正交性，
$$
 \langle T,Q\rangle=-\tfrac12\langle T,(Q-I)^\top(Q-I)\rangle.
$$
两组间的反对称块对右侧首项贡献相消。将 $\langle T,\widehat F-\widehat Q\rangle$ 除以 $u^2$，因数据力的 $T$ 分量指数小，极限在 $Y_*$ 处为
$\tfrac12[a_1^2/(1+b)^2-a_2^2/(1-b)^2]$。这给出 (3)。若两者均正，该函数在内部根的导数严格负。以 $Y,b$ 为未知量，任意紧内部区间上非硬行仍有统一正间隔余量。正交恒等式保证除以 $u^2$ 后方程光滑延拓，$W$ 行对 $b$ 的导数在极限为零。故同 §2 的隐函数论证给出 $b=b_N+O(u)$ 的全局最优分支。

若另有最优点，严格凸的逐行损失迫使两点训练分差完全相同，硬行张满 $T^\perp$，只能沿 $T$ 不同。沿这条线核范数须在其间恒定。但在已构造点固定 $\alpha,Y$，$\partial_b\langle T,Q\rangle$ 为 $u^2$ 乘一个严格正的系数加 $O(u^3)$，故局部严格凸，矛盾。

**四位算例。** 两组各两位，仅取完整硬层，$R=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$，配权正比于 $\exp\langle X,\operatorname{diag}(2R,R)\rangle$。于是 $Y_*=A=\operatorname{diag}(2R,R)$，$b_N=1/3$。由组内 $\mathcal K=\mathrm{Id}/2$，两个反对称块的 $e_N$ 均为 $-3R$，而 $e_F$ 为 $-4R,-2R$。同组两位同步反号保持配权，[配对定理](matching.md)保证平衡标量初值的 J 选到内部，故 $e_J=e_D=0$。这给出与 $k=28$ 互补的失败方式，差异由**路径**选点产生。取块矩阵 $\alpha(1\pm b)I+x_jR$，两块极因子角度相同时 $b=(x_1-x_2)/(x_1+x_2)$。据此求两个非对角方程，再用所有 64 条原始行复算完整 (1)。$\alpha=2048$ 时 $b=0.333659$，两个修正读数均为 $-2.99707$。见[脚本](../checks-indep/q107_selection.py)与[输出](../checks-indep/out/q107_selection.txt)。

## 4　数值复核

[约化 KKT 程序](../checks-indep/q107_paths.py)重新枚举 225 个掩码与两种 $s_1s_5$，以组内对角零和、两个交叉坐标及 $T/\sqrt8$ 为正交基。用复步长微分求雅可比。核范数的 $T$ 方程直接从非硬行求和，乘 $e^{\alpha/2}$，避开硬行的浮点抵消。下表为 $\gamma=0.2$ 的 N 路径，条件数是约化 (1) 雅可比的二范数条件数。存档为 `ba755de:review/checks-indep/out/q101_paths.jsonl`。

| $\alpha$ | 存档 $t$ | 重算 $t$ | 原条件数 | 缩放后 | 重算 $(\alpha(G_{15}-\lambda),\alpha G_{51})/\lambda$ |
|---:|---:|---:|---:|---:|---:|
| 32 | 1.08030 | 0.00863224 | $7.26\times10^6$ | 1.89 | $(-1.23134,1.23131)$ |
| 48 | 0.90007 | 0.00859002 | $2.17\times10^{10}$ | 1.94 | $(-1.26354,1.26354)$ |
| 1024 | — | 0.00850287 | $1.87\times10^{222}$ | 2.04 | $(-1.32989,1.32989)$ |

在 $\alpha=48$ 两个跨组读数与存档相差不足 $5\times10^{-8}$，小 KKT 残差仍允许很大的 $t$ 误差。F 路径在 $\alpha=1024$ 得 $(-2.12868,0.53112)$。[逐点输出](../checks-indep/out/q107_paths.csv)中的差取存档减重算。数值只检查公式与尺度，收敛和全局性由 §2 给出。复现时在 `review/checks-indep` 运行 `OPENBLAS_NUM_THREADS=1 python -IB q107_paths.py > out/q107_paths.csv`。
