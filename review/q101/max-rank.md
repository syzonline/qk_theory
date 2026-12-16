# Q101　联合流在核范数最优集中选到最大秩

**定理 H 的一般形式。** 在[全局间隔定理](tame.md)条件下，令
$$
\mathcal N=\arg\min\{\|G\|_*:\langle X_i,G\rangle\ge1\},\qquad
G_*=\lim_{s\to\infty}G(s)/m(s) .
$$
则
$$
\boxed{\quad\operatorname{rank}G_*=\max_{A\in\mathcal N}\operatorname{rank}A,\qquad
\operatorname{im}A\subseteq\operatorname{im}G_*,\quad
\operatorname{im}A^\top\subseteq\operatorname{im}G_*^\top\quad(A\in\mathcal N).\quad} \tag{1}
$$
结论也适用于[插值定理](interpolation.md)和[固定步长定理](gd.md)的轨迹。无须最优解唯一、存在满秩最优解、对偶证书满秩或严格互补。给定任一最大秩最优解，就能读出真实极限的两个奇异子空间。式 (1) 没有选定子空间内的系数。

[满秩特例及掩码应用](full.md)有一个单独的证明。本页的关键是按**相对大小**将最高增长率的奇异值分组。如果其中某一组相对主项消失，该组累积的增长亏损一定无界。一个静态最优解不能在这样的组上留有正质量。

## 1　准备

仍用 $S=\|W\|_F^2/2,\ m=\min_i\langle G,X_i\rangle,\ \gamma=\lim m/S$。写
$$
H=J(M),\qquad W'=WH+E,\quad \|E\|=o(1/\|W\|),\qquad
B=W^\top W,\quad B'=HB+BH+o(1).
$$
$M$ 是训练行的凸组合，$J$ 为对称提升，撇号对 $s$ 求导。$H$ 一致有界。由 $m\le\gamma S$ 和 $\langle G,M\rangle\le m+C$，
$$
\log\|W\|=\gamma s+o(s),\qquad S'\le2\gamma S+C,\qquad S\le C'e^{2\gamma s} . \tag{2}
$$
取[对偶增长率定理](dual-rate.md)给出的 $M_*$ 和一列 $s_j\to\infty$ 使 $M(s_j)\to M_*$，有 $\|M_*\|_{\rm op}=\gamma$。$H_*=J(M_*)$ 的最高特征值为 $\gamma$，重数记为 $k$。$B$ 的前 $k$ 个特征值都为 $e^{2\gamma s+o(s)}$，其余至多为 $O(e^{(2\gamma-c)s})$，某个 $c>0$，且前 $k$ 维空间收敛到 $H_*$ 的最高特征空间。

对任意 $A\in\mathcal N$，令
$$
D=\gamma J(A)_+\succeq0,\qquad
\operatorname{tr}D=\gamma\|A\|_*=1,\qquad
\operatorname{tr}(DH)=\gamma\langle A,M\rangle\ge\gamma . \tag{3}
$$
$J(A)_+$ 是按谱取正部。最后一式可按 $A$ 的奇异值分解逐项核对，每对左右奇异向量 $p,q$ 对应提升向量 $(p,q)/\sqrt2$。式 (3) 对**每个时刻**都成立。

**用到的半代数近似。** 只需[逐时速度证明](pointwise.md) §1，不依赖该文后面的逐时加强。

- 有同一基点 $b=b(s)$ 的半代数矩阵函数 $W_0=P(b),\ V_0=DP(b)[L(b)]$，使 $1+\|W-W_0\|=e^{o(s)}$，且对每个 $\delta>0$，
  $$
  \int^\infty e^{-\delta s}\|W'-V_0\|\,ds<\infty,\qquad
  1+\|W'(s_j)-V_0(b(s_j))\|=e^{o(s_j)} . \tag{4}
  $$
  $V_0$ 是近似速度，这里不要求它等于 $W_0'$。第一式就是该文式 (2)。第二式取[对偶增长率定理](dual-rate.md) §3 的同一列时刻。该文与[逐时速度证明](pointwise.md) §1 中，有界法向用所选法向梯度趋零，情形 A 用 $a\eta\to0$ 与 $\log a=o(s)$，情形 B 用 $d/R=O(1)$ 与 $\log R=o(s)$。情形 A 的基点取球内坐标 $z$。若直接引用逐时加强，式 (4) 第二项在所有晚时刻成立。
- 每个有界半代数基点函数都有极限，每个标量半代数基点函数最终同号或恒零。这由[选图引理](tame.md)给出。这里及下文的函数都只需在含有基点尾段的半代数开集上定义。

下面将满足 $\int^\infty\|e\|\,ds<\infty$ 且 $\|e(s_j)\|\le C e^{-c_0s_j}$ 的误差记为 $\mathcal E$，其中 $c_0>0$ 可随量而异。每个全时间指数小的量都属于此类。由 (4)，令 $B_0=W_0^\top W_0,\ D_0=V_0^\top W_0+W_0^\top V_0$，则
$$
\|B-B_0\|\le e^{\gamma s+o(s)},\qquad
\|B'-D_0\|\le e^{\gamma s+o(s)}(1+\|W'-V_0\|) .\tag{5}
$$
两者除以任意一个前 $k$ 项特征值后均属于 $\mathcal E$，即使再乘任意 $e^{o(s)}$ 仍然如此。

## 2　分组、投影和尺度的导数

$B$ 的前 $k$ 个特征值与 $B_0$ 的对应项相对误差指数小。先对 $B_0$ 使用半代数有序特征值。任意两项的较小值与较大值之比有极限。将极限为正的项归入同一组，按大小记为 $1,\ldots,l$。组内可比，组间相邻比趋零。$B$ 有相同分组，且每组与组外的谱间距离至少为该组最大值的一个固定正倍数。重根不会在组边界被拆开。

对每一组 $i$，令 $\Pi_i$ 为 $B$ 的该组正交投影，定义
$$
b_i=\operatorname{tr}(\Pi_i B),\quad
A_i=\Pi_i B\Pi_i/b_i,\quad
v_i=\tfrac12(\log b_i)'-\gamma .
$$
$\Pi_i,A_i$ 都有极限，$A_i$ 在组内有统一正下界。并且以下各量都有**半代数基点函数加 $\mathcal E$ 误差**的表示，
$$
\Pi_i,\quad A_i,\quad \Pi_i',\quad A_i',\quad v_i . \tag{6}
$$
证明如下。前两项的近似用 $B_0$ 代入，导数近似是在 $B_0$ 处取相应矩阵函数的微分，作用于 $D_0$。对最后一项用 $Db_i[D_0]/(2b_i)-\gamma$。谱组只需和组外分离，故这些函数及微分在相关开集上光滑且半代数。可用有序正交对角化定义投影，微分按差商的极限定义。

核对误差时，取该组真实的 $b_i$ 为固定单位，把 $B,B_0,B',D_0$ 同除以它。前两者之差为 $e^{-\gamma s+o(s)}$，后两者之差按 (5) 处理。真实归一化导数 $B'/b_i$ 范数至多为 $e^{o(s)}$。归一化后的该组都在 $[c_1,3/2]$ 内，组外的特征值要么趋零，要么趋无穷。沿两矩阵的连线，固定一条围住该区间且和谱分离的闭曲线，例如围住 $[c_1/2,2]$ 的矩形边界。投影可由 $(zI-B/b_i)^{-1}$ 的围道积分给出，在正交特征基上逐项积分即可。一次或两次微分只插入方向矩阵和额外的逆，逆范数一致有界。组内矩阵也可在积分中加因子 $z$ 得到。先固定微分方向 $B'/b_i$ 改变基点，只产生指数小误差。再在新基点将方向换成 $D_0/b_i$，由 (5) 产生 $\mathcal E$ 误差。归一化迹接近 1，作比不改变这一点。此处用同一标量缩放矩阵与微分方向，并没有额外微分该标量。由此得 (6)。

由于 $\Pi_i,A_i$ 有极限，(6) 给出
$$
\int^\infty(\|\Pi_i'\|+\|A_i'\|)\,ds<\infty . \tag{7}
$$
事实上，逐分量将导数写成最终同号函数与绝对可积误差之和。导数积分收敛，最终同号项的绝对积分便有限。

## 3　增长亏损的符号

由 $B'=HB+BH+o(1)$，组内有
$$
\Pi_i A_i'\Pi_i=K_i A_i+A_i K_i+\text{指数小项},\qquad
K_i=\Pi_i(H-\gamma I)\Pi_i-v_i\Pi_i .
$$
这里 $\Pi_i\Pi_i'\Pi_i=0$。在组内对角化 $A_i$，每个元素只需除以两个正特征值的和，故 $\|K_i\|\le C\|A_i'\|+\text{指数小项}$。对一对组内、组外的单位特征向量 $x,y$，特征值分别为 $\lambda,\mu$，微分 $B\Pi_i=\Pi_i B$ 得
$$
(\lambda-\mu)y^\top\Pi_i'x=y^\top B'x
=(\lambda+\mu)y^\top Hx+o(1).
$$
因 $|\lambda-\mu|\le\lambda+\mu$，有 $\|(I-\Pi_i)H\Pi_i\|\le C\|\Pi_i'\|+\text{指数小项}$。不要求 $x,y$ 随时间可微。

记 $\bar v_i$ 为 (6) 中 $v_i$ 的半代数近似，$v_i^+=\max(\bar v_i,0),\ v_i^-=\max(-\bar v_i,0)$。由 (2)，
$$
\int_{s_0}^s v_i\,dt=\tfrac12\log b_i(s)-\gamma s+\text{常数}
$$
有统一上界。因 $\bar v_i$ 最终符号固定，必有 $\int^\infty v_i^+<\infty$。因此 $b_i e^{-2\gamma s}$ 都有极限，若极限为零，必有 $\int^\infty v_i^-=\infty$。

令 $P_0=I-\sum_{i=1}^l\Pi_i$ 表示低于最高指数的部分。由组内、组间估计以及 (6)–(7)，有非负、绝对可积的半代数基点函数 $a$，使沿 $s_j$ 有
$$
\left\|H-\gamma I+\sum_{i=1}^l v_i^-\Pi_i
-P_0(H-\gamma I)P_0\right\|
\le a(b(s))+C e^{-c_2s}. \tag{8}
$$
例如 $a$ 可以取各 $\Pi_i',A_i'$ 半代数近似范数和各 $v_i^+$ 之和的常数倍。这里**没有对低阶块的全时间符号作假设**。


## 4　最优解不能占据消失的组

取 §1 的时刻列 $s_j$。$H(s_j)\to H_*$，$P_0$ 趋于最高特征空间的正交补投影。因此在这些时刻，充分晚时
$$
P_0(H-\gamma I)P_0\preceq-c_3 P_0
$$
对某个 $c_3>0$ 成立。若补空间为空，直接略去。将 (8) 和 (3) 配对得到
$$
\sum_i v_i^-\operatorname{tr}(D\Pi_i)+c_3\operatorname{tr}(D P_0)
\le a(b(s_j))+C e^{-c_2s_j} . \tag{9}
$$

若有一组 $i$ 使 $b_i e^{-2\gamma s}\to0$ 且 $\operatorname{tr}(D\Pi_i)$ 的极限为正，则 $v_i^-$ 是积分发散的非负半代数基点函数，最终严格为正。取小正有理数 $\delta$ 使 $\gamma\delta<c_2$，则 $a_1=a+\|W_0\|^{-\delta}$ 是半代数基点函数，绝对可积，且在 (9) 的时刻最终控制右端。于是 $a_1/v_i^-$ 有广义极限，只能为零，否则 $a_1$ 也不可积。将 (9) 除以 $v_i^-$ 得矛盾。这一步说明了为什么一列对偶收敛时刻就够，同时解释了为什么只知道普通的可积误差不够。

由 (3) 和 $M(s_j)\to M_*$，$\operatorname{tr}(D H_*)=\gamma$，已知 $\operatorname{im}D$ 包含在最高特征空间内。对两个半正定矩阵，配对为零即它们的像空间正交。因而 $\operatorname{im}D$ 只能落在 $b_i e^{-2\gamma s}$ 有正极限的组内。$\operatorname{tr}D=1$ 保证至少一个这样的组。组间相邻比趋零，因此只有第一组存活。特别地
$$
e^{-2\gamma s}B\to B_\infty\ne0,\qquad
\operatorname{im}J(A)_+\subseteq\operatorname{im} B_\infty\qquad(A\in\mathcal N). \tag{10}
$$
又 $S=\operatorname{tr} B/2,\ m/S\to\gamma,\ G/m\to G_*$。由[增长率定理式 (10)](dual-rate.md)，$B=2J(G)_++O(1)$，故 $B_\infty=\gamma\operatorname{tr}(B_\infty)J(G_*)_+$。式 (10) 直接给出秩比较，分别投影到左右两侧就得到 (1)。证毕。

**附带的尺度结论。** $e^{-2\gamma s}m$ 和 $e^{-2\gamma s}S$ 都趋于严格正的常数。若 $r=\operatorname{rank}G_*$，前 $r$ 个奇异值在该尺度上也都有正极限。第 $r+1$ 个的指数仍可以等于 $2\gamma$，本证明没有把它与主项之间的差距写成某个固定幂。
