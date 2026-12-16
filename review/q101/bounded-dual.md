# Q101　有界法向距离时，整个乘积梯度收敛

**结论。** 假设[有界图命题 2](flag.md)式 (3)–(4) 成立。在[增长率定理](dual-rate.md)或[插值定理](interpolation.md)的条件下，
$$
M(s)\longrightarrow M_*=\lim_{s\to\infty}\mathcal A(G)/(2s) .
$$
这包括 $M_*$ 的左右零空间之间的矩阵块。只要求法向坐标有界，不要求它有极限。若没有法向坐标，结论已由有界图命题 2 给出。

## 1　小速度时的能量聚点

记 $W=P(b)+N(b)y$，$\|y\|\le R_0$，取 $R=R_0+1$。沿用[有界图证明](flag.md) §2 的
$$
c(b)=\max_{\|v\|\le R}\min_i m_i(P(b)+N(b)v),\qquad
r_i(b,v)=m_i(P(b)+N(b)v)-c(b),
$$
$$
f(b,v)=-\log\sum_i\omega_i e^{-r_i(b,v)},\qquad
g(s)=f(b(s),y(s)),\qquad d=\|\nabla_v f(b,y)\| .
$$
权重同比放大到至少为 1。由该文式 (7)–(9)、(12) 及 §2.5 中的 $V=o(1)(1+d)$，
$$
-C(1+d)\le g\le0,\quad
\|y'-\nabla_v f\|\le o(1)(1+d),\quad
\int_{s_0}^T\min(1,d^2)\,ds=o(T).
$$
对任意固定 $K<\infty$，在 $|g|\le K$ 的时刻，由该文式 (6) 第二项用于有界辅助变量下 $|f|\le K$ 的部分，水平导数绝对值至多为 $C_K(1+d)V$。该文的 $V=o(1)(1+d)$ 对此次扩充后的有限列表仍成立。故
$$
|g|\le K\quad\Longrightarrow\quad g'\ge d^2/2-o(1). \tag{1}
$$
该文 §2.6 还说明，只要 $s_j\to\infty,\ d(s_j)\to0$，就有 $M(s_j)\to M_*$。下面将这类时刻的结论传给任意时刻。

令 $\mathcal C$ 为沿 $d\to0$ 的所有 $g$ 聚点。它是非空紧集。紧性由上述界及对角选列得到。我们先证明 $\mathcal C$ 不含任何区间。

对任意非空指标集 $I$，取集合 $\mathcal K_I$，其元素 $(v,z)\in\overline B_R\times\mathbb R^I$ 满足存在 $s_j\to\infty$、$\|v_j\|\le R$ 使
$$
v_j\to v,\qquad
r_i(b(s_j),v_j)\to z_i\ (i\in I),\qquad
r_i(b(s_j),v_j)\to+\infty\ (i\notin I).
$$
这些集合有两条性质。

1. 同样的极限可沿**任意**给定的 $s_j\to\infty$ 达到，允许另选 $v_j$。
2. 每个 $\mathcal K_I$ 都是半代数集。

事实上，对每个 $\epsilon>0$，要求存在 $\|w\|\le R$ 使
$$
\|w-v\|<\epsilon,\quad
|r_i(b,w)-z_i|<\epsilon\ (i\in I),\quad
r_i(b,w)>1/\epsilon\ (i\notin I).
$$
这是 $(b,v,z,\epsilon)$ 的半代数条件。固定后三个参数后，沿轨迹的真假最终固定。故能在任意晚时刻成立就会最终成立，对 $\epsilon=1/n$ 依次选取即可得第一条。

为证第二条，作实闭域量词消去，把上述条件写成有限个多项式符号条件的布尔组合。对每个多项式按 $(v,z,\epsilon)$ 展开，系数向量为 $a(b)$，单项式向量为 $m$。若 $a$ 最终非零，则单位方向有极限 $u_1$，因为分量是有界半代数基点函数。当 $u_1^\top m\ne0$ 时它的符号即为最终符号。否则把 $a$ 投影到 $u_1^\perp$，对投影重复。每次降一维，若最终恒零便停止。因此最终符号可由参数的有限个半代数条件决定。再量化 $\epsilon>0$ 即得第二条。这里只使用[半代数分解与选择](https://arxiv.org/pdf/2612.21513#page=5)，没有把真实指数权重当作半代数函数。

对任一 $g_*\in\mathcal C$，沿相应时刻列提取 $y\to v$ 及各 $r_i$ 的广义极限。由 $g$ 有界及正权重，每项均有下界，至少有一项有有限极限。有限项给出 $(v,z)\in\mathcal K_I$，令
$$
h_I(z)=-\log\sum_{i\in I}\omega_i e^{-z_i},
\qquad g_*=h_I(z).
$$
对任意 $(\widetilde v,\widetilde z)\in\mathcal K_J$，由第一条可在同一列基点上逼近。因为 $\nabla^2_{vv}f\preceq C I$（各二次式的 Hessian 平均减去梯度协方差），在实际点展开到比较点并用 $d\to0$，得到
$$
h_J(\widetilde z)\le h_I(z)+C\|\widetilde v-v\|^2 . \tag{2}
$$
把 $\mathcal K_I$ 分成有限个光滑半代数流形。在 $(v,z)$ 所在流形上，式 (2) 沿任意光滑曲线的正、反两个方向都成立，故 $h_I$ 的切向微分为零。由[Sard 定理](https://math.mit.edu/~shaoyunb/18.952/Week_6.pdf#page=4)，这样的临界值合计为零测集。取有限个 $I$ 的并即知 $\mathcal C$ 不含区间。

## 2　从能量收敛传给权重

由 (1)，只要 $g$ 落在与 $\mathcal C$ 不交的固定紧区间，充分晚时便有 $g'>c>0$，否则有该区间内 $d\to0$ 的时刻列。若 $\liminf g<\limsup g$，因 $\limsup g$ 有限且 $\mathcal C$ 紧、内部为空，可在二者之间取这样的非退化区间。反复向下通过它不可能，所以 $g$ 有有限极限。再由 (1) 及 $y'$ 的估计，
$$
\int_s^{s+1}d^2\,dt\to0,\qquad
\sup_{s\le t\le s+1}\|y(t)-y(s)\|\to0 . \tag{3}
$$

任取晚时刻列 $s_j$，由 (3) 可取 $t_j\in[s_j,s_j+1]$ 使 $d(t_j)\to0$。抽取子列，使两列的 $y$ 都趋于同一点 $v$，所有相对分差都有广义极限。两组数据分别记为 $(v,z)\in\mathcal K_I$、$(v,\widetilde z)\in\mathcal K_J$，高度相同。按 §1 第一条，在 $b(t_j)$ 处取另一列坐标 $v_j\to v$ 实现第一组极限。

令 $\xi_j=y(t_j)$，在 $b(t_j)$ 上比较 $\xi_j,v_j$ 及其中点。由每个 $r_i$ 对纤维坐标的 Hessian 一致有界，中点的相对分差等于两端平均加 $o(1)$。令 $p,\widetilde p$ 为两端指数权重归一化后的极限，允许含零分量。则中点的 $f$ 减去两端 $f$ 的平均趋于
$$
-\log\sum_i\sqrt{p_i\widetilde p_i},
$$
和为零时按正无穷计。另一方面在 $\xi_j$ 用 Hessian 上界和 $d(t_j)\to0$ 比较，中点与 $\xi_j$ 的函数值之差上极限至多为零。故由 Cauchy 不等式的取等条件，$p=\widetilde p$。因此两列实际时刻的乘积梯度极限相同。分组与 logistic 权重和指数权重的差趋零，不改变结论。由于 $M(t_j)\to M_*$，每个 $M(s_j)$ 聚点均为 $M_*$，即得所述逐时收敛。
