# Q101　下类在商群中有最大元时的对偶收敛

**命题。** 采用[逐时极限定理](dual-limit.md)的假设及阶的记号。在[全局定理](tame.md)的情形 B 中，若 $\bar L$ 有最大元，则 $M(s)\to M_*$。以下只需[下类有最大阶的证明](cut-dual.md)，不使用上半径证明。这里允许 $L$ 本身没有最大元。

## 1　比较尺度

取 $a\in L$ 代表 $\bar L$ 的最大元，可用 $1+a$ 代替它使 $a\ge1$。称一个非负的半代数基点芽为小量，若它恒零或其阶在商群中严格小于零，记为 $o_H(1)$。取 $B_+\ge1$ 为任意正基点芽，满足 $[B_+]\in H$。写
$$
\Lambda=B_+R^K,\qquad R=(1+\|y\|^2)^{1/2}.
$$
$R$ 取[下半径证明 §1](cut-dual.md)的球内坐标值。下文的 $\Lambda$ 可逐式变大，只使用有限个这样的因子。它们对有限加法和乘法封闭到常数倍。对任一 $B_+$，$aB_+\in L$。反之，若 $D$ 的商阶严格为正，则 $aD^\delta\in U$ 对每个正有理数 $\delta$ 成立。故
$$
\int_{\rho\ge a(b)B_+(b)}\frac{ds}{\rho^2}=\infty,\qquad
(1+\rho/a(b))^K B_+(b)\,o_H(1)\to0 .\tag{1}
$$
第一式来自[下半径证明](cut-dual.md)式 (1)，第二式用 $\rho/(aD^\delta)\to0$，其中 $D$ 可取为 $B_+o_H(1)$ 的倒数。又对每个低维距离 $d_Z$，$a/d_Z=o_H(1)$，因为 $d_Z\in U$。由[增长率证明 §2](dual-rate.md)的 $\|P\|^\delta\in U$，还有 $\log(aB_+)=o(s)$。

使用[下半径证明](cut-dual.md)式 (3) 的同一逆坐标论证。误差项在 $\|q-b\|\le a(b)$ 内由有限个 $Ca(b)/d_Z(b)$ 控制。确切地，合并 $A=DP,N,\nu=\nabla a$ 和 $a$ 的例外集，利用距离的 1-Lipschitz 性及相对导数界，得 $a(q)\sim a(b)$，$\nu=O(a(b)/d_Z(b))$，其余有界系数的归一化导数和变动量也有同一界。因此 (1) 吸收逆坐标论证的全部多项式因子。得到
$$
q-b=o(a(b)),\quad q\to\mathfrak q,\quad
a(q)\sim a(b),\quad y=u/a(b)+o(1),\quad
\Lambda\,o_H(1)\to0 .\tag{2}
$$
最后一项允许取 $q$ 处的芽，因为沿上述位移所有固定非零芽的比值趋于 1。和原文一样，在 $\|y\|\le(\|X\|^2+\|P\|^{-2})^{-1/8}$ 上作纤维选择。此上界的商阶严格为正，故包含实际点及其单位邻域。

## 2　按商阶分组

沿用[下半径证明](cut-dual.md)式 (4)–(5) 的两个纤维估计、参考高度 $c_j$、时间 $d\theta=ds/a^2$、$d\tau=d\theta/R^2$ 和 $d=\|\nabla_yF\|$。由 (1) 对 $B_+=1$，两种时钟都趋于无穷。组宽 $w$ 取未缩放的高度差。对非平凡连续块，遇到以下任一情况就停止。

* $w\le B_+$ 对某个 $B_+$ 成立。
* 对某个高度场 $L_j$ 及有界半代数基点函数 $\xi$，有 $w\le B_+a^2|D\xi[L_j]|$。

否则仍在最大相邻间隔 $\Delta$ 处分开。按[球面证明式 (10)](sphere.md)的场差估计，有 $\|L_j-L_k\|\le Cw/a$，且 $a\|D\xi\|\le C a/d_Z=o_H(1)$。所以停止时可更换代表，因 $B_+ o_H(1)\to0$。分开处有
$$
1/\Delta=o_H(1),\qquad a^2|D\xi[L_j]|/\Delta=o_H(1)
$$
对分开前块中的每个 $j$ 和每个有界 $\xi$ 成立。这里若一个非负比值的商阶不小于零，其倒数就可用某个 $B_+$ 控制，恰好触发停止条件。

按原文记 $L_0$ 为代表场，$V=a^2\sum|D\xi[q']|$，$S=a^2\sum|D\xi[L_0]|$，把全部停止见证加入列表。组内 $w\le B_+(1+S)$，$B_+$ 合并了有限个停止常数。原文式 (6)–(7) 变为
$$
\begin{aligned}
|F-c_j|&\le C(1+Rd+B_+(1+S)),\\
\|q'-L_0\|&\le C\Lambda(1+d+V+S)/a,\\
\|y_\theta-\nabla_y F\|&\le o_H(1)\Lambda(1+d)+C\Lambda V,\\
V&\le2S+o_H(1)\Lambda(1+d),\qquad
\partial_\theta H_0\ge S/2-o_H(1)\Lambda(1+d) .
\end{aligned}\tag{3}
$$
这里 $H_0$ 是按 $D\xi[L_0]$ 符号求和的有界函数。第一式由最近高度估计和组宽给出，第二式只多出组宽的 $B_+$ 因子，第三式的度量误差用 $\nu=o_H(1)$，速度误差用 $a/\|P\|=o_H(1)$。后两式用 $a\|D\xi\|=o_H(1)$。在分隔中点 $m^\circ$ 处，改用 $L_m$，得 $S=o_H(1)\Delta$，$d\gtrsim\Delta/R$。于是 $V\le o_H(1)\Lambda d$，原文式 (7) 后的水平项和竖直误差仍是 $o(d^2)$。所以所有分隔高度只能向上穿过，尾段只留在一个组。

## 3　组内基点速度的阶

按[下半径证明 §3](cut-dual.md)连续作两次有界变换得到 $J$。在第一次变换的下界中，负项至多为 $C\Lambda(1+d)(1+S)$ 乘以竖直乘子。第二次变换仍以定下的 $1+S$ 截断。若 $d\ge C_1\Lambda(1+S)$，正项至少 $cd/R^3$，其余情况负项至多为 $C\Lambda^2(1+S)$。接触高度处用 $f-c_i=0$ 的估计不需要任何宽度界。因此增大 $\Lambda$ 后
$$
\partial_\theta J\ge c d/\Lambda-C\Lambda(1+S)-CV .
$$
合并全部导数例外集并令 $\delta=a/d_{Z_0}=o_H(1)$，$\varepsilon=\sqrt\delta$。将 $\varepsilon$ 加入列表后，(3) 后两式中的 $o_H(1)$ 可取 $C\delta$。由 $\varepsilon\Lambda^2\to0$ 及原文的一侧导数论证，有
$$
\partial_\theta(\varepsilon J+C_2 H_0)
\ge c_2 S+c_3\varepsilon d/\Lambda-C_3\varepsilon\Lambda .\tag{4}
$$
**这里能得到 $S=o_H(1)$。** 否则 $S$ 非零且商阶非负，取 $B_+=\max(1,1/\sqrt S)$。由 (1) 和 (2) 得
$$
\int S\,d\theta\ge \int\frac{ds}{(a(q)B_+(q))^2}=\infty .
$$
这里也包括 $S\to0$ 但 $[S]\in H$ 的情形，此时 $B_+=S^{-1/2}$ 的阶还在 $H$ 中。在 $\rho\ge a(b)B_+(b)$ 上，$(a(q)B_+(q))^{-2}\ge(1-o(1))\rho^{-2}$，故上式最右侧由 (1) 发散。另一方面 $\varepsilon\Lambda=o(S)$，故 (4) 右侧最终至少 $c_2 S/2$，与左侧为有界量的导数矛盾。于是对任意固定增补后的有限列表，均有
$$
\Lambda S\to0,\qquad V\le o_H(1)\Lambda(1+d).\tag{5}
$$
这里及后文各式可先固定全部所需列表再证明。

## 4　组内允许仍有发散的高度差

不需要把组宽加强到常数。对本组每个 $c_j$ 记 $g_j=F-c_j$，$z=R d$。由 (3)、(5) 及[下半径证明](cut-dual.md)式 (4)，在任一固定 $|g_j|\le K_0$ 上，
$$
\frac{dg_j}{d\tau}\ge z^2/2-o(1).
$$
对 $z\to0$ 且 $|g_j|\le K_0$ 的子列，原文 §4 的临界高度证明适用。具体地，实际 $r_i=m_i-c_j$ 在 $|g_j|\le K_0$ 时已有统一下界，$p_i(1+r_i^2)^{3/2}$ 也有固定上界。该文的紧纤维、弧逼近及 Sard 论证因此给出这一范围内的聚点集为零测紧集。若某个 $g_j$ 的广义上下极限不同，在其间取有限闭区间并选 $K_0$ 覆盖它，便可在区间中找到非退化的闭子区间，不含上述聚点。其上 $z$ 有严格正下界，故不可能向下通过。由此**每个 $g_j$ 都有广义极限**。

若这些极限全是正负无穷，对 $\chi(t)=t/(1+|t|)$ 由原文 §4 的估计得到
$$
\partial_\theta\chi(g_j)
\ge \frac{d^2/2-o_H(1)\Lambda}{(1+|g_j|)^2}-CV .
$$
对全部 $j$ 求和。此处按[下半径证明](cut-dual.md)式 (5) 对最近高度有 $\min_j|g_j|\le C(1+Rd)$，组外最近点仍可换成本组端点。因此右侧之和至少为 $c/R^2-C'V$。加足够大倍数的 (4) 后吸收 $V$，因为 (3) 末行的误差系数可取 $C\delta\Lambda$，且 $\varepsilon\Lambda=o(R^{-2})$。这与 $\int d\theta/R^2=\infty$ 矛盾。故有一个固定的 $g_j$ 收敛到有限值。

## 5　奇异值和权重

用这个 $g_j$ 作高度参考。按[下半径证明 §5](cut-dual.md)的单位窗积分，在 $I_s=[s,s+1]$ 有
$$
\int_{I_s}(d/a)^2\,dt=o(1),\qquad
\int_{I_s}(a\|y'\|+\Lambda V/a)\,dt=o(1)
$$
对每个固定的 $\Lambda$ 成立，其中竖直梯度主项 $d/a$ 没有额外因子。取 $t_s\in I_s$ 使 $d/a\to0$。原文 §5.1 的高阶改为 $a/\sigma_i=o_H(1)$。其余非零奇异值均满足 $\sigma_i\le aB_+$，由 §1 至多为次指数阶。标架速度乘 $a\Lambda$ 在 $t_s$ 处趋零，且 $\Lambda a/\sigma_i\to0$ 对每个高阶成立。高阶对数导数的误差至多为 $o_H(1)\Lambda(1+d)/a^2$，所以其沿 $t_s$ 的极限仍等于全时间增长率。

还须处理 Schur 补中可能大于 $a$ 的低阶项。在原文 §5.1 的标架中，$T=\Sigma_{\rm low}+a D_{ll}$，其中 $\Sigma_{\rm low}$ 是 $P(q)$ 的低阶奇异值块。于是
$$
E/a=\Sigma_{\rm low}/a+D_{ll}-(Z_0/a)R_h=O(\Lambda).
$$
后两项按原文估计。第一项仅依赖基点，对每个非零项 $t=\sigma_i/a\le B_+$ 将 $t/(1+t)$ 加入列表。由链式法则，$a|t'|\le(1+B_+)^2 V/a=o(1)$ 在 $t_s$ 成立。第一项的竖直导数为零，故原文未紧化的竖直导数界不变。由此
$$
a\|R_h'\|+a\|(E/a)'\|=o(1).
$$
其余标架误差乘 $E$ 由 $a\Lambda\|A_i'\|\to0$ 吸收，速度扰动乘任意 $\Lambda$ 仍为 $o(1/a)$。于是原文 §5.1 的 Schur 消去和[增长率证明 §3.3](dual-rate.md)的特征向量修正给 $M(t_s)\to M_*$。

最后，[下半径证明 §5.2](cut-dual.md)只用 $g_j$ 有有限极限、单位窗位移界、$\langle\nabla F,X\rangle=O(a)$ 和原竖直方向的导数界。这四项均已保留，第三项由 $a'=O(V)$ 及 (3)、(5) 在 $t_s$ 直接得到。相对分差输运和相对熵等式遂得 $M(s)\to M_*$。
