# Q101　乘积梯度在正指数方向上的逐时收敛

**若增长率定理给出的对偶证书满秩，归一化乘积梯度本身收敛。** 一般秩下，本页证明该证书全部正奇异值所对应的左右方向收敛。[完整对偶极限定理](dual-limit.md)另证包括两侧零空间在内的整个矩阵收敛。先证明任意固定容差的超差时间总长有限。这一步独立于后面的逐时估计。

采用[增长率定理](dual-rate.md)的记号、条件和损失，也允许满足[插值定理](interpolation.md)式 (1) 的轨迹。用 $s$ 为归一化时钟，$M_*$ 为
$\lim\mathcal A(G)/(2s)$，$P_*,Q_*$ 为 $M_*$ 列空间和行空间的正交投影。写
$$
\mathscr D(s)=\|P_*(M(s)-M_*)\|_F+\|(M(s)-M_*)Q_*\|_F .
$$
下文用 $F=-\log\sum_i\omega_i e^{-m_i}$ 和相应的指数平均 $M$，故 $W'=\nabla F+E=WJ(M)+E$，$E=o(1/\|W\|_F)$。成对 logistic 或分组 softmax 的真实 $M$ 与之相差 $O(e^{-m})$，所以得到的两项结论也适用于真实归一化乘积梯度。所有时间估计都可略去一段有限的起始区间。

## 1　超过固定容差的时间总长有限

**命题 1。** 对每个 $\epsilon>0$，
$$
\int_{s_0}^\infty\mathbf1_{\{\mathscr D(s)>\epsilon\}}\,ds<\infty . \tag{1}
$$
若 $\operatorname{rank} M_*=\min(d_1,d_2)$，还存在半代数基点函数 $M_{\rm ref}(q)$，使 $M_{\rm ref}(q(s))\to M_*$ 且
$$
\int_{s_0}^\infty\|M(s)-M_{\rm ref}(q(s))\|_F\,ds<\infty .\tag{1a}
$$
此式从充分晚的时刻起算，$q$ 为下文所选的 $b$ 或 $z$。

**证明。** 取[增长率证明 §§2–3](dual-rate.md)的矩阵图 $P_s=P(q(s))$，$q$ 在有界法向和情形 B 为原基点 $b$，情形 A 为球内基点 $z$。写 $l_i,r_i,\sigma_i$ 为图上左右奇异向量及奇异值，按降序排列并补足标架。$r_i\to r_i^*$，高阶奇异值有对数增长率 $\ell_i$，且
$$
J(M_*)_+=\sum_{\ell_i>0}\ell_i r_i^*(r_i^*)^\top,\qquad
\log(1+\|W-P_s\|_F)=o(s).
$$
以下只考虑 $\ell_i>0$。在每个情形中都有一个半代数基点向量场 $L(q)$ 使
$$
\int_{s_0}^\infty e^{-\delta s}\|W'-DP(q)[L(q)]\|_F\,ds<\infty
\qquad(\delta>0) . \tag{2}
$$

- **有界法向。** 取[有界图证明](flag.md) §2.3 的 $L$。该文式 (8)、(9)、(12) 及 $W=P(b)+N(b)u$ 给出上式被积范数的未加权积分到 $T$ 为 $O(T)$。
- **情形 A。** 取[球内证明](sphere.md)最终停留组的代表场 $L$。该文式 (12)、(13)、(16) 给出
  $$
  \|z'-L\|\le C a\eta,\qquad
  \|W'-DP(z)[L]\|\le C a^2\eta ,
  $$
  因为 $W=P(z)+a D$，$\|D'\|\le C\eta$，$|a'|\le C a^2\eta$。这里 $\eta=d_y+S_\xi+a^{-2}$。由[增长率证明 §2](dual-rate.md)，$\log a=o(s)$，且 $\int_{s_0}^T\eta\,ds=o(T)$。
- **情形 B。** 取[速率引理](upper-rate.md) §4 的 $L$，写 $d=\|N^\top\nabla F\|$，$R=(1+\|u\|^2+\|u_0(b)\|^2)^{1/2}$，$u_0$ 为该文 §2 的惩罚最大点。由[增长率证明 §6](dual-rate.md)，$\log R=o(s)$ 且 $\int_{s_0}^T d/R\,ds=O(T)$。该速率引理式 (7)–(8) 和 §5 给 $V\le C(1+d/R)$，故 $\|W'-DP(b)[L]\|\le C(R+d)$。

上述三个界均推出 (2)。例如将积分分成单位区间后，$e^{-\delta s}$ 足以吸收次指数因子和每段至多线性的积分。插值误差已包含在所引坐标估计中，见[插值定理 §4](interpolation.md)。

对任意 $r_j$ 有
$$
r_i^\top J(M)r_j
=\frac{l_i^\top DP(q)[L(q)] r_j}{\sigma_i}+\varepsilon_{ij},
\qquad \int_{s_0}^\infty|\varepsilon_{ij}|\,ds<\infty . \tag{3}
$$
这是因为 $l_i^\top P_s=\sigma_i r_i^\top$，误差至多为
$$
\frac{\|W'-DP(q)[L]\|+C\|W-P_s\|+\|E\|}{\sigma_i},
$$
且 $\sigma_i=e^{\ell_i s+o(s)}$。式 (3) 右端的主项为半代数基点函数，有广义极限。左端有界，故该极限有限。由[增长率定理 §6](dual-rate.md)已知左端与 $\mathbf1_{i=j}\ell_i$ 的平均绝对差趋零，因而主项极限必是这个数。该节的平均证明对插值同样成立，只在用 $W'=WJ(M)$ 时另有一项 $O(\|E\|/\sigma_i)$。

把标架换成极限只产生逐时趋零的误差。故 $(J(M)-J(M_*))r_i^*$ 可写成趋零项与绝对可积项之和。对 $J_0r_i^*$ 也由反交换关系成立。这些向量张成 $\operatorname{im}P_*\oplus\operatorname{im}Q_*$。固定容差后，第一项最终小于其一半，第二项超过另一半的时间总长有限。由方向数有限即得 (1)。

为得 (1a)，在 (3) 中保留当前标架。对 $\ell_i>0$ 写 $r_i=(v_i,w_i)$，取半代数列向量
$$
B_i(q)=\sum_j r_j\,\frac{l_i^\top DP(q)[L(q)]r_j}{\sigma_i}.
$$
则 $B_i(q(s))\to\ell_i r_i^*$，且 $J(M)r_i-B_i(q)$ 绝对可积。若 $d_1\le d_2$ 且秩为 $d_1$，这些 $v_i$ 的极限为一组正交基乘 $1/\sqrt2$，故由它们组成的方阵 $V$ 最终有一致有界的逆。令 $B_{\rm bot}$ 由 $B_i$ 的末 $d_2$ 个分量组成，取 $M_{\rm ref}^\top=B_{\rm bot} V^{-1}$。因 $M^\top V-B_{\rm bot}$ 绝对可积且 $B_{\rm bot}\to M_*^\top V^*$，得 (1a)。$d_2<d_1$ 时用 $w_i$ 和 $B_i$ 的前 $d_1$ 个分量。这里没有将当前标架换成极限所产生的误差当作可积量。

## 2　统一回到原法向坐标

**命题 2。** 在相同假设下，
$$
\lim_{s\to\infty}\mathscr D(s)=0 . \tag{4}
$$
特别地，当 $\operatorname{rank}M_*=\min(d_1,d_2)$ 时，$M(s)\to M_*$。下面将在原基点 $b$ 上证明
$$
\log(1+\|W'-DP(b)[L(b)]\|)=o(s) \tag{5}
$$
对[速率引理](upper-rate.md)的向量场 $L$ 成立。式 (3) 中除以一个正指数就能消除这一误差。

### 2.1　惩罚最大点的尺度

回到 $W=P(b)+N(b)u,\ \rho=\|u\|$。沿用 §1 情形 B 的 $d,R,u_0$。令 $d_Z(b)$ 表示到任一非空低维闭半代数集 $Z$ 的距离。先证三种情形都满足
$$
R=o(d_Z(b)),\qquad \log R=o(s) . \tag{6}
$$

情形 B 在证明 (2) 时已用到第二式，第一式见[速率引理式 (4)](upper-rate.md)。有界法向时，[有界图证明 §2.5](flag.md)给一列 $d\to0$ 的时刻。速率引理式 (3) 给 $\|u_0\|\le C(1+\rho+d)$，所以 $\|u_0(b)\|$ 在此列有界。该基点函数有广义极限，故全时间有界。

情形 A 要区分原基点 $b$ 与球内基点 $z$。写 $a=h(z)\sim h(b)$，$a=o(d_Z(b))$，$\log a=o(s)$。按[增长率证明 §3.1](dual-rate.md)，对任意预先指定的有限列表都能取一列实际时刻使 $a\eta\to0$。在列表中额外加入[球内证明式 (4)](sphere.md)对下列有界函数逐分量给出的控制函数
$$
f(z,v)=DP(z+h(z)v),\qquad \|v\|\le1 .
$$
对 $A=DP$ 有 $a\sup_{\|v\|\le1}\|DA(z+av)\|=o(1)$。这是因为 $a=o(d_Z)$，每个固定的超滤邻域最终包含这一整球，再用[相对导数估计](flag.md) §2.1 于 $A$ 的各有界分量。于是 $D_v f$ 有界。沿所选时刻列，由该球内估计及式 (13)、(16)，
$$
\sup_{\|v\|\le1}\|DA(z+av)[z'+a'v]\|=O(\eta),\qquad |a'|=o(a) .
$$
因此把方括号换成 $[z']$ 后左侧仍为 $o(1)$。由 $DA=D^2P$ 的对称性，在 $z$ 到 $b$ 的线段上积分得
$$
\|(A(b)-A(z))z'\|\le o(1)\|b-z\|=o(a),
$$
这里用了[球内逆坐标式 (7)](sphere.md)。而 $W'=A(z)z'+O(a^2\eta)$、$N(b)^\top A(b)=0$，所以 $d=o(a)$。由速率引理式 (3)，$\|u_0(b)\|=O(h(b))$ 在此列成立。比值是半代数基点函数，故在整条尾段成立。这就证明 (6)。

### 2.2　邻近纤维点的时间导数

记 $c(b)$ 为[速率引理](upper-rate.md) §2 的惩罚最大值，令
$$
f(t,v)=F(P(b(t))+N(b(t))v)-c(b(t)).
$$
这里 $t$ 也用归一化时钟，$s$ 将是待估计的右端点。$d(t)=\|\nabla_v f(t,u(t))\|$。由 (6)，可直接使用速率引理 §§3–5 的证明。那几节只要求该文式 (4) 的 $R=o(d_Z)$。情形 A 并未假设有任意晚的时刻满足 $d=O(1+\rho)$。

写 $D=d/R$，$V$ 是速率引理式 (7) 所用的有限个对数导数绝对值之和。该文式 (8) 和 §5 给
$$
\int_{s_0}^T D\,dt=O(T),\qquad V\le C+o(1)D,
$$
因为相应的基点函数 $S$ 有界。由该文式 (7)、(9)，
$$
\begin{aligned}
\|u'-\nabla_v f(t,u(t))\|&\le C RV+o(1),\\
\frac d{dt}f(t,u(t))&\ge d^2-C R^2(1+D)(1+V)
\ge d^2/2-C'R^2 .
\end{aligned}\tag{7}
$$
还需在偏离轨迹的点控制 $\partial_t f$。对 $\|v-u(t)\|\le1$，以 $v$ 代替 $u$ 得到的 $R_v\le R+1\le2R$。该文式 (6) 的证明在固定基点上对**所有**法向坐标同时有效，且使用相同的有限列表。因此
$$
|\partial_t f(t,v)|\le C R\big(R+\|\nabla_v f(t,v)\|\big)V . \tag{8}
$$
最后，$f$ 的竖直 Hessian 的最大特征值有统一上界 $C_0$。因为它是各行竖直 Hessian 的加权平均减去竖直梯度的协方差，前者由固定二次式和 $N$ 的等距性控制。

### 2.3　局部积分

由 $\int^T D=O(T)$，每个充分大的 $s$ 都能取 $t_0\in[s-2,s-1]$ 使 $D(t_0)=O(s)$。速率引理式 (3) 给
$$
f(t_0,u(t_0))\ge-C R(t_0)^2(1+D(t_0)),\qquad
f(s,u(s))\le C R(s)^2.
$$
结合 (6)、(7) 得
$$
\log\left(1+\int_{s-1}^s d(t)^2dt\right)=o(s).\tag{9}
$$
在 $[s-1,s]$ 上，取 $B_s\ge1$、$\epsilon_s\to0$，使 $\log B_s=o(s)$，$B_s$ 控制 $\sup R$ 和式 (9) 的积分平方根，并且记 $L_s(t)=B_s+\epsilon_s d(t)$ 后有
$$
\begin{aligned}
\|u'-\nabla_v f(t,u(t))\|&\le L_s(t),\\
|\partial_t f(t,v)|&\le L_s(t)\big(B_s+\|\nabla_v f(t,v)\|\big)\qquad(\|v-u(t)\|\le1).
\end{aligned} \tag{10}
$$
这是 (7)、(8) 中 $RV\le CR+o(1)d$ 的结果。常数在 $B_s$ 中统一增大即可。

## 3　短时间内的平均速度与端点速度

固定任意 $\delta>0$，考虑 $0<h\le h_0=e^{-\delta s}$，$\tau=s-h$，写
$$
A(h)=\left(h^{-1}\int_\tau^s d(t)^2dt\right)^{1/2},\qquad
B=B_s,\quad \epsilon=\epsilon_s .
$$
目标是以下常数**接近 1** 的界
$$
A(h)\le(1+o(1))d(\tau)+C B . \tag{11}
$$
其中 $o(1)$ 对整个 $0<h\le h_0$ 一致。若第一个常数固定大于 1，后面缩小时间区间可能带来正指数损失。

### 3.1　把末点的函数值带回起点比较

沿实际轨迹用 (10) 的两式，
$$
\begin{aligned}
\frac d{dt}f(t,u(t))
&\ge d^2-L_s(t)(B+2d),\\
f(s,u(s))-f(\tau,u(\tau))
&\ge h\big[(1-2\epsilon)A(h)^2-C B A(h)-C B^2\big].
\end{aligned} \tag{12}
$$
反过来，取末值 $v(s)=u(s)$，反向解下式到 $\tau$
$$
v'(t)=-L_s(t)\,\frac{\nabla_v f(t,v(t))}{\sqrt{1+\|\nabla_v f(t,v(t))\|^2}} .
$$
右端连续，对 $v$ 局部 Lipschitz，长度至多 $\int_\tau^s L_s$，故解存在。由 $\|u'\|\le d+L_s$，
$$
\sup_{\tau\le t\le s}\|v(t)-u(t)\|
\le h\big((1+2\epsilon)A(h)+2B\big)=o(1), \tag{13}
$$
末式用了 $h A(h)\le\sqrt h B$。因此整个区间适用 (10)。设 $r=\|\nabla_v f(t,v(t))\|$，则 $r-r^2/\sqrt{1+r^2}\le1$，所以
$$
\frac d{dt}f(t,v(t))\le (B+1)L_s(t).
$$
积分后用 §2.2 的 Hessian 上界，在 $\tau$ 时用 $u(\tau)$ 处切平面加二次项估计。令 $b_h=h((1+2\epsilon)A(h)+2B)$，可得
$$
f(s,u(s))-f(\tau,u(\tau))
\le (B+1)h(B+\epsilon A(h))+d(\tau)b_h+C_0 b_h^2/2 . \tag{14}
$$
比较 (12) 和 (14) 后除以 $h$，简写 $A=A(h)$，于是
$$
(1-2\epsilon-C h_0)A^2
\le d(\tau)((1+2\epsilon)A+2B)+C B A+C B^2 .
$$
若 $A\le B$ 或 $A\le d(\tau)$，(11) 已成立。否则除以 $A$，用 $B^2/A$、$d(\tau)B/A$ 均至多为 $B$，也得到 (11)。

### 3.2　缩小区间

若 $d(s)=0$ 无需估计。否则由连续性知每个 $A(h)>0$。直接微分得
$$
\frac{d A}{d\log h}=\frac{d(s-h)^2-A^2}{2A}
\ge-\varepsilon_s A-C B,\qquad \varepsilon_s\to0 .\tag{15}
$$
这里对 $A\ge CB$ 将 (11) 移项后平方，对较小的 $A$ 直接用 $-A/2$。又存在固定 $K_0$，使 $d$ 在 $[s-1,s]$ 上 Lipschitz 常数至多 $e^{K_0s}$。为核对这一点，$\|W'\|=O(\|W\|)$，$\|\nabla F\|=O(\|W\|)$，$\|\nabla^2 F\|=O(1+\|W\|^2)$，且 $\|N'\|\le CV\le C(1+d/R)$。用 $\log\|W\|=\gamma s+o(s)$ 即可，不用微分 $E$。

取固定 $K>K_0+1$，取 $0<\delta<\min(1,K)$，令 $h_1=e^{-Ks}$。从 $h_0$ 向 $h_1$ 积分 (15)，用 $A(h_0)\le B e^{\delta s/2}$，有
$$
d(s)\le A(h_1)+e^{K_0s}h_1
\le e^{\varepsilon_s Ks}\big(B e^{\delta s/2}+C B Ks\big)+o(1).
$$
所以 $\limsup s^{-1}\log(1+d(s))\le\delta/2$。令 $\delta\downarrow0$，得到 $d$ 的逐时次指数上界。由 (6)、(7) 及[速率引理式 (7)](upper-rate.md) 的 $\|b'-L\|\le C RV+o(1)R(1+D)$，现在有
$$
\|W'-DP(b)[L]\|\le C(R+d),
$$
证明 (5)。

## 4　恢复正指数方向及离散更新

最后统一对原图 $P(b)$ 取半代数奇异值分解。在情形 A，它可以不同于 §1 的球内图。因为 $\|W-P(b)\|=\rho$，由 (6) 及[增长率证明 §4](dual-rate.md)的正定序夹逼，
$$
\frac{\log(I+P(b)^\top P(b))}{2s}\longrightarrow J(M_*)_+ .
$$
因此对每个正指数 $\ell_i$，当前图上的 $\log\sigma_i/s\to\ell_i$。其右基向量 $r_i$ 仍有极限 $r_i^*$，且 $J(M_*)r_i^*=\ell_i r_i^*$。重根内部不必与旧标架一致。

对这张图按 (3) 再计算一次。由 (5) 和 (6)，对每个 $j$ 有
$$
r_i^\top J(M)r_j=
\frac{l_i^\top DP(b)[L(b)]r_j}{\sigma_i}+o(1).
$$
右侧主项是有界的半代数基点函数，故有极限。沿 $M\to M_*$ 的时刻列识别此极限即得 $\ell_i\mathbf1_{i=j}$。再用 $J_0$ 恢复负特征空间，得到 (4)。这里没有对当前时刻的奇异值间隙或标架转速设下界或上界。

**全批量梯度下降。** 在[离散定理](gd.md)的条件下，取该文式 (10) 的插值。它满足[插值定理](interpolation.md)的全部条件，且 $s_j\to\infty$。所以 (4) 对离散状态 $M_j$ 也成立，使用真实损失的归一化梯度即可。满秩时这给出整个序列 $M_j\to M_*$。若只用命题 1，因每段上 $\sup\|M(s)-M_j\|\to0$，(1) 也给出对任意 $\epsilon>0$，
$$
\sum_{j:\,\mathscr D(s_j)>\epsilon}(s_{j+1}-s_j)<\infty .
$$
这里加总的是归一化时间步长。正指数方向上的逐步收敛用命题 2，所有方向的逐步收敛见[完整对偶极限定理](dual-limit.md)。
