# Q101　无界法向距离与反复越界

**结论。** 在[分层证明](tame.md)给出的移动坐标中，若法向距离无界，则归一化乘积梯度的算子范数无法在整条尾段上高出 $\gamma$ 一个固定的正数。这一结论使用[大尺度速率引理](upper-rate.md)。法向距离有界时，另见[有界误差判据](flag.md)。

证明改写了 [Ding 预印本 §§5–10](https://arxiv.org/pdf/2612.21513#page=11) 的球面和球内估计。这里研究无界的矩阵因子，采用欧氏度量和正梯度。所有几何选择均为半代数。为容纳真实 logistic 权重，要在能量中增加有界辅助变量，合并高度差有界的层，并消除速度积分中新增的 $\int r^{-2}\,ds$。最后一步同时用到初值条件 (I)、谱间隙 (1) 和高阶奇异值的速率。下文列出全部改动和所用的几何论证。

## 1　假设与两个情形

沿用[有界误差判据](flag.md)的 $W'=WH$、$H=J(M)$、$J_0$、$\gamma$、初值条件 (I) 和固定实权重 $\omega_i\ge1$。令
$$
F(W)=-\log\sum_i\omega_i e^{-m_i(W)},\qquad
p_i=\omega_i e^{F-m_i}.
$$
沿轨道 $W'=\nabla F+\mathcal E$，对任意固定 $K>0$ 有 $\|\mathcal E\|=o(\|W\|^{-K})$。反设存在 $\kappa>0$ 使充分晚时
$$
\|H(s)\|_{\rm op}\ge\gamma+\kappa . \tag{1}
$$
这是[分层证明式 (2)](tame.md)的反设。由[有界误差判据式 (1)](flag.md)，非全局极限必满足它。

令 $W=P(b)+N(b)u$，$\rho=\|u\|$，其中 $P$ 是 $C^3$ 半代数图，$\pi P(b)=b$ 对某个固定线性投影成立，$DP$ 有界且最小奇异值有正下界，$N$ 是 $C^2$ 半代数正交法标架。$b(s)$ 在所有半代数集合上的归属最终确定，记其满维超滤为 $\mathfrak q$。即 $D\in\mathfrak q$ 表示 $b(s)$ 充分晚时总在 $D$ 内，且任何低维半代数集都不属于 $\mathfrak q$。假设
$$
\limsup_{s\to\infty}\rho(s)=\infty,\qquad
\rho=o(d_Z(b)),\qquad d_Z=\operatorname{dist}(\cdot,Z)
$$
对任一非空低维闭半代数集 $Z$ 成立。因此 $d_Z(b)\to\infty$。所有关于基点的函数可限于属于 $\mathfrak q$ 的开集。对另一满维超滤也用相同约定。

下面证明两种可能中至少一项成立。

1. 存在正的半代数函数 $h(b)$，使 $u/h(b)$ 收敛到非零向量。
2. $\rho$ 最终为正，$u/\rho$ 收敛，且 $(b,\rho)$ 在每个半代数集合上的归属最终确定。

这两项都与[分层证明](tame.md)中选图时排除的情形冲突。

**情形 A。** 若存在正半代数函数 $h$ 使 $0<\limsup\rho/h(b)<\infty$，则 $h\to\infty$ 且 $h=o(d_Z)$。后一结论只须选 $\rho/h$ 远离零的子列，再用 $h/d_Z$ 沿 $\mathfrak q$ 存在极限。下面使用球内坐标。

**情形 B。** 否则正半代数函数按 $\rho/h\to0$ 或 $\limsup\rho/h=\infty$ 分为上类 $U$ 与下类 $L$。两类在乘任意正常数时保持。正的常数属于 $L$，每个 $d_Z$ 属于 $U$。对 $l\in L,h\in U$ 有 $l=o(h)$。用[分层证明](tame.md)的切口超滤 $\mathfrak p$，沿它取独立变量 $q=(b,r)$，其中 $b\to\mathfrak q$、$l=o(r),r=o(h)$ 对所有 $l,h$ 成立。特别地 $r\to\infty$、$r=o(d_Z)$。先在这些球面上估计，再在 §6 控制较小半径处的运动。此时尚未假设真实的 $(b,\rho)$ 趋于 $\mathfrak p$。

仅情形 B 需要[大尺度速率引理](upper-rate.md)的以下结论。若 $\sigma(b)$ 正且半代数，$\rho=o(\sigma)$，$0\le\log\sigma(b(s))\le\gamma s+o(s)$，则对任意固定 $B,\delta>0$，充分晚时
$$
\|N^\top\nabla F\|\le B\rho
\quad\Longrightarrow\quad
-\delta\le(\log\sigma(b(s)))'\le\gamma+\delta . \tag{2}
$$

## 2　坐标和速度

### 2.1　相对导数和有界函数

情形 A 取 $q=z$、$a=h(z)$，$z$ 表示可略微移动的球心参数。情形 B 取 $q=(b,r)$、$a=r$。在对应超滤上，对每个半代数标量函数 $g$，
$$
a\|Dg\|\lesssim |g|,\qquad |g|=O(1)\ \Longrightarrow\ a\|Dg\|=o(1). \tag{3}
$$
情形 A 用[相对导数界](flag.md) §2.1 证明中的 $d_Z\|Dg\|\le C|g|$。情形 B 中，对任意固定的 $\mathfrak p$ 成员，沿 $\mathfrak p$ 以 $(b,r)$ 为心、$r/2$ 为半径的球均落在其中。事实上可先取其中一条开带 $l(b)<r<h(b)$，$b$ 限于 $\mathfrak q$ 的一个开集。移动 $b$ 至多 $r/2$ 时，开集边界和相对导数界的例外集都离移动区间远得多，正端点的对数变化至多 $Cr/(d_Z-r/2)=o(1)$。因此带内同时容纳 $[r/2,3r/2]$。对导数界例外集的补集使用此性质即得第一式。第二式把有界函数减去其极限。

对有额外有界变量 $v$ 的函数 $g(q,v)$，令 $h_g=\|D_v g\|$。同[有界误差判据式 (6)](flag.md)的截面选择和链式法则给出
$$
\begin{aligned}
a\|D_qg\|&\lesssim |g|+h_g,\\
|D_qg[w]|&\lesssim(1+h_g)\sum_{\xi}|D\xi[w]|\quad (|g|\le C_0).
\end{aligned} \tag{4}
$$
其中 $\xi(q)$ 是有限个有界半代数函数。在 $g=0$ 时可把 $1+h_g$ 换成 $h_g$。若第一式不成立，沿超滤选择一个截面使右端与左端比值趋零，和 (3) 矛盾。第二式仍按坐标选择有限个截面，使所选线性形式控制所有方向。这两个估计在后文对指定纤维的全部点同时成立。

### 2.2　球面与球内共用的参数化

写
$$
W=\mathcal P(q,y)=P+a\,D(q,y),\qquad A=D_qP,\qquad \nu=\nabla_q a .
$$
此处 $D(q,y)$ 是一个向量，微分用 $D_q,D_y$ 等带下标的符号。情形 B 中 $P=P(b)$、$y=u/\rho$ 在单位球面上，$D=Ny$，$A=(DP,0)$，$\nu=(0,1)$。情形 A 在某个固定闭球 $\|y\|\le R$ 上，取 $R>1+\limsup\rho/h$。此时 $A=DP(z)$，令
$$
X=A(A^\top A)^{-1}\nu,\qquad
k_0=\|X\|^2,\qquad
\tau=\frac{\|y\|^2-1}{1+\sqrt{1-k_0(\|y\|^2-1)}},\qquad D=Ny-\tau X . \tag{5}
$$
由 $a=o(d_Z)$，有 $\nu=o(1)$，根号内最终大于 $1/2$。球面情形约定 $\tau=0$。两种坐标都满足
$$
A^\top D=-\tau\nu,\quad \|D\|^2=1+2\tau,\quad
B=A^\top A+\nu\nu^\top\succ0 .
$$
$B$ 与 $B^{-1}$ 一致有界。式 (5) 使 $\|y\|=1$ 时两个坐标恰好接合，又能消掉缩放引起的主混合项。

取 $\xi$ 包含 $A,N,\nu$ 以及球内的 $X,k_0$ 的全部分量，定义 $R_\xi(v)=\sum|D\xi[v]|$。它们均为有界函数，$aR_\xi(v)\le o(1)\|v\|$，$D_q D[v]=O(R_\xi(v))$。令 $\mathcal H v=Av+(\nu^\top v)D$，则
$$
\mathcal H^\top\mathcal H=B,\qquad
\mathcal H^\top D_yD=0,\qquad
\langle\mathcal H v,D_qD[w]\rangle
=-\langle (D_q A[v])w,D\rangle-\tau(D_q\nu[v])^\top w .
$$
最后一式先沿 $w$ 微分两个恒等式，含 $D_q\tau$ 的项相消，再交换两个二阶导数的次序。球面上只取 $y$ 的切向导数。写 $g=(D\mathcal P)^\top D\mathcal P$，展开 $D_q\mathcal P=\mathcal H+a D_qD$、$D_y\mathcal P=a D_yD$，得到
$$
\begin{aligned}
\|(g_{qq}-B)v\|&\le C a R_\xi(v),&
\|g_{yq}v\|&\le C a^2 R_\xi(v),\\
\|g_{qy}\|&=o(a),&
\|g_{yy}-a^2 I\|&=o(a^2).
\end{aligned} \tag{6}
$$
特别地，$g$ 的二次型与 $\|v\|^2+a^2\|w\|^2$ 一致可比。

**球内逆坐标。** 在 $a=h(b)=o(d_Z(b))$、$\rho/h(b)\le R_0<R$ 的区域内，存在局部 $C^1$ 的选择使
$$
z=b+o(h(b)),\qquad y=u/h(b)+o(1),\qquad z\to\mathfrak q . \tag{7}
$$
任一固定 $\mathfrak q$ 开集最终包含 $b+h(b)\zeta$ 的整个 $\|\zeta\|\le1$ 区域，且 $Dh=o(1)$。沿这一区域 $h/h(b)=1+o(1)$、$A=A(b)+o(1)$、$N=N(b)+o(1)$，由 (3) 积分可见。故
$$
\frac{\mathcal P(b+h(b)\zeta,y)-P(b)}{h(b)}
=A(b)\zeta+N(b)y+o_{C^1}(1).
$$
在 $(0,u/h(b))$ 附近取固定小球，以上式主部的逆作一次不动点迭代，导数范数 $o(1)$ 且中心移动 $o(1)$。唯一不动点随时间局部 $C^1$，给出 (7)。当 $\rho=h(b)$，恰有 $z=b,y=u/h(b)$。这个论证也适用于 §6 中可能有界的正 $h$。

### 2.3　实际速度

沿用 $F$ 表示 $F\circ\mathcal P$，置
$$
d_y=a^{-2}\|\nabla_yF\|,\qquad e_0=a^{-2},\qquad V_\xi=R_\xi(q').
$$
由 $g(q',y')^\top=\nabla_{q,y} F+(D\mathcal P)^\top\mathcal E$ 和 (6)，先解出竖直速度再代入水平速度，得到
$$
\begin{aligned}
\|q'-B^{-1}\nabla_qF\|&\le C a(d_y+V_\xi+e_0),\\
\|y'-a^{-2}\nabla_yF\|&\le d_y/8+C V_\xi+C e_0 .
\end{aligned}\tag{8}
$$
在实际球面和球内 $a=O(\|W\|)$，故可把 logistic 尾部误差纳入 $e_0$。这个界沿所有充分晚的实际时刻成立，不要求所选球面能在整条尾段上使用。

## 3　分隔能量与球面长度

### 3.1　半代数能量和分组

和[有界误差判据 §2.2](flag.md)一样，在 $y$ 之外取单位向量 $z_0$ 及有界标量 $e$，令
$$
f=\sum_i(z_0)_i^2 m_i(\mathcal P(q,y))+e .
$$
只用满足 $|e|\le C,\ \|D_{z_0}f\|\le C$ 的紧纤维，常数取到足以包含实际的 $(\sqrt p,\sum p_i\log(p_i/\omega_i))$。在这些实际值上 $f=F$，$D_{q,y} f=D_{q,y}F$。因此沿轨道微分 $F$ 时，两个辅助变量不贡献导数。应用 (4) 时则将它们和 $y$ 一并视为有界纤维变量。

在各个可达高度 $t=f$ 上选择使 $\|D_y f\|$ 最小的点 $v(q,t)=(y,z_0,e)$。按[该文 §2.4](flag.md) 作有限分解得到 $c_0(q)<\cdots<c_N(q)$，并进一步要求每条可达开带中选择截面各坐标关于 $t$ 的导数绝对值也单调。由链式法则及有界性，任一可达值 $t=f$ 满足
$$
1\le C(1+\|D_y f\|)\sum_j |\partial_t v_j(q,t)| \quad(t\ne c_i),\qquad
\min_i |t-c_i|\le C(1+\|D_y f\|). \tag{9}
$$
第二式因为每个坐标的导数绝对值在某一侧到带端的区间上不小于当前值，积分被该坐标的总变差控制。特别地，沿轨道右端为 $Ca^2(d_y+e_0)$。以下只讨论有限个高度函数，允许只有一条。

对每个 $j$ 记向量场 $L_j=B^{-1}\nabla c_j$，$L_j g=Dg[L_j]$。从全部指标开始递归分组。对连续指标块 $J$，记
$$
w=\frac{\max_{j\in J} c_j-\min_{j\in J} c_j}{a^2}.
$$
由 (3)，任意 $j,k\in J$ 和任一固定的有界半代数函数 $\xi$、正半代数函数 $\psi$ 满足
$$
\|L_j-L_k\|\lesssim a w,\qquad
|(L_j-L_k)\xi|=o(w),\qquad
|(L_j-L_k)\log\psi|\lesssim_\psi w. \tag{10}
$$
对单个指标直接停止。其余指标块遇到以下任一情况也停止。

- $w=O(e_0)$，即未缩放的高度差有界。
- 存在有界半代数函数 $\phi$ 和某个 $j\in J$ 使 $w\lesssim |L_j\phi|$。此时 (10) 对每个 $k\in J$ 给出同一性质。

若均不满足，就在最大的相邻间隔 $\Delta_i=c_{i+1}-c_i$ 处分开两块，重复此过程。由超滤上半代数函数比值的极限性，每个真正分隔处有
$$
\Delta_i\to\infty,\qquad w_i=\Delta_i/a^2,\qquad
L_j\xi=o(w_i) \tag{11}
$$
对分开前块中的全部 $j$ 及任一有界半代数 $\xi$ 成立。此处 $w\le N w_i$。对每个分隔处取 $\beta_i\in[1/3,2/3]$，设
$$
m_i^\circ=c_i+\beta_i\Delta_i,\qquad L_m=B^{-1}\nabla m_i^\circ .
$$
这些分隔高度把值域按最终的组分开。

**每个分隔高度只能从下向上越过。** 在 $F=m_i^\circ$ 处，由 (9)、(11) 得 $d_y\ge c w_i$ 和 $e_0=o(w_i)$。对 $f-m_i^\circ$ 的零集用 (4)，再由 (8)，得
$$
\|q'-L_m\|\le C a(d_y+V_\xi).
$$
将 (4) 第二式所需的有界函数加入列表。由 (3)、(11)，扩大后的 $V$ 满足 $V\le o(w_i)+o(1)(d_y+V)$，故 $V=o(d_y)$。于是
$$
\begin{aligned}
|D_q(F-m_i^\circ)[q']|&\le C(1+a^2 d_y)V=o(a^2 d_y^2),\\
D_yF[y']&\ge a^2 d_y(7d_y/8-CV-C e_0).
\end{aligned}
$$
故 $(F-m_i^\circ)'>0$。本段估计在一个固定的超滤邻域内对所有实际接触点成立。因而只要轨道留在这个邻域，各分隔高度至多被越过一次。

### 3.2　留在一组时的速度积分

在每个最终组中固定一个代表 $j$，写 $L=L_j$。记 $V=\sum_\xi|D\xi[q']|,\ S=\sum_\xi |L\xi|$，允许将任意有限个有界半代数函数加入列表，其中含 (8) 的初始列表及停止分组所用的 $\phi$。因此 $w\lesssim S+e_0$。本节的估计对每个固定的组、每个固定的分隔参数选择，都在一个超滤邻域中同时适用。

实际值 $F$ 在该组时，最近的参考高度若属别组，则本组靠近它的端点到 $F$ 的距离至多为原距离的两倍。因而 (9)、(4)、(8) 依次给出
$$
|F-c_j|\le C a^2(d_y+w+e_0),\qquad
\|q'-L\|\le C a(d_y+w+V+e_0). \tag{12}
$$
各 $L\xi$ 具有固定符号，令 $A_0=\sum\operatorname{sgn}(L\xi)\xi$。由 (3)、(12)，
$$
V\le2S+\epsilon(d_y+e_0),\qquad
A_0'\ge S/2-\epsilon(d_y+e_0) . \tag{13}
$$
其中 $\epsilon$ 可通过缩小邻域任意减小。这是因为 $\sum|D\xi[q'-L]|=o(1)(d_y+S+V+e_0)$。

要控制 $d_y$，用选择截面构造[两次有界变换](flag.md) §2.4。同样在缩小后的开集上将分界及单侧极限取为 $C^1$，按高度的单调性夹逼，故每带的累计增量联合连续到分界。列出尺度变化后的关键估计。令 $\Psi(q,t)$ 为各截面坐标沿高度的累计绝对增量加 $(t-c_0)/(1+c_N-c_0)$，$U_1=\Psi(q,F)$，在可达开带内记 $\zeta=a^2\partial_t\Psi$。由 (9) 有 $\zeta(d_y+e_0)\ge c>0$。有界函数 $\Psi(q,f)$ 对 $(y,z_0,e)$ 的导数范数至多为 $C\zeta(d_y+e_0)$，所以 (4)、(8)、(13) 给出
$$
U_1'\ge \zeta\big[d_y^2/2-C(d_y+e_0)B_0\big],\qquad B_0=S+e_0 .
$$
此处已加入 (4) 所给的有限列表，确定后将 $B_0$ 固定。用 $Z(q,\cdot)$ 表示 $\Psi(q,\cdot)$ 的逆。取 $\Omega(q,0)=0$，在原开带的像内令
$$
\partial_u\Omega(q,u)=\min(1,\partial_u Z(q,u)/(a^2 B_0)).
$$
按右端两项的大小细分，累计 $u$ 或 $Z/(a^2B_0)$ 的增量，得到有界半代数函数。新分界两边导数相同，原分界连续。对 $\Omega$ 用 (4)，扩大列表后，其沿 $q'$ 的水平导数绝对值至多为 $CV$。

于是 $D_0=\Omega(q,U_1)$ 满足
$$
D_0'\ge c_1d_y-C_1(S+V+e_0).
$$
事实上竖直导数将 $U_1'$ 的下界乘 $1/\max(1,\zeta B_0)$。当 $d_y\ge C_2B_0$ 且 $C_2$ 足够大时，所得正项至少为 $c_1d_y$，否则负项至多 $C B_0$。在 $F=c_i$ 的右累积接触点，由 (4) 的零集估计和 (8) 得
$d_y^2\le C(d_y+e_0)(V+e_0)$，故 $d_y\le C(V+e_0)$。将各分界上的 $D_0$ 值加入列表，沿接触序列的差商即给出相同的右侧上极限导数下界。

利用 (13) 加上足够大倍数的 $A_0$，再减小 $\epsilon$，得到
$$
(D_0+C_3 A_0)'\ge c_4(d_y+S)-C_4 e_0
$$
在开带上成立，且接触时刻同样有右侧上极限导数下界。右孤立接触点由一侧连续性处理。按[有界误差判据 §2.4](flag.md)对连续函数作比较，在停留于一组的任意紧区间 $I$ 上，
$$
\begin{aligned}
\int_I (d_y+S+V+\|y'\|)\,ds &\le C\left(1+\int_I a^{-2}\,ds\right),\\
\left|(\log\psi(q))'-L\log\psi\right|&\le C_\psi(d_y+S+e_0).
\end{aligned} \tag{14}
$$
第二式来自 (3)、(12)–(13)，$\psi$ 为任意固定正半代数函数。本估计对任意预先指定的有限列表成立，常数可依赖列表。积分界也适用于单侧极限的端点。在情形 B，后面将取 $\psi=r,\chi_1,\ldots,\chi_k$，其中 $\chi_i$ 是 §5 使用的固定比较函数。

## 4　谱间隙使附加误差可吸收

这里用具体的矩阵动力学。在相应超滤的一个邻域中，充分晚的实际轨道在每个组内都满足
$$
d_y+S\ge c/a . \tag{15}
$$
其中 $S$ 包括本节指定的额外有限个有界函数。对每个固定组和固定的分隔参数，先选列表再取邻域，常数 $c>0$ 不随时间变化。证明分三步。

### 4.1　大于当前尺度的奇异值

选 $P$ 的半代数奇异值分解，补足左右基，记两侧正交阵 $A_1,A_2$，奇异值降序。记 $\sigma_i/a\to\infty$ 的为高阶，其余为低阶。低阶奇异值与 $a$ 的比值有界，左右多出的基向量也放在低阶。把两侧基的分量、$1/a$、$D(q,y)$ 中的有界系数加入 (13) 的列表。后文还会再加入两个矩阵的控制函数。由 (8)、(13)，写 $\eta=d_y+S+e_0$，则
$$
\|A_1'\|+\|A_2'\|+\|y'\|+\left\|\frac d{ds}D(q,y)\right\|\le C\eta,\qquad
|(\log a)'|\le a V\le C a\eta . \tag{16}
$$
这里用 $1/a$ 的导数，不需要 $a$ 单调。

考察 $a\eta$ 任意小的情形。我们将用到
$$
|(\log\sigma_i)'|\le\gamma+\kappa/4
\qquad(\sigma_i\ \text{为高阶}). \tag{17}
$$

**情形 A。** 由 (7)，轨道最终始终在球内坐标中。分隔高度只能单向越过，因此最终在同一组中。先只用 (14) 及 $a\to\infty$，得到每个固定有限列表对应的 $\int_{s_0}^T(d_y+S)\,ds=o(T)$。取 $\psi=\sigma_i$。由 (14) 第二式，$(\log\sigma_i)'-L\log\sigma_i$ 的绝对值平均趋零。$L\log\sigma_i$ 是半代数函数，沿 $\mathfrak q$ 有广义极限。又 $\sigma_i\to\infty$，$\sigma_i\le\|W\|_F+Ca$，$a=O(\|W\|)$，故该极限属于 $[0,\gamma]$。在 $\eta$ 充分小时即有 (17)。

**情形 B。** 对高阶 $\sigma_i$ 有 $\sigma_i\in U$，否则沿 $\mathfrak p$ 有 $\sigma_i=o(r)$。因此整条尾段上 $\rho=o(\sigma_i)$ 且 $\sigma_i\to\infty$，由 $\sigma_i\le\|W\|_F+\rho$ 满足 (2) 的增长上界。真球面上，$N^\top\nabla F$ 的切向分量范数为 $r d_y$，径向分量等于 $r'+O(\|\mathcal E\|)$，因为 $N^\top DP=0$ 且 $N^\top N'$ 反对称。由 (16)，当 $a\eta$ 充分小时，$\|N^\top\nabla F\|\le2r$，用 (2) 即得 (17)。这一使用只要求球面上的真实时刻满足该界。

### 4.2　低阶部分用精确消元

令
$$
\widehat W=A_1^\top W A_2=
\begin{pmatrix}D_h&Y\\ Z&T\end{pmatrix},\qquad
\widehat H=A_2^\top H A_2=
\begin{pmatrix}H_{hh}&H_{hl}\\ H_{lh}&H_{ll}\end{pmatrix}.
$$
高阶方块 $D_h=\operatorname{diag}(\sigma_i)+O(a)$，其余三块均为 $O(a)$。记
$$
R=D_h^{-1}Y,\qquad E=T-ZR .
$$
有 $R=o(1)$，$E/a=O(1)$，这些界在整个固定纤维上一致。若无高阶块则直接取 $E=T$。两者均为半代数函数，对 $y$ 的偏导一致有界。事实上 $D_h/a$ 的逆有界，$\widehat W/a$ 中依赖 $y$ 的部分来自 $D(q,y)$，其导数有界。对 $R,E/a$ 用 (4) 的第二式，把所得有限列表也加入 $S$，有
$$
\|R'\|+\|(E/a)'\|\le C\eta . \tag{18}
$$

先约束高阶块。记 $A_1,A_2$ 的列为 $l_i,r_i$，取高阶 $i,j$ 且 $\sigma_i\ge\sigma_j$。由 $W=P+aD$，
$$
(\widehat H)_{ij}
=\frac{l_i^\top W' r_j}{\sigma_i}+O(a/\sigma_i)
=\mathbf1_{i=j}(\log\sigma_i)'
+O\left(\eta+\frac{a}{\sigma_i}(1+|(\log a)'|)\right).
$$
末式微分 $l_i^\top P r_j=\sigma_i\mathbf1_{i=j}$，两项基变化除以 $\sigma_i$ 后均为 $O(\eta)$。对称性补齐全部高阶项。由 (16)–(17)，取 $a\eta$ 充分小并缩小邻域，就有
$$
\|H_{hh}+R H_{lh}\|_{\rm op}\le\gamma+\kappa/2 . \tag{19}
$$

只用 $H_{hl}=o(1)$ 不足以消去 $Z H_{hl}$，因为 $Z$ 可与 $a$ 同阶。令 $C_j=A_j^\top A_j'$，$K=\widehat H+C_2$，则 $\widehat W'=\widehat W K-C_1\widehat W$。直接微分 $Y=D_h R$ 和 $E=T-ZR$ 得
$$
\begin{aligned}
R'&=K_{hl}+R K_{ll}-(K_{hh}+R K_{lh})R-D_h^{-1}(C_1)_{hl}E ,\\
E'&=E(K_{ll}-K_{lh}R)-\big((C_1)_{ll}-Z D_h^{-1}(C_1)_{hl}\big)E .
\end{aligned}
$$
由 (16)、(18)，写 $\alpha=(\log a)'$，于是
$$
\begin{aligned}
[I\ R]\,\widehat H&=(H_{hh}+R H_{lh})[I\ R]+O(\eta),\\
E(H_{ll}-H_{lh}R-\alpha I)&=O(a\eta).
\end{aligned} \tag{20}
$$

### 4.3　正负一对方向与初值下界

由 (1) 及 $HJ_0=-J_0H$，有一对单位特征向量 $(v,w)$ 和 $(v,-w)$，对应 $\lambda,-\lambda$，其中 $\lambda\ge\gamma+\kappa$，$\|v\|=\|w\|=1/\sqrt2$。设其中任一个在右基中的坐标为 $z=(z_h,z_l)$，对应特征值记为 $\lambda_0$。由 (19) 与 (20) 第一式，
$$
z_h+R z_l=O(\eta).
$$
取 $a\eta$ 足够小使 $|\alpha|\le\gamma/2$。将 $H_{ll}z_l+H_{lh}z_h=\lambda_0 z_l$ 代入 (20) 第二式，得 $(\lambda_0-\alpha)E z_l=O(a\eta)$。因此将 $z_h$ 改为 $-Rz_l$，只移动 $O(\eta)$，而 $\widehat W$ 将新向量映到 $(0,E z_l)$，其范数为 $O(a\eta)$。

转回原坐标并分别取修正向量的和、差的一半，就得到与 $(v,0)$、$(0,w)$ 各相距 $O(\eta)$ 的向量，$W$ 将它们同时映到范数 $O(a\eta)$ 的点。当 $a\eta$ 足够小时，这与[初值条件给出的锥下界](flag.md)式 (2) 矛盾。故 $a\eta\ge c_0>0$。再令 $1/a<c_0/2$ 即得 (15)。本节所用的界只涉及有限个组和有限个函数。因而在情形 B，可要求它们在一个固定的 $\mathfrak p$ 邻域内、充分晚的实际时刻同时成立。

由 (15)，$e_0\le(d_y+S)/(ca)$。把邻域进一步缩小，使 (14) 右端的附加积分可以吸收。最终对位于一个组内的任一紧区间 $I$ 得
$$
\boxed{\quad
\int_I\left(\|y'\|+d_y+S+\big|(\log\psi)'-L\log\psi\big|\right)\,ds\le C_\psi .
\quad} \tag{21}
$$
常数与区间长度和起止点均无关。在情形 A，最终的组固定，故 $y$ 收敛。由 (7) 和 $0<\limsup\rho/h<\infty$，$u/h$ 收敛到非零向量，得到 §1 的第一项。下文只剩情形 B。

## 5　把需要的球面高度延伸到球内

沿 $\mathfrak p$，设 $q=(b,r)$，$a=r$。下面要从一系列较小的比较半径 $h(b)\in L$ 证明 $\rho$ 最终在它们之上。困难在于，轨道降到比较半径以下时，球面坐标可能不再适用，分隔高度的单向性可能被一次球内运动破坏。本节对能导致反复越界的分隔高度构造球内延伸。方法来自 [Ding §9](https://arxiv.org/pdf/2612.21513#page=20)，需保留本问题的辅助变量和真实梯度误差。

### 5.1　比较函数与待延伸的高度

取[下半径选择](tame.md) §4 的固定正半代数函数 $\chi_1,\ldots,\chi_k$。令
$$
H_\lambda(b)=\prod_{\mu=1}^k\chi_\mu(b)^{\lambda_\mu},\qquad
\ell_\lambda=\sum_\mu\lambda_\mu D\chi_\mu/\chi_\mu .
$$
写梯度时把 $\ell_\lambda$ 视为列向量。最后 $\lambda$ 取有理数向量，使 $H_\lambda$ 半代数。选择之前只用 $\ell_\lambda$，它是 $b,\lambda$ 的联合半代数函数。对球面每个参考高度令
$$
J_j(\lambda)=\frac{(L_j)_r}{r}-\ell_\lambda^\top(L_j)_b .
$$
这等于 $L_j\log(r/(C H_\lambda))$，与正常数 $C$ 无关。

只需延伸满足以下条件的分隔高度
$$
|J_i(\lambda)|=O(w_i)\quad\text{沿 }\mathfrak p,\qquad w_i=\Delta_i/r^2 . \tag{22}
$$
事实上，两个最终组的代表 $j,j'$ 若满足 $J_j>0>J_{j'}$，令 $i$ 是递归中首次将它们分开的间隔。由 (10) 对 $r,\chi_\mu$ 应用，
$$
|J_i|\le |J_i-J_j|+|J_j-J_{j'}|\le C_\lambda w_i .
$$
同理，(22) 也给出 $|J_{i+1}|=O(w_i)$。下文固定一个分隔处 $i$，缩写 $\Delta=\Delta_i,\ w=w_i$，$m^\circ=c_i+\beta\Delta$，$L_m=B^{-1}\nabla m^\circ$。由 (11)、(22)，
$$
|(L_m)_r-r\ell_\lambda^\top(L_m)_b|=O(rw),\qquad
L_m\xi=o(w)
$$
对任意固定有界半代数 $\xi$ 成立。

### 5.2　沿半径图的微分

仍令 $(z,r)$ 为独立变量，在球内取 $\|y\|\le2$。固定 $\lambda$，置
$$
\nu=r\ell_\lambda(z),\qquad
\iota v=(v,\nu^\top v),\qquad
D_* g[v]=D_{z,r}g[\iota v].
$$
这相当于沿过当前点的 $r=C H_\lambda(z)$ 的图微分。沿 $\mathfrak p$ 有 $\nu=o(1)$。式 (5) 用这个 $\nu$ 和 $a=r$ 构造 $\mathcal P$。用 $(D_*,D_y)$ 定义 $g=(D\mathcal P)^\top D\mathcal P$，$B_*=\iota^\top B\iota=DP^\top DP+\nu\nu^\top$，球面的 $B=\operatorname{diag}(DP^\top DP,1)$。式 (6) 成立，因 $D_*\nu=r(D\ell_\lambda+\ell_\lambda\ell_\lambda^\top)$ 对称，且有界系数满足 $r\|D_*\xi\|=o(1)$。

令 $V=B_*^{-1}D_* m^\circ$，此处右端微分写成列向量。$\iota V$ 正是 $L_m$ 到 $\iota$ 像空间的 $B$ 正交投影，只改动径向坐标就能落入这个像空间，故
$$
\|\iota V-L_m\|\le C rw,\qquad |D_*\xi[V]|=o(w) \tag{23}
$$
对每个有界半代数 $\xi(z,r)$ 成立，后式用了 (3)。

### 5.3　可在有限个高度中选择

以球内的 $\mathcal P$ 代替球面参数化，使用 §3.1 的同一个辅助能量 $f$ 和紧纤维约束。写
$$
Q=\frac{f-c_i}{\Delta},\qquad D_1=f-m^\circ .
$$
在这里 $c_i,\Delta$ 取自球面。对每个固定 $(z,r,\lambda)$ 在球内按 (9) 的方法选取 $Q$ 的高度分隔点 $\theta_j$。可选择个数至多为某个统一常数 $N_0$，使所有辅助点都满足
$$
\min_j |Q-\theta_j|\le C\frac{1+\|D_y f\|}{\Delta}.
$$
这是因为只用各个高度区间内的单变量导数及变差上界。把值域端点、截面不光滑处、各分量的一二阶导数符号区域的边界加入，半代数胞腔分解保证每个参数纤维的分隔点数有统一上界。沿高度微分 $Q= t$ 时，截面的 $z_0,e$ 导数所乘的系数至多 $C/\Delta$，从而出现分子中的常数 1。

在 $[1/3,2/3]$ 中固定 $N_0+1$ 个相互分开至少 $3\epsilon_0$ 的点，其中 $\epsilon_0>0$ 足够小，记点集为 $\mathcal B_i$。对任一固定 $\lambda$，至少一个 $\beta\in\mathcal B_i$ 在一个 $\mathfrak p$ 成员上与所有 $\theta_j$ 的距离均不小于 $\epsilon_0$，因为这些条件的有限并包含该超滤的一个成员。于是当 $D_1=0$ 时，由 $\Delta\to\infty$ 得
$$
d_*:=r^{-2}\|D_y f\|\ge c w,\qquad r^2d_*\to\infty . \tag{24}
$$
这个选择在取 $\lambda$ 之前只须准备有限个可能的 $\beta$。

### 5.4　球内真实轨迹的单向性

固定满足 (22) 的 $\lambda$ 和上一步选出的 $\beta$。把辅助变量保持不动，令 $D=(D_*,D_y)$。对任意 $\|e_1\|\le1/r$，定义速度
$$
\widehat v=g^{-1}\big(D f+(D\mathcal P)^\top e_1\big),\qquad
V_0=(V,0),\qquad Z=\widehat v-V_0 .
$$
在 $D_1=0$ 处证明 $D D_1[\widehat v]>0$。对任意 $Y=(s_1,t_1)$，记 $|Y|_r=\|s_1\|+r\|t_1\|$。由 (6)、(23) 和 $1/r=o(rw)$，
$$
g(Z,Y)=D D_1[Y]+o(rw)|Y|_r . \tag{25}
$$
确切地，$g(V_0,Y)-\langle B_*V,s_1\rangle$ 的绝对值至多为 $Cr\sum_\xi|D_*\xi[V]|\,|Y|_r$，误差 $e_1$ 给 $O(1/r)|Y|_r$。对 $D_1=0$ 用 (4)、(23)、(24)，
$$
|D D_1[V_0]|\le C(1+r^2 d_*)o(w)=o(r^2 d_*^2).
$$
在 (25) 取 $Y=(0,r^{-2}\nabla_y f)$，有 $D D_1[Y]=r^2d_*^2$，由 $d_*\ge c w$ 可知 $|Z|_r\gtrsim r d_*$。再取 $Y=Z$ 得
$$
D D_1[\widehat v]\ge c|Z|_r^2-o(rw)|Z|_r-o(r^2 d_*^2)>0 .
$$

把以下**点态**条件记为 $\mathcal E_{i,\beta}(z,r,\lambda)$。各项在定义域内，所有分母非零，$\Delta>0$，式 (5) 中根号内至少 $1/2$，$g$ 可逆，且对所有 $\|y\|\le2$、允许的辅助变量 $z_0,e$ 以及 $\|e_1\|\le1/r$ 都有
$$
D_1=0\quad\Longrightarrow\quad D D_1[\widehat v]>0 . \tag{26}
$$
根号与可逆性也对整个球要求。此集合是 $(z,r,\lambda)$ 的联合半代数集合，因为仅用 $\ell_\lambda$、它的导数和辅助能量。没有把真实的指数权重、$C H_\lambda$ 或渐近阶关系放入这个集合的定义。以上证明对满足 (22) 的每个固定 $\lambda$ 给出一个 $\beta\in\mathcal B_i$，其对应的切片属于 $\mathfrak p$。

## 6　排除任意晚的大幅往返

### 6.1　一次选定半径，保留全部有限条件

给定任意 $l\in L$。将 $1/2$ 加入每个 $\mathcal B_i$。对下列有限个 $(b,r,\lambda)$ 的半代数条件同时应用[下半径选择](tame.md) §4。需要固定的数值容差作为该引理中的参数。

- 对每组参数 $\beta\in\prod_i\mathcal B_i$，加入 §2–4 所需的球面邻域，取 (21) 中的测试函数为 $r,\chi_1,\ldots,\chi_k$。这些邻域可与全部 $\lambda$ 作直积，因为列表中只有固定的 $\chi_\mu$。也加入所需的光滑性、正性与定义域条件。
- 加入各 $J_j(\lambda)$ 的三个符号集合。
- 对全部 $i,\ \beta\in\mathcal B_i$，加入 (26) 的集合 $\mathcal E_{i,\beta}$。

由引理可取有理向量 $\lambda$ 和正常数 $C$，使 $h=C H_\lambda\in L$，$h>\max(l,1)$，并且对上述每个集合，只要其 $\lambda$ 切片属于 $\mathfrak p$，就有
$$
(z,h(z))\ \text{沿 }\mathfrak q\text{ 属于该切片},\qquad
\rho(s)\ge h(b(s))\ \Longrightarrow\
(b(s),\rho(s))\ \text{属于该切片}\quad(s\text{ 充分大}). \tag{27}
$$
这是一个有限条件的选择。球面邻域只须使各项**固定常数**的不等式成立。例如 (15) 的证明中先给定由谱隙和[初值锥下界式 (2)](flag.md)所需的容差，再取有限个半代数条件使相对误差小于这些容差。[大尺度速率引理](upper-rate.md)的实际时刻结论直接在整条尾段上使用，未作为半代数条件加入。式 (27) 不要求所选 $h$ 趋于无穷。

现在对每个满足 (22) 的分隔处选 §5.3 保证的 $\beta_i$。其余处取 $1/2$。由 (27)，在 $\rho\ge h(b)$ 的区域内，(21) 对每个留在同一组的时间区间都适用，各 $J_j$ 具有沿 $\mathfrak p$ 的固定符号。

### 6.2　单向性在较小半径处仍成立

对每个满足 (22) 的分隔处，在整条尾段上定义
$$
D_i(s)=
\begin{cases}
F(W(s))-m_i^\circ(b(s),\rho(s)),&\rho(s)\ge h(b(s)),\\
F(W(s))-m_i^\circ(z(s),h(z(s))),&\rho(s)\le h(b(s)).
\end{cases} \tag{28}
$$
下式使用 (7) 的球内逆坐标，取 $R_0=3/2,R=2$。因为 $h\in L$，有 $h=o(d_Z)$，故 (7) 保证 $z\to\mathfrak q$，并在边界处 $z=b$。两式相接连续，内侧公式在边界附近仍有局部 $C^1$ 延伸。

上式由 §3.1 在零点具有严格正导数。下式在零点用 (26) 和 (27)。这里 $D h=h\ell_\lambda$，所以沿半径图的导数正是 §5.2 的 $D_*$。取实际 $z_0=\sqrt p$ 和熵项 $e$，把 $e_1$ 取为 logistic 与 $\nabla F$ 的速度误差。它满足 $\|e_1\|\le1/h(z)$，因为 $h(z)=O(\|W\|)$。故 $\widehat v$ 确为实际球内速度，$D D_1[\widehat v]$ 等于 (28) 下式的导数。这个结论也适用于 $h$ 为大常数的情形。在两片相接处，两种局部表达若同时为零，则各自在邻近的左侧为负、右侧为正。由此 $D_i$ 的任何零点都只能从负穿到正，整条尾段至多有一个零点。再取充分晚时刻，可对所有满足 (22) 的分隔处同时排除零点。

### 6.3　对数半径的比较

在 $\rho\ge h(b)$ 的时间区间上写
$$
v(s)=\log\frac{\rho(s)}{h(b(s))}
=\log\rho-\log C-\sum_\mu\lambda_\mu\log\chi_\mu(b).
$$
对位于第 $j$ 组的任一子区间 $[s_1,s_2]$，由 (21) 有
$$
\left|v(s_2)-v(s_1)-\int_{s_1}^{s_2}J_j(\lambda)(b,\rho)\,ds\right|\le K_\lambda , \tag{29}
$$
其中 $K_\lambda$ 可取为 $r$ 的常数与各 $\chi_\mu$ 的常数乘 $|\lambda_\mu|$ 的和，再对有限个组取最大值。若端点正好位于分隔高度，可从组内逼近。每条分隔高度在该区间内至多被向上越过一次。

若 $\rho\le h(b)$ 在任意晚时仍发生，由 $\limsup \rho/h=\infty$，可取一个两端有限且任意晚的 $\{\rho>h(b)\}$ 连通分支 $(s_1,s_2)$，其中某时刻 $s_*$ 有 $v(s_*)>(N+1)K_\lambda$。端点的 $v$ 均为零。由 (29)，上升段必经过 $J_j>0$ 的某组，下降段必经过 $J_{j'}<0$ 的某组。否则相应一段的总升幅或总降幅至多为 $(N+1)K_\lambda$，达不到 $v(s_*)$。因为符号固定且只能向上越过高度，两个组不同且 $j<j'$。

取首次把这两组分开的间隔 $i$。由 §5.1 它满足 (22)。在上述两个组的相应时刻，$D_i$ 先非正后非负，和 §6.2 最终排除所有零点矛盾。因此 $\rho>h(b)>l(b)$ 最终成立。对每个正常数倍的 $l$ 使用这一结论，得 $\rho/l\to\infty$。

由于 $l\in L$ 任意，而对全部 $h\in U$ 已有 $\rho/h\to0$，可知 $(b,\rho)\to\mathfrak p$。特别地，$\rho\to\infty$。再次利用 §3 的单向越界性质，整条尾段最终只落在一个组内。由 (21) 得 $\int^\infty\|y'\|\,ds<\infty$，所以 $u/\rho=y$ 收敛。由 $\mathfrak p$ 的定义，$(b,\rho)$ 在每个半代数集合上的归属也最终固定。这证明 §1 的第二项，完成无界情形的归约。

## 7　代数复核

[精确计算脚本](../checks-indep/q101_tame.py)在球心、单位球面和单位球外各取一点，复核式 (5) 至 (6) 间的五个度量恒等式。另对固定的 $5\times6$ 矩阵、任意对称生成元和两侧任意反对称标架速度，符号复核式 (20) 前的两个 Schur 导数和 §4.3 的向量修正。[输出](../checks-indep/out/q101_tame.txt)记录有限代数检查，渐近估计由正文给出。
