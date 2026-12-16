# Q101　不等宽分组从标量初值进入两种增长尺度

**当 $p=|A|<q=|B|$ 时，两个组的分数都无界增长。** 较大组在主方向中消失，仍有确定的幂次 $b\sim C a^{p/q}$。下面证明从标量初始 Gram 阵出发，只要权重有不相交的配对对称性，就会进入[不等组残差](unequal.md)所需的区域。X3 中一条有向匹配符合此条件，具体的正反向修正见[跨组系数](unequal-cross.md)。

## 1　假设与结论

设 $1\le p<q$，$d=p+q$，$P_A,P_B$ 是两个坐标投影。每行 $X_i=\sigma(\sigma\odot m)^\top/2$ 由符号向量 $\sigma$ 和两组各至少选一位的 0–1 掩码 $m$ 生成。每组恰选一位的全部硬行有正权重，其他行的非负权重任意。将坐标划分为单点和不相交的二元组。要求对每个固定掩码，同时反转任意一个块内的所有符号保持权重不变。二元组可跨组，也可位于同组。删除零权重行，将剩下的权重 $\omega_i$ 同比放大或缩小到最小值为 1。这只重标了物理时间，梯度时钟下的轨迹保持不变。

用成对 logistic 损失和梯度时钟
$$
\begin{gathered}
G=U^\top V,\quad L=U^\top U,\quad K=V^\top V,\quad W=[U\ V],
\qquad S=\|W\|_F^2/2,\\
m_i=\langle G,X_i\rangle,\qquad m_*=\min_i m_i,\qquad
\mathcal L=\sum_i\omega_i\log(1+e^{-m_i}),\quad w_i=(1+e^{m_i})^{-1},\\
\frac{ds}{dt}=Z=\sum_i\omega_i w_i,\quad \mu_i=\omega_i w_i/Z,\quad
M=\sum_i\mu_i X_i,\qquad U'=VM^\top,\quad V'=UM .
\end{gathered}
$$
撇号为 $s$ 导数。令
$$
a=\operatorname{tr}(G_{AA})/p,\qquad b=\operatorname{tr}(G_{BB})/q,\quad
Y=G-aP_A-bP_B,\qquad \delta=\|Y\|_F .
$$

**入口定理。** 若 $G(0)=a_0 I,\ L(0)=K(0)=r_0 I,\ r_0\ge |a_0|,\ r_0+a_0>0$，则存在 $A_0,B_0>0$ 使
$$
\boxed{\qquad a\sim A_0 e^{s/p},\qquad b\sim B_0 e^{s/q},\qquad \delta=o(b).\qquad} \tag{1}
$$
这里允许 $r_0=a_0>0$。初值条件要求三个 Gram 子块同时成立。单独指定初始乘积不足以应用此定理。

有两个基本估计。首先，存在 $\eta>0$ 使
$$
m_*\le (a+b)/2-\eta \delta,\qquad
\langle G,M\rangle\le (m_*)_++C. \tag{2}
$$
均匀硬行的平均为 $P_A/(2p)+P_B/(2q)$。若 $\langle X_i,Y\rangle$ 对所有硬行均为零，先平均符号可知每组对角元相同，因组内迹为零而消失。再取各个 $\sigma_j\sigma_k$ 的系数。同组非对角元可单独选中。跨组时可单选较小组一端，再同时选两端，两个方向也都为零。由紧性得到第一式。第二式由[配对定理 §1.3](matching.md)的最小分差行估计得到。

其次，由块符号对称性和闭合方程，$G,L,K,M$ 始终按指定的块分解。写 $J(H)=\left(\begin{smallmatrix}0&H\\H^\top&0\end{smallmatrix}\right)$ 和 $J_0=\operatorname{diag}(I,-I)$，则 $W'=WJ(M)$。有界的 $M$ 保证 $s\to\infty$，否则参数有界而 $Z$ 有正下界。由 $J_0J(M)+J(M)J_0=0$，初值给出的 $(W^\top W)J_0(W^\top W)=\rho^2 J_0$ 保持，其中 $\rho=\sqrt{r_0^2-a_0^2}$。所以
$$
L=\sqrt{GG^\top+\rho^2 I},\qquad K=\sqrt{G^\top G+\rho^2 I},\qquad G'=LM+MK . \tag{3}
$$

## 2　正实权重下的参数方向

对任一块 $C$，令 $S_C=(\operatorname{tr}L_C+\operatorname{tr}K_C)/2$，块下标取主子矩阵。由[配对定理 §1.2 式 (4)](matching.md)与初值的 Gram 下界，
$$
 S_C\ge c\exp\left(\frac{2}{|C|}\int_0^s\operatorname{tr}M_C\,du\right). \tag{4}
$$
二元块的辅助矩阵满足 $\det X\ge\exp\int\operatorname{tr}M_C$，而 $L_C\succeq (r_0+a_0)XX^\top/2$，取迹即得。单点直接用 $X=\exp\int M_{jj}$。由 $\operatorname{tr}M\ge1$，按块大小加权的算术几何均值不等式给出 $S\ge c e^{2s/d}$。结合 $S'=2\langle G,M\rangle$ 和 (2)，必有时刻使 $m_*$ 任意大，因而进入 $\mathcal L<\log 2$。

这里补足[定理 A §2](flow.md)在实权重下所需的方向结论。令
$$
R=\|W\|_F,\quad u=W/R,\quad f=-\log(e^{\mathcal L}-1),\quad
H=f/R^2,\quad \theta=Z/(1-e^{-\mathcal L}),\quad
\nu=R'/R=\langle G,M\rangle/S.
$$
进入低损失后 $0<f\le m_*$，$m_*-f=O(1)$。由 $\omega_i\ge1$ 与 Bernoulli 不等式，$1-e^{-\mathcal L}=1-\prod_i(1-w_i)^{\omega_i}\le Z$，且 $\theta=1+O(e^{-m_*})$。有 $\nabla f=\theta WJ(M)$，$u'=uJ(M)-\nu u$，从而
$$
R\nabla H=\theta u'+(\theta\nu-2H)u,\qquad
H'=\theta\|u'\|_F^2+\nu(\theta\nu-2H)\ge\|u'\|_F^2 . \tag{5}
$$
这里 $0\le\theta\nu-2H=O(R^{-2})$ 由 (2) 和 $m_*e^{-m_*}=O(1)$ 得到。故 $H$ 单调趋于有限正极限 $\gamma/2$，且
$$
m_*/S\to\gamma,\qquad \nu\to\gamma,\qquad \log S=2\gamma s+o(s).
$$

**方向收敛。** 对 $\gamma/2-H$ 应用 [Ji–Telgarsky 引理 3.6，第 7 页](https://arxiv.org/pdf/2006.06657#page=7)。这是开域 $R>1$ 上由多项式、指数和对数组成的光滑可定义函数。把梯度分解为切向与径向分量。在 $\|\nabla_{\rm tan} H\|\ge R\|\nabla_{\rm rad} H\|$ 的时刻，引理取两个常数均为 1，给出消奇函数 $\psi$，使充分晚时
$$
\psi'(\gamma/2-H)\,R\|\nabla H\|\ge1 .
$$
由 (5) 得 $R\|\nabla H\|\le C\|u'\|$，于是 $\|u'\|\le-C(\psi(\gamma/2-H))'$。其余时刻由径向估计直接得到 $\|u'\|\le C/R$，也可积。若提前达到极限，(5) 使以后方向恒定。因此 $u$ 有有限弧长并收敛。

**瞬时对齐。** 令 $\ell_i=\langle u',uJ(X_i)\rangle$，一致有界，且 $m_i'=2\nu m_i+R^2\ell_i$。对 $u'$ 的方程再求导，只有 $M'$ 项需要估计。它满足
$$
\begin{aligned}
\langle u',uJ(M')\rangle
&=\sum_i\mu_i'\ell_i=-\operatorname{Cov}_\mu(\ell_i,(1-w_i)m_i')\\
&=-R^2\operatorname{Var}_\mu(\ell_i)-2\nu\operatorname{Cov}_\mu(\ell_i,m_i)+O(R^2e^{-m_*})\le C .
\end{aligned}
$$
最后一步用 $\mathbb E_\mu(m_i-m_*)\le C$。由于 $\langle u',u\rangle=0$，这给出 $(\|u'\|^2)'\le C$。结合 (5) 的可积性得 $u'\to0$，否则每次上升到一个固定正值前都需要一段有正下界的面积。

令 $\Gamma=\lim G/S$。由 $UU^\top-VV^\top$ 守恒，极限因子平衡，故 $\|\Gamma\|_*=1$。由 $u'\to0$ 和非活跃行的指数衰减，$M$ 的每一聚点以及每个时间平均聚点
$$
\overline M=\lim_{k\to\infty}\frac1{s_k}\int_0^{s_k}M\,du
$$
都属于活跃行 $\langle\Gamma,X_i\rangle=\gamma$ 的凸包，并在 $\Gamma$ 的每一非零奇异向量对 $P,Q$ 上满足 $\overline M Q=\gamma P,\ \overline M^\top P=\gamma Q$。这是[定理 A §2.2–2.3](flow.md)的平衡分解，时间平均仍成立是因为条件线性。对平均聚点另有
$$
\operatorname{tr}\overline M_C\le |C|\gamma \tag{6}
$$
由 (4) 与 $S_C\le S$ 得到。

## 3　硬行迫使主方向集中在较小组

取任一平均聚点 $\overline M$。对 A 内的块，已有 (6) 的迹上界。对每个跨组块 $C$，下证
$$
\|\overline M_C\|_{\rm op}\le\gamma . \tag{7}
$$
恰好选择这两位的硬行在符号上取平均，得 $\operatorname{tr}\Gamma_C\ge2\gamma$，故 $\Gamma_C$ 非零。若满秩，§2 的奇异向量条件使 $\overline M_C/\gamma$ 正交。若秩一，写
$$
\Gamma_C=\tau P Q^\top,\qquad
\overline M_C=\gamma PQ^\top+\lambda P^\perp(Q^\perp)^\top,\quad
\tau>0,\qquad h=P^\top Q>0 .
$$
其中 $P,Q$ 为单位向量，垂线取同向旋转 $90^\circ$。于是 $\operatorname{tr}\overline M_C=(\gamma+\lambda)h\ge0$。要证明 $\lambda\le\gamma$，需保留[配对面积公式](matching.md)中旋转角的余弦。

按块取 $W_C=[U_C\ V_C]$，$U_C,V_C$ 分别取这两列。写 $\Phi_C'=\Phi_C J(M_C)$，$\Phi_C(0)=I_4$，故 $W_C=W_C(0)\Phi_C$。对于某个初始平面旋转 $O_0$，令
$$
\binom{X_1}{X_2}=\Phi_C^\top\binom{I_2}{O_0}.
$$
可以选择 $\cos\vartheta_0>0$ 的旋转，使
$$
\frac1{\sqrt S}\binom{X_1}{X_2}\ \longrightarrow\ \binom{P}{Q} z^\top,\qquad z\ne0 . \tag{8}
$$
理由是 §2 中的参数方向收敛和因子平衡给出 $W_C^\top/\sqrt S\to\binom{P}{Q} v^\top$，其中 $\|v\|^2=\tau$。

- 若 $r_0=a_0>0$，有 $W_C(0)=\sqrt{r_0}[E\ E]$，$E^\top E=I_2$。取 $O_0=I_2$ 即有 $\binom{X_1}{X_2}=W_C^\top E/\sqrt{r_0}$。$W_C$ 的列始终在 $E$ 的列空间中，故 $v^\top E\ne0$。
- 若 $r_0>|a_0|$，$W_C(0)$ 满列秩。固定左逆给出 $\Phi_C=W_C(0)^\dagger W_C$，故 $\Phi_C^\top/\sqrt S$ 的极限为非零矩阵，列空间为 $\operatorname{span}\{\binom{P}{Q}\}$。取 $O_0$ 为恒等或旋转 $\pi/4$ 时，两个初始平面的和是 $\mathbb R^4$，至少一个在极限映射下非零。

与[配对定理 §1.2](matching.md)相同，$O=X_2X_1^{-1}$ 是旋转，$\cos\vartheta>0$ 始终保持，且
$$
(\log\det X_1+\log\cos\vartheta)'=\operatorname{tr}M_C/\cos\vartheta .
$$
由 (8) 和 $OX_1=X_2$，$OP\to Q$，故 $\cos\vartheta=P^\top OP\to h$。又 $\det X_1\le C S$。积分后沿定义 $\overline M$ 的序列除以 $s_k$，得到
$$
0\le\gamma+\lambda=\operatorname{tr}\overline M_C/h\le2\gamma .
$$
这就证明了 (7)。此处无需对易行的符号覆盖做额外假设。

现在 (6)–(7) 给出 $p\gamma\ge\operatorname{tr}_A\overline M\ge1/2$。另一方面 $S\ge p|a|+q|b|$，由 (2) 和 $p<q$，
$$
2m_*\le S/p-c(|b|+\delta).
$$
于是 $\gamma=1/(2p)$，$\Gamma=P_A/p$。再由 §2 的**瞬时**奇异向量条件，
$$
a\sim S/p,\quad |b|+\delta=o(a),\qquad
M_{AA}\to I_p/(2p),\quad M_{AB},M_{BA}\to0. \tag{9}
$$
多选 A 的行相对最小分差至少高 $c a$，故 $\operatorname{tr}_A M=1/2+O(e^{-c a})$。

## 4　分离较大组的增长

记 $S_B=(\operatorname{tr}L_{BB}+\operatorname{tr}K_{BB})/2$。关键是跟踪扣去较小组主项后的总量
$$
T=S-pa\ \ge\ S_B\ \ge\ \|G_{BB}\|_*\ \ge\ q|b| .
$$
前两步都由矩阵分解的核范数上界得到。由 (2) 和 $S\ge p|a|+q|b|$，$S'\le S/p+C$，从而 $S\le C e^{s/p}$。另一方面，(4) 证明中的辅助矩阵给出 $\det L\ge c\exp(2\int_0^s\operatorname{tr}M\,du)\ge c e^{2s}$。以对角元乘积控制行列式，
$$
c e^{2s}\le\det L\le
\left(\frac{\operatorname{tr} L_{AA}}{p}\right)^p
\left(\frac{\operatorname{tr} L_{BB}}{q}\right)^q
\le C S^p T^q,\qquad T\ge c e^{s/q}. \tag{10}
$$

**两个导数估计。** 由 (3)，
$$
\|L-aP_A-|b|P_B\|_F+\|K-aP_A-|b|P_B\|_F\le C(1+\delta).
$$
事实上，实对称矩阵取绝对值在 Frobenius 范数下为 1-Lipschitz，在两矩阵各自的本征基之间逐项用 $\big||x|-|y|\big|\le|x-y|$ 即可。将此用于 $J(G)$ 与 $J(aP_A+bP_B)$，再用 $0\le\sqrt{x^2+\rho^2}-|x|\le\rho$。进一步，展开 $L^2$ 的 AA 块得到
$$
2a(L_{AA}-a I_p)
=a(Y_{AA}+Y_{AA}^\top)+(YY^\top)_{AA}+\rho^2 I_p
-(L_{AA}-a I_p)^2-L_{AB}L_{BA}.
$$
所以 $L_{AA}$ 和 $K_{AA}$ 都是 $aI_p+\operatorname{sym}Y_{AA}+O((1+\delta^2)/a)$。由 (9)、$\operatorname{tr}Y_{AA}=0$ 和 $\delta=o(a)$，在 $G'=LM+MK$ 中取 A 组迹得
$$
pa'=a+O(1)+o(1)\delta,\qquad
T'=2\langle G_{BB},M_{BB}\rangle+O(1)+o(1)\delta . \tag{11}
$$
具体地，主项为 $2a\operatorname{tr}_A M=a+O(a e^{-ca})$。与 $Y_{AA}$ 对称部分相乘的只有 $M_{AA}-I_p/(2p)=o(1)$，跨组 Gram 块为 $O(1+\delta)$，与它相乘的梯度块也趋零。第二式从 $T'=2\langle G,M\rangle-pa'$ 得到，A 和跨组内积的余项同样受控。

**相对误差可积。** 令 $E=T-qb\ge0$。由 (2)、(11)，充分晚时
$$
T'\le T/q-c(\delta+E)+C,\qquad
|T'|\le C(1+T)+o(1)\delta . \tag{12}
$$
两式结合得 $\delta=O(T)$。将第一式除以 $T$，利用 (10) 积分得
$$
\int^\infty \frac{\delta+E}{T}\,ds<\infty,\qquad
T\sim T_0 e^{s/q},\quad T_0>0 .
$$
后一个结论利用 $\log T-s/q$ 有下界且导数正部至多为可积函数 $C/T$。

**回到每个时刻。** 由上述 Gram 估计，$\|G_{BB}'\|\le C(1+|b|+\delta)=O(T)$，故 $G_{BB}/T$ 是 Lipschitz 的。又
$$
\left\|\frac{G_{BB}}{T}-\frac{I_q}{q}\right\|_F
\le (\delta+E/\sqrt q)/T
$$
可积，故左端趋零。于是 $b\sim T/q$。代回 (11)，
$$
T'/T=(2/q)\operatorname{tr}_B M+o(1)\ \ge\ 1/q+o(1).
$$
和 (12) 比较得 $\delta/T\to0$。最后由 (9) 和 §2 有 $\log a=s/p+o(s)$，故 $(1+\delta)/a$ 可积。由 (11) 第一式，$\log a-s/p$ 也趋于有限常数。这证明了 (1)。

特别地，易行比任一硬行多出至少 $b/2-o(b)$ 的分差。其归一化梯度质量为 $O(e^{-c b})$。对任一 $R>q/p$，(1) 使 $2b<a<b^R$ 最终成立。硬行的对数配分函数至多按 $1+\delta$ 增长，故也满足[不等组残差 §3 式 (7)](unequal.md)的最后一个入口条件。那里进一步证明 $Y$ 收敛并给出初值邻域，具体正反向首项见[跨组系数](unequal-cross.md)。
