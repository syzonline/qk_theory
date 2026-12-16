# Q101　乘积梯度何时收敛

**从一个乘积块恢复权重。** 设联合流已经选中秩 $r$ 的主方向。只记录左右奇异空间以外的 $(d-r)\times(d-r)$ **未归一化**乘积，就能以趋零的误差恢复每条样本的相对梯度权重。由这个块能算出有限个非负数。乘积梯度方向收敛当且仅当每个数都有极限，允许极限为 $+\infty$。在[定理 A 条件 (I)](flow.md) 下，这足以推出全局核范数最优。

在 (I) 下，[完整对偶极限定理](dual-limit.md)已证明所有实际轨迹满足 §2 的四个等价条件。这里的恢复公式也适用于仅知损失趋零的轨迹。权重恢复误差趋零本身不足以保证未归一化乘积的速度误差趋零。

## 1　哪些分差还在决定权重

取有限可分的实矩阵 $X_i\in\mathbb R^{d\times d}$，每项损失可乘任意固定权重 $\omega_i>0$。允许重复行。以 Frobenius 内积记
$$
\begin{aligned}
W&=[U\ V],\qquad G=U^\top V,\quad S=\|W\|_F^2/2,\quad m_i=\langle G,X_i\rangle,\\
L&=\sum_i\omega_i\log(1+e^{-m_i}),\quad w_i=\omega_i/(1+e^{m_i}),\quad
\pi_i=w_i/\sum_jw_j,\qquad M=X_\pi=\sum_i\pi_i X_i,\\
ds/dt&=\sum_iw_i,\qquad W_s=WJ(M),\qquad
J(M)=\begin{pmatrix}0&M\\M^\top&0\end{pmatrix}.
\end{aligned}
$$
假定 $L\to0$。条件 (I) 足以保证这一点。由[定理 A §§2–3](flow.md) 和本文 §5 的带权推导，$s,S\to\infty$，且
$$
G/S\to Y=P\Sigma Q^\top,\qquad \|Y\|_*=1,\qquad
\gamma=\min_i\langle Y,X_i\rangle>0,\qquad I_*=\{i:\langle Y,X_i\rangle=\gamma\}.
$$
$P,Q$ 为薄奇异基，$P_\perp,Q_\perp$ 为正交补基。把每个活跃矩阵分成切向和法向两部分，
$$
C_i=P_\perp^\top X_i Q_\perp,\qquad
T_i=X_i-P_\perp C_i Q_\perp^\top,\qquad
N=P_\perp^\top G Q_\perp=(UP_\perp)^\top(VQ_\perp).
$$
记 $\Pi_{\mathcal T}$ 为 $X_i\mapsto T_i$ 的正交投影。下标 $q$ 表示在 $I_*$ 上按概率向量 $q$ 加权，例如 $C_q=\sum q_i C_i$。定义
$$
K=\{q\in\Delta(I_*):T_q=\gamma PQ^\top\},\qquad
\mathcal C=\{C_q:q\in K\},\qquad
\mathcal K=\gamma PQ^\top+P_\perp\mathcal C Q_\perp^\top.
$$
条件 $T_q=\gamma PQ^\top$ 等价于 $X_qQ=\gamma P$ 且 $X_q^\top P=\gamma Q$。因此 $\mathcal K$ 就是定理 A 的候选集，$K$ 是[定理 B](residual.md) 所用的乘子多面体。已知 $K$ 非空、$\operatorname{dist}(M,\mathcal K)\to0$。若写 $K=\{q\ge0:Aq=b\}$，可用首行全 1、其余行为 $T_i-\gamma PQ^\top$ 逐项展开的矩阵 $A$，右端为 $(1,0,\ldots,0)^\top$。删去相关行保留首行，不改变 $K$，因为方程相容。

**定理。** 对每个有限矩阵 $N$，令
$$
q(N)=\arg\min_{q\in K}\{\mathcal R(q)+\langle N,C_q\rangle\},\qquad
\mathcal R(q)=\sum_{i\in I_*}q_i\log(q_i/\omega_i),\qquad
D(N)=C_{q(N)}. \tag{1}
$$
取 $0\log0=0$，$\widetilde q$ 表示将活跃行上的向量在其他行补零。存在常数 $c,\eta>0$，对一切充分晚的 $s$ 有
$$
\begin{aligned}
&\|\pi-\widetilde q(N)\|_1+
\|M-\gamma PQ^\top-P_\perp D(N)Q_\perp^\top\|_F\\
&\hspace{25mm}\le c\big(\|\Pi_{\mathcal T} M-\gamma PQ^\top\|_F+e^{-\eta S}\big)\longrightarrow0 .
\end{aligned} \tag{2}
$$
常数无需依赖 $\sup_s\|N(s)\|$。满秩时按空余块理解，公式直接给出 $K$ 中相对熵最小的一组乘子。一般秩在 (I) 下也有权重极限，须在 $K$ 中再固定选中的矩阵 $X_q=M_*$，见[完整对偶极限式 (2)](dual-limit.md)。

### 1.1　固定线性约束下的一致稳定性

给定列向量为 $a_i$ 的有限矩阵 $A$，考察概率向量上 $Aq=b$ 的可行集。对任意共同的有限线性费用 $z$，记 $q_b$ 为其中 $\mathcal R(q)+z^\top q$ 的唯一最小点。紧性和严格凸性保证存在唯一。对任意两个可行右端，
$$
\|q_b-q_{b'}\|_1\le L_A\|b-b'\|_2 . \tag{3}
$$
若所有列相同，结论显然。否则令 $\delta_A$ 为两组非空列的凸包**不相交**时，所有这类凸包对之间距离的最小值。它严格为正，可取 $L_A=2/\delta_A$。

证明取 $u=q_b,\ v=q_{b'}$，只需考虑 $u\ne v$。设 $I_+=\{i:u_i>v_i\}$，$I_-=\{i:u_i<v_i\}$。若这两组列的凸包相交，就有分别支撑在其上的概率向量 $p^+,p^-$ 满足 $Ap^+=Ap^-$。令 $w=p^+-p^-$。将 $(u,v)$ 改为 $(u-\tau w,v+\tau w)$，对充分小的 $\tau>0$，每个被改变的坐标对都向内收缩，和不变，两个线性约束也不变。分坐标严格凸性使两个目标之和严格下降，矛盾。于是 $b-b'$ 等于 $\|u-v\|_1/2$ 乘以两个相距至少 $\delta_A$ 的凸组合之差。这一证明包括边界右端和重复列。

**与加权最小二乘的关系。** 在可行集有全正点且 $A$ 满行秩、包含总和约束时，最小点也全正。沿总和不变的方向微分一阶条件，得
$$
dq=DA^\top(ADA^\top)^{-1}db,\qquad D=\operatorname{diag}(q).
$$
这个矩阵的转置是 $A^\top$ 的加权伪逆。独立于正对角权重的界见 [Stewart 定理 1](https://www.sciencedirect.com/science/article/pii/0024379589905946) 与 [O’Leary 的可计算界](https://www.sciencedirect.com/science/article/pii/002437959090056I)。按 [Ben-Tal 与 Teboulle 定理 2.1 及第 168 页加权公式](https://www.sciencedirect.com/science/article/pii/002437959090395S)，上述导数是各可逆列基对应右逆的凸组合。列基 $B$ 的右逆把 $A_B^{-1}db$ 在其余坐标补零，系数正比于 $\det(A_B)^2\prod_{i\in B}q_i$。这是已有的 Cauchy–Binet 恒等式。这里直接用 (3)，避免在边界求逆。

### 1.2　证明 (2)

取活跃行上的 Gibbs 权重 $p_i=\omega_i e^{-m_i}/\sum_{j\in I_*}\omega_j e^{-m_j}$。非活跃行与最小分差相差至少 $\eta S$，且 $\min_i m_i\ge\eta S$，必要时减小 $\eta$。由 $w_i/(\omega_i e^{-m_i})=1+O(e^{-\eta S})$ 得 $\|\pi-\widetilde p\|_1=O(e^{-\eta S})$。

$p$ 在活跃概率单纯形上最小化 $\mathcal R(q)+\langle G,X_q\rangle$。限制到 $Aq=Ap$ 后，$\langle G,T_q\rangle$ 恒定，剩下的目标恰好是 (1)。所以 $p$ 与 $q(N)$ 在相同法向费用下仅约束右端不同。式 (3) 给出
$$
\|p-q(N)\|_1\le L_A\|Ap-b\|_2
\le L_A\|T_p-\gamma PQ^\top\|_F .
$$
代入 logistic 误差即证 (2)。特别地，即使 $N$ 发散，也没有把 $\|N\|$ 乘到切向误差上。

**边界和重复。** 令 $I_K=\{i:\exists q\in K,\ q_i>0\}$，可能严格小于 $I_*$。对任意有限费用，$q(N)$ 恰好在 $I_K$ 上严格为正。若某个允许的坐标为零，向使它为正的可行点混合，熵项的单侧导数为 $-\infty$，与最优性矛盾。重复的 $X_i$ 可以合并并把 $\omega_i$ 相加，拆回去时按原权重比例分配。实际 $\pi$ 全程满足这个比例，(1) 也满足。

### 1.3　势函数的绝对误差也趋零

记 $F_*=-\log\sum_{i\in I_*}\omega_i e^{-m_i}$，$\Phi(N)$ 为 (1) 的最小值，$d_p=\|T_p-\gamma PQ^\top\|_F$。则
$$
0\le \gamma\langle G,PQ^\top\rangle+\Phi(N)-F_*
=\min_{q\in K}\operatorname{KL}(q\|p)
=\operatorname{KL}(q(N)\|p)\le C d_p . \tag{2a}
$$
这是未除以 $S$ 的误差界。等式由 $\operatorname{KL}(q\|p)=\mathcal R(q)+\langle G,X_q\rangle-F_*$ 得到。为证上界，记 $B_i=T_i-\gamma PQ^\top$，在 $0\le u\le p,\ \sum u_i B_i=0$ 下最大化 $\sum u_i$。余量 $y=p-u$ 若非零，其正支撑上的 $B_i$ 凸包不含零，否则可向 $u$ 再加一小份。有限多个不含零的凸包到零均有统一正距离，所以
$$
\|y\|_1\le C\Big\|\sum y_i B_i\Big\|_F=C d_p .
$$
充分晚时 $u/\|u\|_1\in K$，且每个坐标至多为 $p_i/(1-\|y\|_1)$。用它比较，最小相对熵至多为 $-\log(1-\|y\|_1)\le C'd_p$。对 $y=0$ 上界直接成立。

作为推论，写 $M^0=X_{q(N)}$，有
$$
\sup_{0\le v\le1}\left|
\int_s^{s+v}\langle WJ(M^0-M),WJ(M)\rangle\,du\right|\to0 . \tag{2b}
$$
事实上，(2a) 左端差值对 $s$ 的导数为 $\langle WJ(M^0-X_p),WJ(M)\rangle$。此处 (1) 的最小点唯一且连续，在两个相邻时刻分别代入对方的最小点夹逼差商即可微分。$X_p$ 换成 $M$ 的导数误差为 $O(Se^{-\eta S})$。对窗口积分即得 (2b)。它只控制有符号的内积积分。

## 2　只看法向费用的充要判据

取 $\mathcal C$ 的不同顶点为 $D_1,\ldots,D_l$，令
$$
\mathcal L=\operatorname{span}\{D_j-D_k:j,k\le l\},\quad
\xi=\Pi_{\mathcal L}N,\quad
r_j=\langle N,D_j\rangle-\min_k\langle N,D_k\rangle,\quad h_j=e^{-r_j}. \tag{4}
$$
所有 $r_j$ 只取决于 $\xi$。任意公共费用，包括发散的公共费用，都已消去。使用 $K$ 的全部顶点在 $\mathcal C$ 中的像也等价，因为额外点的相对费用是现有相对费用的凸组合。

**判据。** 沿实际联合流，下列条件等价。

1. $M(s)$ 收敛。
2. 每条样本的 $\pi_i(s)$ 收敛。
3. $D(N(s))$ 收敛。
4. 每个 $r_j(s)$ 在 $[0,+\infty]$ 中有极限，等价于 $h(s)$ 收敛。

而且 $D(N)$ 与 $h$ 之间的对应延伸为两个紧闭包之间的同胚。以下证明同时给出两个方向的恢复方法。

**从 $D$ 恢复 $q$ 和 $h$。** 在 $K$ 上固定 $C_q=D$，记 $Q(D)$ 为使 $\mathcal R$ 最小的概率向量。约束是将 $C_i$ 的各个坐标追加到 $A$，故由 (3)，$Q$ 在整个 $\mathcal C$ 上 Lipschitz。又 $q(N)=Q(D(N))$。对每个 $D_j$ 任取 $v^j\in K$ 使 $C_{v^j}=D_j$。在 $q=q(N)$ 处沿 $v^j-v^k$ 可正反两个方向微动，因为 $q$ 在 $I_K$ 上严格为正。一阶条件给出
$$
h_j=\frac{\prod_{i\in I_K}(q_i/\omega_i)^{v^j_i}}
{\max_k\prod_{i\in I_K}(q_i/\omega_i)^{v^k_i}} . \tag{5}
$$
取 $0^0=1$。对每个 $D\in\mathcal C$，将 $D$ 分解为顶点的凸组合，按相同系数组合各个 $v^j$，就得到一个映到 $D$ 的可行乘子。由 §1.2 的正性论证，$Q(D)$ 的支撑包含这个乘子的支撑，也包含至少一个 $v^j$ 的支撑。因此对 $q=Q(D)$ 分母始终为正，包括 $D$ 位于边界的情形。任意收敛的 $D(N)$ 都给出收敛的 $q(N)$ 和 $h$。

**从 $h$ 恢复 $D$。** 任取 $h$ 收敛的序列，令 $J=\{j:h_j^*>0\}$，并记 $r_j^*=-\log h_j^*$。$J$ 非空，因为 $\max h_j=1$。在 $\mathcal C_*=\operatorname{conv}\{D_j:j\in J\}$ 上定义仿射费用
$$
R_*\Big(\sum_{j\in J}a_j D_j\Big)=\sum_{j\in J}a_j r_j^*,\qquad a_j\ge0,\quad \sum a_j=1.
$$
表示无关性来自每个有限时刻同一个仿射等式取极限。在 $K$ 中限制 $C_q\in\mathcal C_*$，最小化 $\mathcal R(q)+R_*(C_q)$，得到唯一的 $q_*$。确有 $q(N)\to q_*$。将 (1) 减去公共最小费用，与任一费用为零的顶点原像比较，知最优点的相对费用一致有界。把 $D(N)$ 分解到各顶点，所有 $j\notin J$ 的系数因此趋零。取子列使概率和分解系数同时收敛，极限 $q$ 满足 $C_q\in\mathcal C_*$，相对费用下极限至少为 $R_*(C_q)$。再和每个固定的可行竞争者比较，得到 $q=q_*$。这证明反向唯一性。两个变量均在紧集中，上述双向子列结论说明联合图像的闭包向任一坐标的投影都是连续双射，故为同胚。结合 (2) 和 $q=Q(D)$，四个条件等价。

**有限费用的两种情形。** 不同顶点各有不同的有限极限完全允许，此时 $\xi$ 收敛到一个有限矩阵，由 $r_j-r_k=\langle \xi,D_j-D_k\rangle$ 直接解出。若同一项相对费用存在两个不同的子列极限，则 $M,\pi$ 都不收敛。若只是原始费用有不同聚点，先减去公共项再判断。

更精确地，有限 $\xi$ 的像恰好是 $\mathcal C$ 的相对内部。$q(N)$ 在 $I_K$ 上全正，故可从它减去每个 $v^j$ 的一小份再归一化，得到 $D(N)$ 对所有顶点的严格正凸表示。反之，对相对内点 $D$，从 $D$ 朝远离任一 $C_q$ 的方向稍作延伸仍在 $\mathcal C$，所以存在映到 $D$ 且包含 $q$ 支撑的可行乘子。因此 $Q(D)$ 在 $I_K$ 上全正。在这些坐标上对 $Aq=b,\ C_q=D$ 的熵极小点写一阶条件，梯度属于这两个线性映射转置的像之和，取第二组乘子的相反数为 $N$ 即得 (1)。于是当 $D(N)$ 收敛到相对边界时，必有 $\|\xi\|\to\infty$。收敛到相对内点时，用 (5) 可知所有相对费用都有有限极限。

连续轨迹 $h(s)$ 在紧立方体中的聚点集连通，因为它是尾部像的闭包递减相交。因此若 $h$ 只有有限多个可能聚点，就必然收敛。若 $\xi$ 有两个不同的有限聚点，则有连续统多个聚点，且任一有限聚点都不能是孤立的。这也适用于允许其他子列逃向无穷远的情形，因为有限 $\xi$ 对应所有 $h_j>0$ 的开集，逆映射在那里连续。

## 3　哪些条件足以推出全局最优

在 (I) 下，只要 §2 的任一条件成立，[定理 A §3.2](flow.md) 给出 $\|M_\infty\|_{\rm op}\le\gamma$ 和 $Y/\gamma$ 全局最优。若只需全局最优，可用更弱的窗口条件。记 §2 的连续映射 $D=\mathcal D(h)$。由 (2)，定理 A 式 (4) 等价于存在 $D_*\in\mathcal C$ 使
$$
\sup_{0\le v\le1}\left\|\int_s^{s+v}[\mathcal D(h(u))-D_*]\,du\right\|_F\longrightarrow0. \tag{6}
$$
例如，$h$ 在每个移动单位窗上依测度趋于同一个 $h_*$ 即足够，由紧性及一致连续性可得窗口上的 $L^1$ 收敛。如果 $h$ 在整个尾段一致连续，(6) 反过来蕴含点态收敛。固定一个足够短的正窗长，窗内平均值一致接近起点值，再用 (6)，最后让窗长趋零即可。

**不能从未归一化量直接丢掉误差。** 以 $A_U=U^\top U,\ A_V=V^\top V$ 记两侧 Gram 阵，则
$$
N_s=P_\perp^\top(A_U M+M A_V)Q_\perp.
$$
将 (2) 中的近似代入，主项为 $(P_\perp^\top A_U P_\perp)D(N)+D(N)(Q_\perp^\top A_V Q_\perp)$。余项仅由 (2) 得到的界会多出至多 $O(S)$ 的因子。以上结论没有证出 (6) 自动成立，也没有从多个聚点推出真实流次优。

## 4　一个标量例子

取 $d=2$，四个秩一行 $X_{\sigma\tau}=(1,\sigma)^\top(1,\tau)$，其中 $\sigma,\tau=\pm1$，正权重 $\omega_{\sigma\tau}=\rho^{\sigma\tau}$，$\rho>0$。给定主方向 $Y=e_1e_1^\top$，则 $\gamma=1$，$K$ 要求两侧符号的均值都为零，$\mathcal C=[-1,1]$。写 $N=G_{22}=z$，则
$$
q_{\sigma\tau}(z)\propto \rho^{\sigma\tau}e^{-z\sigma\tau},\qquad
D(z)=\tanh(\log\rho-z),\qquad
(r_{+},r_{-})=(2z_+,2(-z)_+).
$$
这组权重本身满足两个零均值条件。即使 $z/S\to0$，取不同的有界 $z$ 也会给出不同的 $D$。作为纯函数例子，令 $\rho=1,z(s)=\sin(s^2)$，则 $D$ 不收敛而 (6) 成立，$D_*=0$。因为 $-\tanh(\sin u)$ 是零均值周期函数，原函数有界，换元 $u=s^2$ 后分部积分，任意长度至多 1 的窗口积分均为 $O(1/s)$。这条指定的 $z$ 只说明两种判据在函数层面不同。

实际流取 $h=d,\ U_0=\sqrt2 I,\ V_0=0$。同时翻转两符号的对称性保持对角性，写 $G=\operatorname{diag}(a,z)$，则
$$
a=\sinh(2s),\qquad
z_s=2\sqrt{1+z^2}\,\frac{u_+-u_-}{u_++u_-},\qquad
u_\pm=\frac{\rho^{\pm1}}{1+e^{a\pm z}} .
$$
这里两列各自满足 $U_{jj}^2-V_{jj}^2=2$，且 $M_{11}=1$。右端的符号随 $z$ 严格从正变负，唯一零点为
$$
z_0(a)=\log\rho+\operatorname{arsinh}\!\left(e^{-a}\sinh(\log\rho)\right).
$$
该点始终在 $\log\rho$ 与 $2\log\rho$ 之间，故 $z$ 保持有界。右端在有界区间上一致趋于 $2\sqrt{1+z^2}\tanh(\log\rho-z)$。在 $\log\rho$ 的任一固定小邻域外，充分晚时速度指向该邻域且绝对值有正下界，故 $z\to\log\rho$。于是 $G/S\to e_1 e_1^\top$，$D\to0$。当 $\rho\ne1$ 时两项极限费用不同，乘积梯度仍然收敛。

**有理数复核。** [脚本](../checks-indep/q101_entropy.py)把 $\rho=2$ 的四行补零到三维，拆分 $++$ 行的权重，再加入活跃但被迫赋零权的 $(e_1+e_3)e_1^\top$ 与非活跃行 $2e_1e_1^\top$。取 $G_{11}=5\log n,\ G_{12}=G_{21}/2=\log(1+1/n),\ G_{31}=\log n,\ e^{G_{22}}\in\{2,n,1/n\}$，其余为零。所有断言用分数精确计算，[结果](../checks-indep/out/q101_entropy.txt)分别列出切向误差、熵解误差和 logistic 误差。此处检查静态公式，实际流的极限由上段证明。

## 5　附证　固定正权重下的主方向和对齐

这里给出所用主阶事实，避免把任意实权重当成整数重复。将权重同乘正常数使 $\omega_i\ge1$，只改变物理时间单位。记 $m=\min m_i$，$D_0=1-e^{-L}$，$f=-\log(e^L-1)$，$\theta=f/S$。因
$$
e^{-L}=\prod_i(1-w_i/\omega_i)^{\omega_i},\qquad
D_0\le\sum_iw_i
$$
（逐项用 $1-(1-u)^a\le au$，$a\ge1$），[定理 A §2.1](flow.md) 中的不平衡论证仍给出 (I) 下 $L\to0$。具体地，守恒差矩阵保证至少一侧 Gram 阵 $\succeq cI$，故 $-\dot L\ge c\|\sum_i w_iX_i\|_F^2$。与固定可分证书内积，得右端至少为常数乘 $D_0^2$。下文只需 $L\to0$。

充分晚时 $0<f\le m$，且 $m-f\le\log\sum_i\omega_i+L$。由 $m\to\infty$ 及 $m_i=O(S)$ 知 $S\to\infty$。系数 $M$ 有界，故也有 $s\to\infty$。令 $x=\log\sqrt S,\ Z=W/\sqrt S,\ \mu_i=m_i(Z),\ \zeta=\sum\pi_i\mu_i,\ \rho_0=\zeta\sum w_i/D_0$。由 $x_s=\zeta>0$，$Z_s=ZJ(M)-\zeta Z$，以及 $\dot W=D_0\nabla_W f$，直接微分得
$$
\theta_x=\rho_0\|Z_x\|_F^2+2(\rho_0-\theta),\qquad
\rho_0\ge\zeta\ge\theta>0 .
$$
所以 $\theta\uparrow\gamma>0$，$\int^\infty\|Z_x\|_F^2 dx<\infty$。由 $\pi_i\le C e^{-(m_i-m)}$，
$$
|\zeta-\theta|\le C/S,\qquad
\operatorname{Var}_\pi(\mu_i)\le C/S^2. \tag{7}
$$

**方向有极限。** 用[零打分弧长引理](zero.md) 的方法，中心值取刚得到的 $\gamma$。令 $b_i=\sqrt{\pi_i}$，四次多项式 $\Psi(Z,b)=\sum_i b_i^2[m_i(Z)-\gamma\|Z\|_F^2/2]$ 沿轨道等于 $\zeta-\gamma$。其 $Z$ 梯度为 $\zeta Z_x+(\zeta-\gamma) Z$，$b$ 梯度为 $(2 b_i(\mu_i-\gamma))_i$。由 (7)，$\|\nabla\Psi\|\le C(\|Z_x\|+|\Psi|+S^{-1})$。在 $\|Z\|_F=\sqrt2,\ \|b\|=1$ 的紧集零水平附近用[多项式 Łojasiewicz 梯度不等式](https://cs.nyu.edu/~exact/pap/mesh/Kurdyka_EffectiveGradientIneq.pdf#page=2)，有限覆盖取 $1/2\le\nu<1$，有 $|\Psi|^\nu\le C\|\nabla\Psi\|$。吸收 $C|\Psi|$ 并用 (7)，得
$$
(\gamma-\theta)^\nu\le C(\|Z_x\|+e^{-x}).
$$
在 $\|Z_x\|\ge e^{-x}$ 上，$\|Z_x\|\le C\theta_x(\gamma-\theta)^{-\nu}$，其余点直接积分 $e^{-x}$。若 $\theta$ 已达到 $\gamma$，则之后 $Z_x=0$。故 $Z$ 弧长有限，收敛到 $Z_\infty$。

**速度趋零。** 还须排除窄尖峰。记 $a_i=\langle Z_s,ZJ(X_i)\rangle$，则 $(m_i)_s=S(a_i+2\zeta\mu_i)$。由 $(\log w_i)_s=-(1-w_i/\omega_i)(m_i)_s$，有
$$
\begin{aligned}
\tfrac12(\|Z_s\|_F^2)_s
&=\langle Z_s,Z_sJ(M)-\zeta Z_s\rangle+\sum_i a_i(\pi_i)_s,\\
\sum_i a_i(\pi_i)_s
&=-S\operatorname{Var}_\pi(a_i)-2S\zeta\operatorname{Cov}_\pi(a_i,\mu_i)+O(Se^{-m})\\
&\le S\zeta^2\operatorname{Var}_\pi(\mu_i)+O(Se^{-m}).
\end{aligned}
$$
首式用 $\langle Z_s,Z\rangle=0$，末式由配方得到。由于 $Z_s$ 有界，(7) 给出 $\|Z_s\|_F^2$ 的导数有统一上界。它又关于 $s$ 可积，因为 $\zeta$ 有界且 $\int\|Z_x\|_F^2 dx<\infty$。若反复超过某个正数，则每次之前有一段统一正长度保持至少其一半，矛盾。因此 $Z_s\to0$。

最后，$UU^\top-VV^\top$ 守恒给出 $Z_{\infty,U}Z_{\infty,U}^\top=Z_{\infty,V}Z_{\infty,V}^\top$，故 $Y=Z_{\infty,U}^\top Z_{\infty,V}$ 的核范数为 1。由 (7) 与 $Z_s\to0$ 知 $Z_\infty(J(M)-\gamma I)\to0$。代入平衡因子的共同左奇异基，即得每个 $M$ 聚点满足 §1 的切向条件。非活跃行已由指数尾部排除，所以 $K$ 非空，$\operatorname{dist}(M,\mathcal K)\to0$。同样 $s^{-1}\log\|W\|_F\to\gamma$，定理 A §3.2 的窗口论证不受权重改变影响。
