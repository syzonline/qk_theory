# Q101　由打分矩阵的增长率恢复对偶证书

**对偶证书可以从一条完整的打分轨迹读出。** 对每个时刻的打分矩阵保持左右奇异向量，将奇异值替换为其反双曲正弦，再除以最小训练分差的对数。这个矩阵有极限，且极限是核范数间隔问题的一个最优对偶证书。其正奇异值给出打分矩阵各奇异值相对于最小分差的增长幂次。

这是[全局定理](tame.md)的加强结论。原证明不依赖本页。下面沿用其移动坐标，保留所有非零对偶奇异方向，并证明剩余因子在归一化时钟下至多次指数增长。§5 用这个结论给出[两组内点结论](interior.md)的另一条证明。

## 1　定理

设有限个 $X_i\in\mathbb R^{d_1\times d_2}$ 线性可分，即有 $G$ 使所有 $\langle X_i,G\rangle\ge1$。用联合连续梯度流训练 $W=[U\ V]$，其中 $G=U^\top V$，$U,V$ 各有 $d_1,d_2$ 列，初值满足
$$
\Delta=U_0U_0^\top-V_0V_0^\top,\qquad
n_+(\Delta)=d_1\quad\text{或}\quad n_-(\Delta)=d_2 .\tag{I}
$$
采用[全局定理 §5](tame.md)的成对 logistic、分组 softmax 或指数损失，固定正权重，$ds/dt=\sum_i w_i$。例如成对 logistic 取 $w_i=\omega_i/(1+e^{m_i})$，$\omega_i>0$。记
$$
\begin{gathered}
m_i=\langle G,X_i\rangle,\quad m=\min_i m_i,\quad
\gamma=\lim 2m/\|W\|_F^2>0,\quad M=\sum_i w_iX_i/\sum_i w_i,\\
J(C)=\begin{pmatrix}0&C\\C^\top&0\end{pmatrix},\quad
J_0=\operatorname{diag}(I_{d_1},-I_{d_2}),\quad H=J(M),\quad W'=WH .
\end{gathered}
$$
撇号对 $s$ 求导。对称矩阵的正部、对数等均按谱定义。若 $G=P\operatorname{diag}(\sigma_i)Q^\top$ 为薄奇异值分解，写
$$
\mathcal A(G)=P\operatorname{diag}(\operatorname{arsinh}\sigma_i)Q^\top .
$$

**定理。** 存在一列 $s_j\to\infty$ 和一个矩阵 $M_*$，使 $M(s_j)\to M_*$、$\|M_*\|_{\rm op}=\gamma$，并有下列**全时间极限**
$$
\boxed{\quad
\frac{\log(I+W^\top W)}{2s}\longrightarrow J(M_*)_+,\qquad
\frac{\mathcal A(G)}{2s}\longrightarrow M_*,\qquad
\frac{\mathcal A(G)}{\log m}\longrightarrow \frac{M_*}{\gamma} .
\quad} \tag{1}
$$
$M_*/\gamma$ 可写为 $\sum_i c_i X_i$，其中 $c_i\ge0$，$\sum_i c_i=1/\gamma$，在约束 $\|\sum_i c_iX_i\|_{\rm op}\le1$ 下达到最大值。式 (1) 为给定轨迹确定了一个证书，允许最优对偶解不唯一。以此为基础，[完整对偶极限定理](dual-limit.md)进一步证明 $M(s)\to M_*$。

令 $\lambda_i$ 为 $M_*$ 降序奇异值。对 $\lambda_i>0$ 有
$$
\sigma_i(W)=e^{\lambda_i s+o(s)},\qquad
\sigma_i(G)=e^{2\lambda_i s+o(s)}
=m^{\lambda_i/\gamma+o(1)} .\tag{2}
$$
若 $r=\operatorname{rank}M_*$，则 $\log(1+\sigma_{r+1}(W))=o(s)$，$\log(1+\sigma_{r+1}(G))=o(s)$，缺项按零计。每个正 $\lambda$ 对应的 $W$ 右奇异子空间收敛到 $J(M_*)$ 的 $\lambda$ 特征空间。即对 $M_*$ 的这一组左右奇异向量 $p_i,q_i$，极限由 $(p_i,q_i)/\sqrt2$ 张成。重根按整组取投影。这里的正指数容许低于 $\gamma$，不要求该组出现在 $G/m$ 的非零奇异空间里。

### 矩形情形的起点

[方向和对齐证明](entropy.md) §5 对两块不同的列数也成立。确切地，$WJ_0W^\top=\Delta$ 守恒。若正惯性指数为 $d_1$，由 $UU^\top\succeq\Delta$ 得 $U^\top U\succeq cI$，另一侧同理。故负损失导数至少为乘积梯度范数平方的正常数倍。分离、归一化方向和对齐证明只用二次分差及这一估计。极限平衡因子仍有共同的非零左奇异基，因而
$$
\log\|W\|_F=\gamma s+o(s),\qquad
Y=\lim 2G/\|W\|_F^2,\quad \|Y\|_*=1,\qquad
\langle Y,M_\infty\rangle=\gamma
\tag{3}
$$
对每个 $M$ 聚点 $M_\infty$ 成立。后者为达到最小极限分差的训练行的凸组合。

还需[初值锥下界](flag.md)式 (2)。若正惯性指数为 $d_1$，则 $W_0$ 的行空间包含一个 $d_1$ 维 $J_0$ 正定子空间，即映射 $x\mapsto Tx$ 的图，其中 $\|T\|_{\rm op}<1$。其欧氏正交补由 $(-T^\top y,y)$ 组成，故在 $\ker W_0$ 上 $J_0$ 严格负定。由紧性及 $W=W_0\Phi,\ \Phi^\top J_0\Phi=J_0$，
$$
\|Wz\|\ge c\sqrt{z^\top J_0z}\quad (z^\top J_0z>0). \tag{4}
$$
负惯性情形将 $J_0$ 换成 $-J_0$。后面只用其中一侧。移动图、标架和高度估计均在欧氏空间 $\mathbb R^{h(d_1+d_2)}$ 中进行，其中 $h$ 为因子行数。

## 2　移动图的法向误差至多次指数增长

用[选图引理](tame.md) §2 取 $W=P(b)+N(b)u$，$\rho=\|u\|$。基点 $b$ 趋于满维半代数超滤 $\mathfrak q$，$\rho=o(\|b\|)$，故 $\|P(b)\|_F\sim\|W\|_F$。目标是选一张矩阵图 $P_s$ 使
$$
\log(1+\|W-P_s\|_F)=o(s). \tag{5}
$$
当 $\rho$ 有界，直接取 $P_s=P(b)$。当 $\rho$ 无界，沿用[球内和球面估计](sphere.md)的两种情形。下述论证只使用该文 §§2–3、§§5–6 以及 §4 中的分块计算，**不使用**该文式 (1) 的反设。

设该文的半径为 $a$。用 $d_y=a^{-2}\|\nabla_yF\|$，$S_\xi=\sum_\xi |L_j\xi|$ 表示所在高度组的速度量，这里 $F=-\log\sum_i\omega_i e^{-m_i}$，$L_j$ 为该组代表的向量场。对每个固定的有限列表，该文式 (14) 给出
$$
\begin{aligned}
\int_I(d_y+S_\xi+\|y'\|)\,ds &\le C\left(1+\int_I a^{-2}\,ds\right),\\
|(\log\psi)'-L_j\log\psi|&\le C_\psi(d_y+S_\xi+a^{-2})
\end{aligned}\tag{6}
$$
其中 $I$ 是留在同组的区间，$\psi$ 为指定的正半代数函数。只要右侧的附加积分有统一上界，就得到该文式 (21)。积分中的 $L_j\log\psi=D\psi[L_j]/\psi$ 是半代数函数。

**情形 A。** 有半代数半径 $h$ 使 $0<\limsup\rho/h(b)<\infty$。用球内坐标 $q=z,\ P_s=P(z),\ a=h(z)\to\infty$。由该文式 (7)，$z\to\mathfrak q$，$h(z)\sim h(b)$，$\|W-P_s\|_F=O(a)$。分隔高度单向越过，最终只留在一个组。式 (6) 第一式给 $\int^T(d_y+S_\xi)=o(T)$。取 $\psi=a$，则 $(\log a)'-L_j\log a$ 绝对值的平均趋零。$L_j\log a$ 沿 $\mathfrak q$ 有广义极限，由 $a\to\infty$ 和 $a=O(\|W\|_F)$，该极限必为 $[0,\gamma]$ 中的数，也等于 $\lim(\log a)/s$。若严格为正，则 $\int^\infty a^{-2}\,ds<\infty$，由 (6) 得 $y$ 收敛。于是 $u/h(b)$ 收敛到非零向量，与选图引理排除的 (a) 矛盾。故 $\log a=o(s)$，得到 (5)。

**情形 B。** 取 $P_s=P(b)$，在真实球面上 $a=\rho$。用[全局证明](tame.md) §3 的上类 $U$、下类 $L$ 和半径切口 $\mathfrak p$。若某个正有理数 $\delta$ 使
$$
l_0(b)=\|P(b)\|_F^\delta\in L,
$$
则对任意 $l\in L$，可将下半径选择的输入改为 $\max(l,l_0)\in L$。由[球面估计](sphere.md) §§5–6，取 $h\in L$ 大于此输入。只在 $\rho\ge h(b)$ 的区间上用 (6)，其附加积分在全部这些区间合起来也至多为
$$
\int_{s_0}^\infty\|P(b(s))\|_F^{-2\delta}\,ds<\infty .
$$
因而此时已具备式 (21) 所需的界。该文 §6.1 的有限条件中只需保留 (6) 的邻域、符号及球内延伸条件，无须对速度另设下界。§6.2–6.3 给出 $\rho>l$ 最终成立，对每个正常数倍的 $l$ 也成立。由 $l$ 任意，$(b,\rho)\to\mathfrak p$ 且最终 $\rho\ge l_0$。再用单向越界和 (6) 得 $u/\rho$ 收敛，与选图引理排除的 (b) 矛盾。因此每个这样的 $l_0$ 都在 $U$，即 $\rho=o(\|P(b)\|_F^\delta)$ 对每个正有理数 $\delta$ 成立。由 (3) 得 (5)。

## 3　找出全部正指数

固定 $P_s$ 的半代数奇异值分解，奇异值降序记为 $\sigma_i$，两侧补成正交基。所有基向量都有全时间极限，因为它们只依赖趋于 $\mathfrak q$ 的基点 $b$ 或 $z$。右基向量记为 $r_i$，极限记为 $r_i^*$。

**有界法向情形。** [有界图命题 2](flag.md) §2.6 已证明对所有发散的 $\sigma_i$ 有 $\log\sigma_i/s\to\ell_i\in[0,\gamma]$。具体地，该文中 $(\log\sigma_i)'$ 与趋于 $\ell_i$ 的基点函数之差的绝对值平均趋零。其余 $\sigma_i$ 有界。该文式 (14)–(15) 及其后正负成对的论证给出一列时刻 $M\to M_*$，满足
$$
J(M_*)_+=\sum_{i\ {\rm 高阶}}\ell_i r_i^*(r_i^*)^\top .\tag{7}
$$
此处高阶指发散的 $\sigma_i$。以下证明无界法向情形下的同一结论。

**高阶的定义。** 情形 A 沿 $\mathfrak q$ 取 $\sigma_i/a\to\infty$ 的项。情形 B 沿 $\mathfrak p$ 用 $\sigma_i/r\to\infty$，即正芽 $\sigma_i\in U$。后者在实际整条尾段上满足 $\rho=o(\sigma_i)$ 且 $\sigma_i\to\infty$，因为基点函数有广义极限而 $\rho$ 无界。其余项都是低阶。情形 A 低阶项为 $O(a)$。情形 B 的非零低阶项在 $L$ 中，故对任意正有理数 $\delta$ 有 $\sigma_i=o(\|P(b)\|_F^\delta)$，用到 §2 已证的 $\|P(b)\|_F^\delta\in U$。因此**所有低阶项**都满足 $\log(1+\sigma_i)=o(s)$。补足的基向量按零奇异值处理。

### 3.1　存在真实时刻使 $a\eta\to0$

沿用[球面估计](sphere.md) §§3–4，在每个组内记
$$
\eta=d_y+S_\xi+a^{-2}.
$$
列表包含该文式 (13)、(16)、(18) 所用的有限个有界函数，包括奇异标架及控制 Schur 补导数的函数。下文还使用式 (6) 中有限个 $\psi$，取全部高阶 $\sigma_i$，情形 A 补入 $a$，情形 B 补入 $r,\chi_1,\ldots,\chi_k$。以下选择只需有限张固定列表。

情形 A 最终的组固定。若 $a\eta\ge c>0$ 在尾段成立，则 $d_y+S_\xi\ge c/(2a)$。在 (6) 中用 $a^{-2}\le 2(d_y+S_\xi)/(ca)$，充分晚时把右端积分吸收至左端，可知 $y$ 收敛，仍与选图引理矛盾。因此存在 $s_j\to\infty$ 使 $a\eta\to0$。

情形 B 须先处理分隔高度的选择。按该文 §§5.3、6.1 把**全部** $\beta\in\prod_i(\mathcal B_i\cup\{1/2\})$ 和每种选择的全部最终组列出，无分隔处时只取一个空元组。分别固定上述列表，允许在不同组中使用不同的代表场 $L_j$。有限个估计邻域取交。以下所说的邻域是属于 $\mathfrak p$ 的半代数集。

必有一个固定元组和其中一组，使对任意邻域、任意晚的起点和任意 $c>0$，都能在此后找到一个实际球面时刻落入该邻域、该组，且 $a\eta<c$。否则对每一对元组和组各有一个邻域、起点和正下界。取有限交、最大起点和最小下界，就在一个固定邻域内对所有充分晚的实际球面时刻同时得到 $a\eta\ge c$。若恰在分隔高度上，可把它计入相邻两组的闭区间。缩小邻域使 $a$ 足够大，再按情形 A 吸收 (6) 的附加积分。这样对每个元组、每个组都有该文式 (21)。把这个固定邻域加入该文 §6.1 下半径选择的有限条件，§§5–6 随即推出选图引理排除的 (b)。这里加入的是**基点和半径的邻域**，无须真实的 $\eta$ 或损失为半代数函数。

现在对所选元组和组，取起点至少为 $j$，要求 $a>j$、$\min_{i\ {\rm 高阶}}\sigma_i/a>j$ 及 $a\eta<1/j$。高阶项为空时略去中间条件。前两项和全部固定估计邻域可作有限交。因此有实际时刻 $s_j$ 满足这些要求。可递增地选取，并取子列使 $M(s_j)\to M_*$。此构造只逼近所列出的有限多个量，未假定有一个可数序列能逼近超滤中的每个集合。

### 3.2　高阶奇异值的全时间增长率

在两种情形下，沿上述时刻有 $(\log a)'\to0$，由[球面估计](sphere.md)式 (16) 即得。对每个高阶项，还有
$$
\lim_{s\to\infty}\frac{\log\sigma_i(s)}s
=\lim_{j\to\infty}(\log\sigma_i)'(s_j)
=\ell_i\in[0,\gamma]. \tag{8}
$$
情形 A 对 $\psi=\sigma_i$ 使用 §2 中对 $a$ 的平均导数论证，得到 $L_j\log\sigma_i$ 的极限，式 (6) 给出所选时刻的相同极限。这里 $L_j$ 指固定组的代表场。情形 B 在这些时刻，$N^\top\nabla F$ 的切向分量范数为 $a d_y$，径向分量为 $a'+o(1)$，故范数为 $o(a)$。由[速率引理式 (2)](upper-rate.md)，基点函数 $\sigma_i(b)$ 的全时间对数增长率和所选时刻的瞬时对数导数有同一极限。两种情形都由 $\sigma_i\to\infty$、$\sigma_i\le\|P_s\|_F$ 和 (3)、(5) 得到区间限制。

### 3.3　低阶子空间不能含有正特征向量

记当前左右标架为 $A_1,A_2$，高阶在前。设
$$
\widehat W=A_1^\top W A_2=\begin{pmatrix}D_h&Y_0\\ Z_0&T\end{pmatrix},\quad
\widehat H=A_2^\top H A_2=
\begin{pmatrix}H_{hh}&H_{hl}\\H_{lh}&H_{ll}\end{pmatrix},\quad
R=D_h^{-1}Y_0,\quad E=T-Z_0R .
$$
以下极限沿 $s_j$ 取。若无高阶则取 $E=T$。由[球面估计 §4.2](sphere.md)中式 (19) 前逐项微分及式 (20)，结合 (8)，得
$$
\begin{aligned}
H_{hh}&\longrightarrow\operatorname{diag}(\ell_i),\qquad H_{hl}\longrightarrow0,\\
R&=o(1),\qquad E\big(H_{ll}-H_{lh}R-\alpha I\big)=O(a\eta)=o(1),
\qquad \alpha=(\log a)'\to0 .
\end{aligned}\tag{9}
$$
具体地，高阶元误差为 $O(\eta+(a/\sigma_i)(1+|\alpha|))$，按较大的 $\sigma_i$ 计算。$H_{hl}$ 的结论用该文式 (20) 第一行和 $R=o(1)$。两条 Schur 导数恒等式仅用 $W'=WH$ 及标架速度，均与谱间隙无关。

设 $H_{ll}$ 的极限有非零特征值 $\lambda$ 和单位特征向量 $v$。因 $E$ 可无界，不能直接在 (9) 的括号内换成极限。改取当前向量
$$
w_j=\lambda^{-1}\big(H_{ll}-H_{lh}R-\alpha I\big)v,\qquad
z_j=A_2\binom{-Rw_j}{w_j}.
$$
于是 $w_j\to v$，$z_j\to z_*=A_2^*(0,v)^\top$，且 $\|Wz_j\|=\|Ew_j\|\to0$。若 $\lambda>0$，则 $z_*$ 是 $J(M_*)$ 的正特征向量。因 $J_0 J(M_*)=-J(M_*)J_0$，$J_0z_*$ 对应 $-\lambda$，而高阶块的极限半正定，故 $J_0z_*$ 也在极限低阶子空间。对它同样构造一列向量。两列之和与差的一半分别趋于仅有第一块和仅有第二块的非零向量，因非零特征值的两块范数相等。$W$ 将两列组合都映到趋零的向量，与 (4) 矛盾。

故低阶块极限半负定，证明 (7)。由谱对称性和 $\ell_i\le\gamma$ 得 $\|M_*\|_{\rm op}\le\gamma$。由 (3) 及核范数对偶知必取等。把给出 $M_*$ 的概率权重除以 $\gamma$ 得到对偶可行权重，总和为 $1/\gamma$，与单位间隔可行解 $Y/\gamma$ 的核范数相等。

## 4　从移动图回到因子与打分矩阵

**因子。** 对 $P_s$ 直接按右奇异基展开，由各高阶项的全时间对数增长率、低阶项的上界、基向量收敛和 (7)，
$$
\frac{\log(I+P_s^\top P_s)}{2s}\longrightarrow J(M_*)_+ .
$$
令 $C_s=2(1+\|W-P_s\|_{\rm op}^2)$。对任意向量用三角不等式再平方，得
$$
I+W^\top W\preceq C_s(I+P_s^\top P_s),\qquad
I+P_s^\top P_s\preceq C_s(I+W^\top W).
$$
对数保持正定序，因为 $\log B=\int_0^\infty((1+t)^{-1}I-(B+tI)^{-1})\,dt$，而求逆反转正定序。故两对数的算子范数差至多 $\log C_s=o(s)$，仅在提取标量 $C_s$ 时用了交换性。由此得 (1) 第一式。

**打分矩阵。** 写 $L=U^\top U,\ K=V^\top V$，$\beta=\|\Delta\|_{\rm op}$。由
$$
-\beta L\preceq L^2-GG^\top\preceq\beta L
$$
分别配方，得 $GG^\top\preceq(L+\beta I/2)^2$ 和 $(L-\beta I/2)^2\preceq GG^\top+\beta^2 I/4$。利用平方根的算子单调性，可得
$$
\sqrt{GG^\top}-\beta I/2\preceq L\preceq \sqrt{GG^\top}+\beta I.
$$
上界中先用 $L-\beta I/2\preceq|L-\beta I/2|$，再在 $GG^\top$ 的特征基内用标量不等式。对 $K$ 同理。于是
$$
W^\top W=
\begin{pmatrix}\sqrt{GG^\top}&G\\G^\top&\sqrt{G^\top G}\end{pmatrix}
+O(1)=2J(G)_++O(1). \tag{10}
$$
因此 $\log(I+W^\top W)$ 与 $\log(I+2J(G)_+)$ 之差为 $O(1)$。这里也可直接用上文的正定序夹逼，因两输入至少为 $I$ 且只差有界量，夹逼常数有界。

将 $\log(I+2J(G)_+)$ 减去它的 $J_0$ 共轭，所得为 $J(G)$ 的谱函数，对应标量函数 $\operatorname{sgn}(x)\log(1+2|x|)$。它和 $\operatorname{arsinh} x$ 相差至多 $\log 2$，而 $\operatorname{arsinh}(J(G))=J(\mathcal A(G))$。对 (1) 第一式的极限作相同的相减，得 $J(M_*)_+-J_0J(M_*)_+J_0=J(M_*)$。因此 $\mathcal A(G)/(2s)\to M_*$。再用 (3) 得 $\log m=2\gamma s+o(s)$，证明 (1)。

**正指数与子空间。** 对 (1) 第一式取有序特征值，对第二式取有序奇异值，即得 (2) 及其余项的上界。每个不同的正特征值均与其他极限特征值相隔正距离。对应有序正交特征基的任意收敛子列，在极限时都张成相同的特征空间，故整组正交投影收敛。

**有效维度。** 若只在[可见列空间](tame.md) §5.3 上满足 (I)，结论仍成立。将约化因子补零并正交嵌回原空间，与真实 $W$ 仅相差两侧不动的列。因子部分的对数夹逼给出同一嵌入极限。式 (10) 只用原始守恒量有界，故也能直接回到原打分矩阵。这一步无需把约化后的打分误差当作有界量。

## 5　应用于等宽两组

取[内部选解定理](interior.md)式 (1) 的条件和 $d=2n$。由该文 §2 的静态几何，$\gamma=1/d$ 且最优集是 $I+\tau T,\ |\tau|\le1$。由 $\operatorname{tr}M_*\ge1$ 和 $\|M_*\|_{\rm op}=\gamma$ 得 $M_*=\gamma I$。故
$$
\frac{\mathcal A(G)}{\log m}\longrightarrow I,\qquad
\sigma_{\min}(G)=m^{1+o(1)},\qquad
M(s_j)\longrightarrow I/d . \tag{11}
$$
仅有第二式还允许一组比另一组少一个对数因子。为排除端点，还要用第三式和硬行内球。

令 $D=aP_A+bP_B$，$a,b$ 为两组对角均值，$Y_0=G-D\in\mathcal W$。沿 (11) 的时刻列，迹大于 1 的行在 $M$ 中总权重趋零，因为每一行的迹至少为 1。将真实权重替换为归一化的 $\omega_i e^{-m_i}$ 只产生 $o(1)$ 误差。条件在迹等于 1 的硬行上，它们正比于 $\omega_i e^{-\langle X_i,Y_0\rangle}$，因为全部硬行有共同分差项 $(a+b)/2$。由 (11) 得
$$
\nabla_{\mathcal W}\phi(Y_0)\to0,\qquad
\phi(Y)=\log\sum_{\operatorname{tr}X_i=1}\omega_i e^{-\langle X_i,Y\rangle}.
$$
硬行内球给 $\phi(Y)\ge\eta_0\|Y\|_F-C$，其中 $\eta_0>0$。而凸性给 $\phi(Y_0)-\phi(0)\le\langle\nabla\phi(Y_0),Y_0\rangle$，故 $Y_0$ 在该列上有界。

实标量函数 $\operatorname{arsinh}$ 是 1-Lipschitz。对两个对称矩阵分别取特征基，变基矩阵元素的平方为权重，逐元比较特征值差的平方，即得相同的 Frobenius 距离界。应用于 $J(G),J(D)$ 可知
$$
\|\mathcal A(G)-\mathcal A(D)\|_F\le\|Y_0\|_F=O(1).
$$
所以 $\operatorname{arsinh}(a)/\log m,\operatorname{arsinh}(b)/\log m$ 均趋于 1。特别地，两组均值沿该列都趋于正无穷，**无需任一组有额外的容易行**。

最后由 (10) 及同样的 Frobenius 距离界用于谱绝对值，得 $U^\top U,V^\top V=D+O(1)$。记 $S_W=\|W\|_F^2/2$，则 $S_W=n(a+b)+O(1)$，$m=(a+b)/2+O(1)$。按[损失归一化](tame.md) §5.1 取平滑间隔 $f<m$ 且 $m-f=O(1)$。在[定理 F 式 (2)](face.md)取 $g_0=1/d-f/S_W=O(S_W^{-1})$，$\beta_0=\sqrt{2dg_0}$。其第二个不等式右侧为 $O(S_W^{-1/2})$，左侧至少为 $\sqrt{(\min(a,b)-O(1))/S_W}$。故该列上某个晚时刻满足内部判据，得到 $|\tau|<1$。

## 6　正指数方向上的平均梯度

令 $P_*,Q_*$ 分别为 $M_*$ 的列空间和行空间的正交投影。沿整个归一化时钟有
$$
\lim_{T\to\infty}\frac1T\int_{s_0}^T
\big(\|P_*(M-M_*)\|_F+\|(M-M_*)Q_*\|_F\big)\,ds=0 . \tag{12}
$$
特别地，若 $\operatorname{rank}M_*=\min(d_1,d_2)$，则 $\|M-M_*\|_F$ 的平均也趋零。这比只知道平均矩阵收敛更强，容许瞬时偏离。一般秩下，两侧同时落在正交补中的部分由[完整对偶极限定理](dual-limit.md)另行控制。

**证明。** 下文说某量平均趋零，均指其范数对 $s$ 的平均趋零。有界法向由[有界图命题 2 式 (4a)](flag.md)已知。无界情形，对 §3 中每个 $\ell_i>0$ 的图上奇异值，需要三个平均趋零的量
$$
(\log\sigma_i)'-\ell_i,\qquad
\|A_1'\|+\|A_2'\|,\qquad
\frac{\|W'-P_s'\|_F}{\sigma_i} . \tag{13}
$$
其中 $A_1,A_2$ 是 $P_s$ 的左右标架。

情形 A 仍用 $P_s=P(z)$。由 (6) 及 §3.2 得第一项。由[球面估计式 (16)](sphere.md)，标架导数之和为 $O(\eta)$，且 $W=P_s+aD$ 给出
$$
\|W'-P_s'\|_F\le C a^2\eta .
$$
式 (6) 给 $\eta$ 的平均趋零，§2 给 $\log a=o(s)$，所以 $a^2/\sigma_i\to0$。这一步全在球内坐标中进行。

情形 B 用原来的 $P_s=P(b)$。在 §3.2 的时刻列上有 $d_u=\|N^\top\nabla F\|\le 2(1+\rho)$。令 $u_0(b)$ 为[速率引理](upper-rate.md) §2 的惩罚最大点，
$$
\mathscr R=(1+\rho^2+\|u_0(b)\|^2)^{1/2},\qquad D_u=d_u/\mathscr R .
$$
该引理式 (3) 给出在此时刻列上 $\|u_0(b)\|\le C(1+\rho)$。对正基点函数 $1+\|u_0(b)\|$ 用该引理式 (2)，知其对数除以 $s$ 有全时间极限。由 §2 的次指数界和刚才的子列，该极限只能为零。故 $\log\mathscr R=o(s)$。由该引理式 (7) 和 §5，有
$$
\int_{s_0}^T D_u\,ds=O(T),\qquad
\|W'-P_s'\|_F\le C\mathscr R(1+D_u) .
$$
后一式由 $W-P_s=Nu$ 微分，用该文 $V=O(1+D_u)$ 控制 $N'$ 和 $u'$。因 $\mathscr R/\sigma_i\to0$，(13) 第三项平均趋零。

该引理 §5 还证明，对每个正半代数基点函数 $\psi$，$(\log\psi)'$ 与其全时间对数增长率之差的绝对值平均趋零。这给出 (13) 第一项。对有界标架的每个分量，若最终恒零则导数为零，否则取其绝对值作为 $\psi$。若分量极限非零，其对数增长率为零，若极限为零，则对数导数绝对值的平均有界，乘回该分量后平均趋零。故第二项也成立。

最后取正指数 $i$ 和任意 $\sigma_j\le\sigma_i$ 的右基向量，记左基向量为 $l_i$。由 $W'=WH$，
$$
r_i^\top H r_j
=\frac{l_i^\top P_s' r_j}{\sigma_i}
+O\!\left(\frac{\|W'-P_s'\|_F+\|W-P_s\|_F}{\sigma_i}\right)
=\mathbf1_{i=j}(\log\sigma_i)'+\varepsilon_{ij},
$$
其中 $\varepsilon_{ij}$ 平均趋零。末式对 $l_i^\top P_s r_j=\sigma_i\mathbf1_{i=j}$ 微分，标架导数前因子至多为 1，用到 (5) 和 (13)。若 $\sigma_j>\sigma_i$，按降序 $j$ 也具有正指数，用对称性即可。因基向量收敛且 $H$ 有界，得 $(H-J(M_*))r_i^*$ 平均趋零。由反交换关系，作用在 $J_0r_i^*$ 上的差同样平均趋零。按 (7)，这些正负特征空间的直和恰为 $\operatorname{im} P_*\oplus\operatorname{im} Q_*$。这就证明了 (12)。
