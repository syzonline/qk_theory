# Q101 · L4 的局部几何、命题 C 与有限样本反例

**结论。** 除去对称无迹项的 Frobenius 平方目标，与归一化核范数平方目标在 $cI$ 有相同的值、一阶导数和二阶导数。三阶项可以改变最优解。命题 C 的反向项恰好由这两个目标的**曲率差**作用在总体残差上，再经 Gram 算子与数据曲率共同决定。这个等式可在真实极限方向 $I+b_\infty T$ 证明，无需假设 $b_\infty=0$。有限样本中的误选排序还取决于抽到了哪些约束。本文给出原八位任务中两个最优解都唯一、核范数解零误选而 Frobenius 解有 128 项误选的样本。

结论分层如下。§1–2 是静态定理，§3 在原报告命题 C 的假设下给出动力学推论，§4–5 是确切反例。§4–5 比较凸问题的解，§5.4 又对指定初值证明实际梯度流的选解。原试点的[惩罚对照](proxy.md)、[有限样本方向速率](rates.md)和[总体最优面内的残差定理](face.md)分别给出应用。[训练分差全同的八位构造](flat.md)给出精确相等的正定情形中，哪些对称方向真的会让联合流出错。

## 1. 一个有限半径的等价式

所有矩阵均为实 $d\times d$ 矩阵，用 Frobenius 内积。写

$$
G=cI+S+\Omega=P+\Omega,\quad
c=\operatorname{tr}G/d,\quad S=S^\top,\quad \operatorname{tr}S=0,\quad
\Omega^\top=-\Omega,\quad P=\operatorname{sym}G .
$$

定义 $N(G)=\|G\|_*$ 及三个平方目标

$$
J_N=\frac{N^2}{2d},\qquad
J_F=\frac{\|G\|_F^2}{2},\qquad
J_0=J_F-\frac{\|S\|_F^2}{2}
=\frac{dc^2+\|\Omega\|_F^2}{2}.
$$

$J_0$ 允许非零矩阵取零值。用 $N$ 或 $J_N$ 最小化给出同一解集。

### 1.1 在任意正定对称部分上的双边界

设 $P\succ0$，令 $m=\lambda_{\min}(P)$，$PK+KP=2\Omega$。$K$ 为反对称矩阵。在 $P$ 的特征基下定义

$$
q_P(\Omega)=\tfrac12\langle K,\Omega\rangle
=\sum_{i<j}\frac{2\Omega_{ij}^2}{p_i+p_j},\qquad p_i=\lambda_i(P).
$$

则

$$
\boxed{\ (1-\|K\|_{\rm op}^2)_+ q_P(\Omega)
\le N(P+\Omega)-\operatorname{tr}P \le q_P(\Omega).\ } \tag{1}
$$

特别地，$\|K\|_{\rm op}\le\|\Omega\|_{\rm op}/m$，所以二次式的绝对误差不超过 $\|\Omega\|_F^2\|\Omega\|_{\rm op}^2/(2m^3)$。当 $\Omega=0$、$P\succeq0$ 时，$N(P)=\operatorname{tr}P$ 精确成立，包括奇异边界。

**证明。** 奇异值分解给出 $N(G)=\max_{Q^\top Q=I}\langle Q,G\rangle$。对正交矩阵 $Q$ 记 $D=\operatorname{skew}Q$。目标减去 $\operatorname{tr}P$ 后等于

$$
\langle D,\Omega\rangle-\tfrac12\operatorname{tr}\!\left[P(Q-I)^\top(Q-I)\right].
$$

由于 $\operatorname{sym}Q$ 与 $D$ 交换，括号内的二次矩阵分解为 $D^\top D+(\operatorname{sym}Q-I)^2$。去掉后一项，允许 $D$ 遍历全部反对称矩阵，所得严格凹函数最优点为 $K$，最优值为 $q_P$。若 $\|K\|_{\rm op}\le1$，取 $Q=\sqrt{I+K^2}+K$，其反对称部分为 $K$，且 $Q^\top Q=I$。损失不超过

$$
\tfrac12\operatorname{tr}(P K^4)
\le \|K\|_{\rm op}^2\,\tfrac12\operatorname{tr}(P K^\top K)
=\|K\|_{\rm op}^2 q_P.
$$

这里使用了 $(1-\sqrt{1-x})^2\le x^2$，$0\le x\le1$。其余情形取 $Q=I$。最后由 $K=2\int_0^\infty e^{-tP}\Omega e^{-tP}\,dt$ 得算子范数界。证毕。

### 1.2 在标量矩阵附近的值与梯度

设 $c>0$，$\delta=\|G-cI\|_{\rm op}/c<1$。则

$$
\boxed{\quad
\|\nabla J_N-\nabla J_0\|_F\le \tfrac92\sqrt d\,c\,\delta^2,\qquad
|J_N-J_0|\le\tfrac32 d c^2\delta^3 .
\quad} \tag{2}
$$

**证明。** 记 $E=G-cI$，$G=QH$ 为极分解，$H\succ0$。从奇异值界 $\|H-cI\|_{\rm op}\le c\delta$ 得 $\|Q-I\|_{\rm op}\le2\delta$。由 $Q^\top G$ 对称及 $Q^\top Q=I$，

$$
\operatorname{skew}Q-\Omega/c
=\operatorname{skew}((Q^\top-I)E)/c,\qquad
\operatorname{sym}Q-I=-\tfrac12(Q-I)^\top(Q-I).
$$

两项的算子范数各不超过 $2\delta^2$。又 $c\le N(G)/d\le \|G\|_F/\sqrt d\le c\sqrt{1+\delta^2}$，且 $\nabla J_N=(N/d)Q,\ \nabla J_0=cI+\Omega$，故得梯度界。沿 $cI+tE$ 从 0 到 1 积分，半径变成 $t\delta$，得到值界。

三阶误差的阶数一般无法提高。取 $d=3,\ c=1,\ S=t\,\operatorname{diag}(1,1,-2),\ \Omega=t(E_{12}-E_{21})$，则 $N=2\sqrt{(1+t)^2+t^2}+1-2t$，所以 $J_N-J_0=-t^3+O(t^4)$。换 $t$ 的符号会改变偏差方向。式 (1) 也说明，当 $P$ 与标量矩阵相距较远时，反对称方向的价格依赖具体的 $p_i+p_j$。

### 1.3 Mac 定理 A 的变分证明与极因子二阶项（X106、D202）

对照 `ba755de:review/q101/q101-theory.md` §2。取任意 $Z\succ0$，对 $G=Z^{1/2}(Z^{-1/2}G)$ 用核范数的因子上界，可得
$$
N(G)\le\tfrac12(\operatorname{tr}Z+\operatorname{tr}G^\top Z^{-1}G).
$$
取 $Z=P$ 即得 $N(G)-\operatorname{tr}P\le\operatorname{tr}(\Omega^\top P^{-1}\Omega)/2$。式 (1) 的上界更紧，因为 $2/(p_i+p_j)\le(1/p_i+1/p_j)/2$。下界 $N(G)\ge\operatorname{tr}G$ 由取 $Q=I$ 得到。对奇异值分解逐项取等，所有正奇异值对应的左右向量必须相同，故等号恰好刻画对称半正定锥。

固定 $P\succ0$，令 $Q(t)=\operatorname{polar}(P+t\Omega)$。该函数在零附近解析，且 $Q(-t)=Q(t)^\top$。由 $Q^\top(P+t\Omega)$ 对称和正交条件可得 $Q'(0)=K$，其中 $K$ 如式 (1)。故 $\operatorname{skew}Q(t)=tK+O(t^3)$。由 $\operatorname{sym}Q-I=-(Q-I)^\top(Q-I)/2$ 及偶性，若 $\operatorname{sym}_0 Z=\operatorname{sym} Z-I\operatorname{tr}Z/d$，则
$$
\operatorname{sym}_0 Q(t)=\tfrac{t^2}{2}\operatorname{sym}_0(K^2)+O(t^4).
$$
例如 $d=8,\ P=I,\ \Omega=E_{12}-E_{21}$，极因子对称部分为 $(1+t^2)^{-1/2}I_2\oplus I_6$。对称无迹分量的范数恰为 $\sqrt{3/2}\,[1-(1+t^2)^{-1/2}]$，对一切 $t\ne0$ 严格为正。沿 $H=I_2\oplus(-I_6/3)$ 改变对称部分时，$N(G+sH)$ 在 $s=0$ 的二阶导数为 $2t^2/(1+t^2)^{3/2}>0$。这也直接排除了任意正定对称部分都能保证平坦的说法。

[逐矩阵复核](../checks-indep/q101_cross_local.py)读取 Mac 存至小数点后十位的 $G_N$。[分档结果](../checks-indep/out/q101_cross_local.txt)中 352 份均满足式 (1) 与变分夹逼（浮点容差 $10^{-12}$），最小 $p_{\min}/c$ 为 0.125712，最大 $(N-\operatorname{tr}G)/N$ 为 5.76%，最大 $\|\operatorname{sym}_0 Q\|_F$ 为 0.1481。这些是存档矩阵的数值，不给出精确最优性。§4 和[试点代理对照](proxy.md)分别以解析和数值方式排除不加条件的最优解等价。对称无迹方向确能改变预测的精确条件见 [X231](flat.md)。

## 2. 从目标近似到最优解与预测近似

令 $\mathcal C=\{G:\langle X_i,G\rangle\ge1\}$ 为有限个线性间隔约束。设可行的满秩 $G_*$ 的正交极因子为 $Q$，有对偶表示

$$
Q=\sum_i\lambda_i X_i,\quad
\lambda_i\ge0,\qquad \lambda_i(\langle X_i,G_*\rangle-1)=0.
$$

这已保证 $G_*$ 全局最小化 $N$。定义

$$
\sigma^2=\inf_{\|Z\|_F=1}
\left(\sum_i\lambda_i\langle X_i,Z\rangle^2
+\|\operatorname{skew}(Q^\top Z)\|_F^2\right),\qquad
\rho=\max(2,\max_i\|X_i\|_*).
$$

**判据。** $\sigma>0$ 当且仅当所有 $\lambda_i>0$ 的 $\operatorname{sym}(Q^\top X_i)$ 张成对称矩阵空间。因为第二项为零恰好要求 $Z=QB$，其中 $B=B^\top$。这个秩条件充分保证唯一性。即使秩不够，其他零乘子约束仍可能给出唯一性。

**误差界。** 对任何可行 $H$，

$$
\sigma^2\|H-G_*\|_F^2
\le \rho\|H\|_{\rm op}\,[N(H)-N(G_*)]. \tag{3}
$$

若 $\sigma>0$ 且 $H$ 最小化 $J_0$，只需 $H$ 满足 §1.2 的半径条件，取该处的 $c,\delta$，便有

$$
\boxed{\quad
\|H-G_*\|_F\le \frac{9\rho(1+\delta)}{\sigma^2}\sqrt d\,c\,\delta^2.
\quad} \tag{4}
$$

**证明。** 设 $r_i=\langle X_i,H\rangle-1\ge0$，将最优差分成两项

$$
N(H)-N(G_*)=\sum_i\lambda_i r_i+N(H)-\langle Q,H\rangle .
$$

第一项给出 $\sum_i\lambda_i r_i^2\le\rho\|H\|_{\rm op}\sum_i\lambda_i r_i$。对第二项取极分解 $H=V|H|$，必要时将 $V$ 补成正交阵。则

$$
\|\operatorname{skew}(Q^\top H)\|_F^2
\le\|(V-Q)|H|\|_F^2
\le 2\|H\|_{\rm op}(N(H)-\langle Q,H\rangle).
$$

代入 $\sigma$ 的定义即得 (3)。又 $J_N(H)-J_N(G_*)\ge \tfrac c2[N(H)-N(G_*)]$。由凸性与 $J_0$ 的最优性，同一差值至多为
$\langle\nabla J_N(H)-\nabla J_0(H),H-G_*\rangle$。用 (2)、(3) 和 $\|H\|_{\rm op}\le(1+\delta)c$ 得 (4)。

**单比特分差。** 设 $s\in\{\pm1\}^d$，$M_j(G;s)=s_j(s^\top G)_j/2$。若已知距离上界 $\epsilon$，则每项分差改变至多 $\sqrt d\,\epsilon/2$。分差绝对值超过这个界的项保持符号。要估计相差多少个误选，只需数位于这个带内的测试。若样本的 $\sigma$ 很小，或解离 $cI$ 太远，(4) 可能完全没有分辨力。特别地，总体最优面并不能用上述唯一性条件描述。

## 3. 命题 C 的动力学等式

### 3.1 曲率差为何恰好选出对称项

定义
$$
\mathcal P_G Z=(GG^\top)^{1/2}Z+Z(G^\top G)^{1/2}.
$$
$G$ 满秩时，$\mathcal P_G(\nabla N(G))=2G$，由极分解直接验证。在对称正定的 $B$ 处，记 $P_B Z=BZ+ZB$。对 $G=QH$ 求导，$Q(B)=I$、$D Q_B[Y]$ 反对称，且 $D H_B[Y]$ 对称。于是
$$
\nabla^2 N(B)[Y]=D Q_B[Y]=2P_B^{-1}\operatorname{skew}Y,\qquad
(D\mathcal P)_B[Y](I)=2Y-P_B\nabla^2 N(B)[Y]=2\operatorname{sym}Y .
\tag{5}
$$
若 $\operatorname{tr}B=d$，则
$\nabla^2 J_N(B)[Y]=(\operatorname{tr}Y/d)I+2P_B^{-1}\operatorname{skew}Y$。因此在无迹空间上
$$
\operatorname{sym}Y
=\left[\mathrm{Id}-\tfrac12 P_B\nabla^2J_N(B)\right]Y .
\tag{6}
$$
在 $B=I$，右边为 $(\nabla^2 J_F-\nabla^2 J_N)Y$。对 $B=I+bT$，只要 $Y$ 的反对称分量仅跨组，这个简化仍精确成立，因为所有跨组的 $P_B$ 特征值都是 2。同组反对称分量一般须用 (6)。

式 (5) 给出几何解释。即使有限时刻两因子并不平衡，下面证明实际 Gram 和仍具有相同的一阶修正。

### 3.2 全部可辨识方向的次主阶展开

取 [原报告英文版](../../QK-Reverse-Coupling-EN.pdf) 第 4 页命题 C 的分布和初值邻域。沿用其第 5、7–9、12 页已证结论。这里 $d=8$，$G=U^\top V$，$T=\operatorname{diag}(I_4,-I_4)$，$W=\{I,T\}^{\perp}$，$\Pi_W$ 为正交投影。定义

$$
\alpha=\operatorname{tr}G/d,\quad b=\langle T,G\rangle/(d\alpha),\quad
B_b=I+bT,\quad Y=\Pi_WG,\quad G=\alpha B_b+Y,
$$
$$
Y_*=\Pi_W[\lambda E_{15}+\log(1-\gamma^2) E_{55}],\qquad
\mathcal H=4\,\mathbb E_{\rm hard}[X\otimes X]\big|_W .
$$

期望取每组各翻一位的 4096 个样本的均匀平均。$\mathcal H$ 是数据势函数在残差处的曲率，和两种范数的 Hessian 分开计算。原报告给出 $\mathcal H\succeq3\,\mathrm{Id}_W/16$。

**推论。** 存在 $|b_\infty|<1$，令 $B=I+b_\infty T$。则

$$
b=b_\infty+O(\alpha^{-2}),\qquad
Y=Y_*+\frac{D_1}{\alpha}+O(\alpha^{-2}),\qquad
\boxed{\ D_1=\mathcal H^{-1}P_B^{-1}
       \left[\nabla^2J_F(B)-\nabla^2J_N(B)\right]Y_*.\ } \tag{7}
$$

**证明。** 令 $L=U^\top U$、$K=V^\top V$，$F$ 为损失对 $G$ 的负梯度。原报告式 (8) 将其写成
$F=e^{-\alpha}Z(Y)[M(Y)+O(e^{-\kappa\alpha})]$，其中 $Z=\sum_{\rm hard}p_i e^{-\langle Y,X_i\rangle}$，$M=\sum_{\rm hard}p_i e^{-\langle Y,X_i\rangle}X_i/Z$。特别地 $\operatorname{tr}M=1,\ \langle T,M\rangle=0$。记 $D=Y-Y_*$，$J=\dot G/(\alpha e^{-\alpha}Z)$，下标 $\alpha$ 表示对进度求导。原报告证明，对某个 $\varepsilon>0$，最终 $B_b\succeq\varepsilon I$，且

$$
D=O(\alpha^{-1}),\quad M=I/d-\mathcal H D/4+O(\|D\|_F^2),\quad
L,K=\alpha B_b+O(1),\quad \|U-V\|_F=O(\alpha^{-1/2}).
$$

由 $\dot G=LF+FK$，以及恒等式 $L+K=G+G^\top+(U-V)^\top(U-V)$，得到
$$
J=P_{B_b}M+\frac{2\operatorname{sym}Y}{d\alpha}+O(\alpha^{-2}).
\tag{8}
$$
因此 $\operatorname{tr}J=2+O(\alpha^{-2})$，$\langle T,J\rangle=2b+O(\alpha^{-2})$。利用
$$
G_\alpha=\frac{dJ}{\operatorname{tr}J},\qquad
b_\alpha=\frac{\langle T,J\rangle/\operatorname{tr}J-b}{\alpha}
$$
可得 $b_\alpha=O(\alpha^{-3})$，积分得第一式及 $|b_\infty|\le1-\varepsilon$。现在投影到 $W$，用 $d=8$、$P_{B_b}W\subset W$ 与 $P_{B_b}I\in W^\perp$，
$$
D_\alpha=-P_B\mathcal H D+\frac{\operatorname{sym}Y_*}{\alpha}+O(\alpha^{-2}).
$$
令 $D_1=\mathcal H^{-1}P_B^{-1}\operatorname{sym}Y_*$，减去 $D_1/\alpha$ 后强迫项为 $O(\alpha^{-2})$。算子 $P_B\mathcal H$ 在内积 $\langle Z,\mathcal H Z'\rangle$ 下自伴且正定，最小特征值至少 $2\varepsilon\cdot3/16$。与指数衰减核卷积得余项 $O(\alpha^{-2})$。$Y_*$ 的反对称部分仅跨组，故 (6) 给出 (7)。

**读出。** $E_{15}+E_{51}$ 上 $\mathcal H$ 的特征值是 $5/16$，$P_B$ 的特征值是 2，$\operatorname{sym}Y_*$ 的系数是 $\lambda/2$。所以 $D_{1,15}=D_{1,51}=4\lambda/5$。在 $W$ 的对角部分 $\mathcal H$ 为 $\mathrm{Id}/4$，故
$D_{1,jj}=2(Y_*)_{jj}/B_{jj}$。这也给出原报告未单列的对角次主阶。直接流由原报告第 10 页已知 $Y-Y_*=O(e^{-3\alpha/8})$，其 $1/\alpha$ 系数为零。

### 3.3 不可辨识方向的修正

式 (7) 仍在 $T$ 方向留下大小 $O(1/\alpha)$ 的分数矩阵修正。可以再确定其系数，且无需假设 $\Delta=UU^\top-VV^\top$ 为零。

**推论。** 设 $R=\lim U/\sqrt\alpha=\lim V/\sqrt\alpha$。这个极限存在，$R^\top R=B$。定义

$$
\begin{aligned}
L_0&=P_B^{-1}(B Y_*^\top+Y_* B+R^\top\Delta R),\\
K_0&=P_B^{-1}(B Y_*+Y_*^\top B-R^\top\Delta R),\\
Z_0&=[\Delta R+R(Y_*^\top-L_0)]B^{-1},\qquad M_1=-\mathcal H D_1/4,\\
C_0&=Z_0^\top Z_0/d+L_0M_1+M_1K_0,\qquad
c_T=-\langle T-b_\infty I,C_0\rangle/4 .
\end{aligned}
$$

则
$$
b=b_\infty+\frac{c_T}{\alpha^2}+O(\alpha^{-3}),\qquad
G=\alpha B+Y_*+\frac{D_1+c_T T}{\alpha}+O(\alpha^{-2}). \tag{9}
$$

**证明。** $\dot U=VF^\top$ 给出 $U_\alpha=V/(2\alpha)+O(\alpha^{-3/2})$，这里用了 $\operatorname{tr}J=2+O(\alpha^{-2})$、$M=I/d+O(\alpha^{-1})$ 和 $V=O(\sqrt\alpha)$。故 $(U/\sqrt\alpha)_\alpha=O(\alpha^{-2})$。积分得 $U/\sqrt\alpha=R+O(\alpha^{-1})$，由 $U-V=O(\alpha^{-1/2})$ 对 $V$ 也成立。比较 $G/\alpha$ 的极限即得 $R^\top R=B$。

$\Delta$ 沿流不变。令 $\widetilde L=L-\alpha B_b$ 并展开 $L^2=GG^\top+U^\top\Delta U$，有
$$
P_{B_b}\widetilde L=B_bY^\top+YB_b+U^\top\Delta U/\alpha+
(YY^\top-\widetilde L^2)/\alpha .
$$
由 $\widetilde L=O(1)$ 及 (7)，得到 $\widetilde L=L_0+O(\alpha^{-1})$。同理由 $K^2=G^\top G-V^\top\Delta V$ 得 $\widetilde K=K-\alpha B_b=K_0+O(\alpha^{-1})$。再用
$(U-V)G^\top=\Delta U+U(G^\top-L)$
得 $\sqrt\alpha(U-V)=Z_0+O(\alpha^{-1})$。

在 (8) 的推导中保留下一阶。将 $\widetilde L M+M\widetilde K$ 分为 $(\widetilde L+\widetilde K)/d$ 与含 $M-I/d$ 的项，前一项仍用精确 Gram 和，后一项用 $M-I/d=M_1/\alpha+O(\alpha^{-2})$，得
$$
J=P_{B_b}M+\frac{2\operatorname{sym}Y}{d\alpha}+\frac{C_0}{\alpha^2}
  +O(\alpha^{-3}).
$$
第一项对 $I,T$ 的内积始终为 $2,2b$，第二项均为零。于是
$b_\alpha=\langle T-b_\infty I,C_0\rangle/(2\alpha^3)+O(\alpha^{-4})$。积分即得 (9)。$b_\infty$ 和 $R$ 可依赖整个轨迹，(9) 没有给出从初值直接计算二者的公式。

**数值核对。** 标准正交初值 $[U(0),V(0)]=I_{16}$ 时，$\Delta=\operatorname{diag}(I,-I)$。令 $W_f=[U,V]$，由 $W_f\Delta W_f^\top=\Delta$ 及可逆性得 $W_f^\top\Delta W_f=\Delta$。故 $R^\top\Delta R=0$，$\Delta^2=I$，可将 $Z_0^\top Z_0$ 化为 $B^{-1}+D^\top B D$，这里 $D=(Y_*^\top-L_0)B^{-1}$。在 $\gamma=1/4$ 时，以当前 $b$ 代入系数，$\alpha=40,80,160,320,640$ 的 $\|\alpha(Y-Y_*)-D_1\|_F$ 依次约为 $0.0545,0.0254,0.0123,0.00607,0.00301$。最后一个点预测 $c_T=-8.76\times10^{-5}$，相邻两点的差分 $\alpha^2[b(\alpha/2)-b(\alpha)]/3$ 给 $-9.03\times10^{-5}$。这项数值检查针对标准初值。

### 3.4 两种“看不见”的区别

| 方向 | 归一化核范数平方在 $B$ 的二阶惩罚 | 总体困难样本的残差曲率 |
|---|---:|---:|
| $T$ | 0 | 0 |
| $E_{15}+E_{51}$ | 0 | $5/16$ |
| $E_{15}-E_{51}$ | 1 | $3/16$ |

第二行是命题 C 的关键。残差的对称项不断产生 $1/\alpha$ 的强迫，困难样本又把它拉回，因此反向项随进度衰减。反过来，在 $|\gamma|<1/4$ 内改变 $\gamma$，所有正概率间隔约束都保持不变，$\lambda=2\operatorname{arctanh}\gamma$ 却可变号。任何只读取约束集合的最大间隔定理，都无法独立推出反向系数。有限样本问题中的对称项可能进入主阶，须另看实际活跃约束及最优面。

## 4. 最优解精确等同的两个反例

### 4.1 任意接近单位阵的秩一约束

取三维问题和任意足够小的 $r>0$，约束
$$
G_{11}-rG_{21}\ge1,\qquad G_{22}+rG_{12}\ge1,\qquad G_{33}\ge1 .
$$
同时旋转前两个坐标 $90^\circ$ 在共轭下置换前两个约束，两个目标均不变。对这四个旋转平均，任何最优解都得到一个同样最优的
$\left(\begin{smallmatrix}x&a\\-a&x\end{smallmatrix}\right)\oplus y$。
约束化为 $x+ra\ge1,\ y\ge1$，目标分别为 $2\sqrt{x^2+a^2}+|y|$ 与 $(2x+y)^2/6+a^2$。前者由 Cauchy 不等式、后者由令两约束取等再求导得到唯一的平均解
$$
(x,a,y)_N=\left(\frac1{1+r^2},\frac r{1+r^2},1\right),\qquad
(x,a,y)_0=\left(\frac{3-r^2}{3+2r^2},\frac{3r}{3+2r^2},1\right).
$$
后一解两约束的乘子分别为 $2(2x+y)/3$ 与 $(2x+y)/3$，均为正。这两个平均解都趋于 $I$，但 $r>0$ 时不同。若存在共同最优解，其平均也须共同最优，矛盾。

### 4.2 原八位试点中的样本

每个 $s\in\{\pm1\}^8$ 的合法翻转掩码 $m$ 在两组各至少有一个 1。记
$X(s,m)=s(s\odot m)^\top/2$，约束 $\langle X(s,m),G\rangle\ge1$。只取每组各翻一位的掩码，若 $s_1s_5=+1$ 就删去含位 1 的，若 $s_1s_5=-1$ 就删去含位 5 的。每个查询留下 $k=12$ 个不同掩码。

对其他六个坐标的独立符号翻转、组内置换及两组互换同时将一个特殊位翻号做共轭平均。后一个操作在 $(1,5)$ 上为 $90^\circ$ 旋转，交换两种查询类型。于是平均矩阵在 $(1,5)$ 上为 $\left(\begin{smallmatrix}x&a\\-a&x\end{smallmatrix}\right)$，其余为 $yI_6$。约束化为 $y\ge1,\ x+y+a\ge2$。最小化
$$
N=2\sqrt{x^2+a^2}+6y,\qquad
J_0=(2x+6y)^2/16+a^2
$$
分别给出唯一的平均解
$$
(x,a,y)_N=(1/2,1/2,1),\qquad (x,a,y)_0=(1/5,4/5,1).
$$
直接代入，两约束乘子都为正，等号直线上的最小值唯一。由平均论证，原问题的两组最优解没有交集。两个平均解的对称部分都正定。前者有 256 个平局和 0 个严格误选，后者有 0 个平局和 256 个严格误选。这里报告平均解的测试，未假设全部最优解的测试相同。

## 5. 原八位试点中的唯一解与反向误选排序

**结论。** 对每个 $1\le k\le78$，都有合法样本使得核范数解和 Frobenius 解分别唯一，二者在 2048 项单比特测试上分别有 **0 和 128 个严格误选**，无平局。故不能将 X101 的平均现象强化为逐样本排序。下述事件的概率很小，对一般样本中的平均差异没有方向性推论。

### 5.1 样本构造

先取 $k=1$。令 $u=s_1s_5,\ v=s_1s_6$。每个 $(u,v)$ 下有 64 个查询，按 $h=(r_0,r_1,r_2)\in\{\pm1\}^3$ 从负到正的字典序分成 8 块。每块再遍历 $p,q,t\in\{\pm1\}$，取
$$
s=r_0(1,p,q,t,u,v,pqr_1,qtr_2).
$$
这些向量恰好覆盖全部查询。每一块分配一个掩码，以下用集合表示翻转位，$r$ 表示掩码所属的约束族，$w$ 是构造对偶证书用的权重。训练集本身只需掩码。

- $(u,v)=(+,+)$。依次取 $(l,j,w)=(2,5,2),(3,5,1),(3,6,1),(4,6,2)$。每个三元组分配连续两块，先给 $r=3$ 的 $\{l,j,j+2\}$，再给 $r=7$ 的 $\{1,j\}\cup(\{2,3,4\}\setminus\{l\})$，两块同权 $w$。
- $(u,v)=(-,-)$。前两块分别取 $r=4$ 的 $\{1,7,8\}$ 和 $r=5$ 的 $\{1,2,3,4,5,6\}$，权重均为 1。
- $u\ne v$。令 $j$ 为位 5、6 中与 $s_1$ 同号的一位。首块取 $r=1$ 的 $\{11-j,2,3,4\}$，接着三块分别取 $r=2$ 的 $\{j,l\}$，$l=2,3,4$，第五块取 $r=6$ 的 $\{1,7,8\}$，权重均为 1。
- 若有剩余块，循环复用同一 $(u,v)$ 下的上述掩码，权重置零。

选用八行一块的原因是 $1,p,q,t,pq,qt$ 两两正交。这样就可用每个查询仅一个掩码实现所需平均量。

### 5.2 原始与对偶证书

记 $C(x,a,b,y,w,c,z)$ 为在位 $(1,5,6)$ 取
$\left(\begin{smallmatrix}x&b&b\\a&y&w\\a&w&y\end{smallmatrix}\right)$，在位 $(2,3,4)$ 取 $cI_3$、位 $(7,8)$ 取 $zI_2$ 的分块对角阵。记 $\eta=\sqrt{57}$。设
$$
\begin{aligned}
G_N&=C(6,0,4,13,-5,4,10)/13,\\
G_F&=C(262,-32,196,269,-133,196,266)/397,\\
Q&=C(14,-4,4,\eta+7,7-\eta,2\eta,2\eta)/(2\eta).
\end{aligned}
$$
对所有 256 行，$G_N$ 的间隔恰为 1，$G_F$ 的间隔至少为 1。$Q^\top Q=I$，且
$$
26\eta Q^\top G_N=C(84,24,24,72+18\eta,72-18\eta,8\eta,20\eta)\succ0.
$$
确切地，特殊三维块在位 5、6 的差分方向特征值为 $36\eta$，在剩余二维空间的对角元为 $84,144$，非对角元为 $24\sqrt2$，行列式为正。

令 $V_r$ 是族 $r$ 内 $2X(s,m)$ 以权 $w$ 取的加权平均。注意这里使用的是 $2X$，对应约束右端为 2。以下两个恒等式给出最优性
$$
\begin{aligned}
G_F &= \sum_{r=1}^7 f_r V_r,\qquad
f=(9,393,72,0,32,230,0)/397,\\
Q &= \sum_{r=1}^7 n_r V_r,\qquad
n=(33\eta-165,-7\eta+165,24\eta-68,6\eta-4,-10\eta+102,8\eta+38,-4\eta+46)/(26\eta).
\end{aligned}
$$
$G_F$ 对正乘子行取等，目标严格凸。$n_r$ 全部为正，可用 $7<\eta<8$ 检查。正权行的 $\operatorname{sym}(Q^\top X)$ 张成全部 36 维对称空间，§2 的判据保证 $G_N$ 唯一。

**可复核性。** [脚本](../checks-indep/q101_local.py) 的 reversed_risk 函数使用整系数计算。将 $V_r$ 乘以 48 以消去分母，分别核对常数项和 $\eta$ 的系数。秩的下界利用 $48^2\equiv57\pmod{107}$，把去分母后的矩阵映至 $\mathbb F_{107}$，行消元求得秩 36。某个 36 阶子式的像非零，故原子式非零。整个论证无需依赖浮点凸优化的精度。

**测试。** 将 $2M_j$ 分别放大 13、397 倍。$G_N$ 在位 1 恒为 6，位 5 的值为 $13+4u-5uv$，位 6 的值为 $13+4v-5uv$，均严格为正。$G_F$ 在位 1 取 $262-32(u+v)$，位 5、6 分别取 $269+196u-133uv,\ 269+196v-133uv$。后两项仅在 $(u,v)=(-,-)$ 时同时为负，产生 $64\times2=128$ 个误选。其他位的单比特分差均为正常数。

### 5.3 扩展至每查询多个掩码与概率下界

保留证书使用的正权行，其余掩码可任取，只要两解都满足间隔。按 $(+,+),(+,-),(-,+),(-,-)$ 的顺序，各类查询可用掩码数为 $g=(171,176,176,78)$，每类 64 个查询中要保留某一指定掩码的查询数为 $m=(64,40,40,16)$。这些数可以对 225 个合法掩码直接计数。故每个 $1\le k\le78$ 都有反向排序。若只要求保持 $G_F$ 为唯一最优且有误选，取 $g=(181,184,184,88)$，$m=(32,40,40,8)$ 即可覆盖 $1\le k\le88$。

若各查询独立、各自均匀无放回取 $k$ 个掩码，则上述一组充分条件的概率为
$$
\prod_{j=1}^4
\left[\frac{\binom{g_j-1}{k-1}}{\binom{225}k}\right]^{m_j}
\left[\frac{\binom{g_j}{k}}{\binom{225}k}\right]^{64-m_j}.
$$
这是对应误选事件的严格正下界。以 $k=1$ 为例，反向排序的这一特定事件概率约为 $10^{-403.55}$，适合排除全称命题，不能用来估计典型误选率。

### 5.4 同一零打分出发的实际流也能反转排序

在 §5.1 指定的 $k=1$ 数据上，取 $W_0=[U_0\ V_0]=I_{16}$，故 $G(0)=0$。联合流最终严格答对全部 2048 项，直接流最终严格误选 128 项。该结论对 $\|W_0-I_{16}\|_F\le10^{-9}$ 内每个初值均成立，每次以对应的 $U_0^\top V_0$ 初始化直接流。

**证明。** §5.2 的乘子与极因子给出[低秩下界](gap.md)所需的 $Q,P=Q^\top G_N$，并可取 $p=1/4$。代入该页式 (4) 的正定性检验，秩至多 6 的单位间隔矩阵核范数至少为 $5.023030755771$。由[有限轨迹包围](validation.md)，$q=11$ 时整个初值球的参数误差至多 $0.000112578153$，$S/f\le5.020343684923$。两界严格分离，且该球内 $W_0$ 满列秩，[定理 A](flow.md)推出全局选解。两种静态解均唯一且无平局，故充分晚时的测试符号由 §5.2 确定。

这里使用指定的 256 条比较。§5.3 的增补保留静态证书，通常会改变实际轨迹。对任意这种增补，由满秩唯一最优与[定理 A §4](flow.md)还可得到非空初值开集上的反向排序，开集可依赖训练数据。上面的有限时刻零打分证书只用于这份 $k=1$ 数据。后来得到的[定理 G](tame.md)给出更强推论。对 §5.3 保持两个原解与证书的每份增补，直接流初值任意、联合流初值满足 (I)，都得到相同的晚期反向排序。

在 `review/checks-indep` 运行 `python -IB q101_reverse.py > out/q101_reverse.txt`，见[复核脚本](../checks-indep/q101_reverse.py)与[输出](../checks-indep/out/q101_reverse.txt)。

## 6. 探索记录与复现

| 路径 | 结果 | 决定性检查 |
|---|---|---|
| 直接把 $J_0$ 当作 $J_N$ | 失败 | §1.2 三阶项有两种符号，§4 给出不相交的最优解集 |
| 用极分解放松与可实现的正交矩阵夹逼 | 成功 | §1.1 双边余项、§2 的秩与分差条件 |
| 仅从最大间隔约束推命题 C | 失败 | 同样的正概率支持允许相反的 $\lambda$ |
| 联合 Gram 和与残差 Hessian | 成功 | §3 给出完整的 $1/\alpha$ 修正，允许 $b_\infty\ne0$ 与 $\Delta\ne0$ |
| 寻找逐样本误选排序 | 反例 | §5 的两个解都唯一、无平局，排序与原先的均值观察相反 |

从仓库根目录运行

~~~sh
cd review/checks-indep
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -IB q101_local.py > out/q101_local.txt
OPENBLAS_NUM_THREADS=1 python -IB q101_cross_local.py > out/q101_cross_local.txt
~~~

[已保存的输出](../checks-indep/out/q101_local.txt) 包括整数证书、可用掩码计数、充分事件概率及曲率和动力学数值核对。
