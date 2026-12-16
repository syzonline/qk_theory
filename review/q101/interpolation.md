# Q101　带速度误差的连续轨迹

**结论。** 归一化时钟下，若速度误差为 $o(\|W\|_F^{-1})$，且下文的分离和不平衡条件成立，联合流的全局核范数间隔、对偶证书与奇异值增长率、等宽两组的内部选解均保持。特别地，误差比 $\|W\|_F$ 的任意固定负幂都小时适用。这里给出连续插值需要满足的充分条件，离散更新须另证这些条件。

## 1　条件和结论

采用[增长率定理](dual-rate.md)的矩形记号。有限个 $X_i\in\mathbb R^{d_1\times d_2}$，固定 $\omega_i>0$，$W=[U\ V]$，$G=U^\top V$，$J_0=\operatorname{diag}(I_{d_1},-I_{d_2})$，$J(X)$ 为非对角对称提升。写
$$
\begin{gathered}
S=\|W\|_F^2/2,\quad m_i=\langle G,X_i\rangle,\quad m=\min_i m_i,\quad
F=-\log\sum_i\omega_i e^{-m_i},\\
p_i=\omega_i e^{F-m_i},\qquad M=\sum_i p_i X_i,\qquad
\Delta=WJ_0W^\top .
\end{gathered}
$$
设 $W$ 为定义在 $[s_0,\infty)$ 上的 $C^1$ 轨迹，撇号对 $s$ 求导。在充分晚的时刻要求
$$
\begin{aligned}
W'&=WJ(M)+E,\qquad \|E\|_F=o(S^{-1/2}),\\
S&\to\infty,\qquad m\to\infty,\qquad \|\Delta\|_{\rm op}\le C,\\
\lambda_{d_1}(\Delta)&\ge c \quad\text{或}\quad \lambda_{d_2}(-\Delta)\ge c,\qquad c>0 .
\end{aligned}\tag{1}
$$
特征值降序计。两项中固定一侧即可。不要求 $\Delta$ 恒定。如果 $M$ 用[分组 softmax 或成对 logistic](tame.md) §5.1 的真实归一化梯度，另要求 $m-\log S\to\infty$。因其与上式指数平均的差为 $O(e^{-m})$，替换给 $E$ 增加 $O(\sqrt S e^{-m})=o(S^{-1/2})$。例如 $m\ge c_1\sqrt S$ 或 $m\ge c_1\log^2 S$ 都足够。正分差同时保证数据可分。

**定理。** 在 (1) 下，存在 $\gamma>0$、$\|Y\|_*=1$ 和一个 $M$ 聚点 $M_*$，使
$$
\begin{aligned}
&m/S\to\gamma,\qquad G/S\to Y,\qquad
Y/\gamma\in\arg\min_{\langle G,X_i\rangle\ge1}\|G\|_*,\qquad
\liminf\|M\|_{\rm op}=\|M_*\|_{\rm op}=\gamma,\\
&\frac{\log(I+W^\top W)}{2s}\to J(M_*)_+,\qquad
\frac{\mathcal A(G)}{\log m}\to M_*/\gamma .
\end{aligned}\tag{2}
$$
这里 $\mathcal A$ 保持奇异向量，将奇异值替换为反双曲正弦。由此有[增长率定理式 (2)](dual-rate.md)中的全部正指数。若另满足[等宽两组条件](interior.md)式 (1)，则 $Y/\gamma=I+\tau T$ 且 $|\tau|<1$。任何趋于无穷的插值节点序列都继承这些全时间极限。$\liminf$ 关于 $M$ 的等式只对连续时钟作出。

## 2　弧长、方向和对齐

### 2.1　给近似单调性留下严格余量

将 $\omega_i$ 同比放大到 $\min_i\omega_i\ge e$。这只给 $F$ 加上常数，$p_i,M$ 及 (1) 不变。令
$$
x=\log\sqrt S,\quad Z=W/\sqrt S,\quad
\mu_i=m_i(Z),\quad\zeta=\sum_i p_i\mu_i,\quad \theta=F/S .
$$
于是 $\|Z\|_F^2=2$，且有
$$
\frac1S\le\zeta-\theta=\frac1S\sum_i p_i\log(\omega_i/p_i)\le C/S,\qquad
\operatorname{Var}_p(\mu_i)\le C/S^2 . \tag{3}
$$
第二式用 $m_i-F=\log(\omega_i/p_i)$ 和 $p_i\log^2p_i$ 有界。又 $m-F=O(1)$，所以最终 $\theta>0$。记 $e_W=E/\sqrt S=o(S^{-1})$，有
$$
x'=\zeta+\langle Z,e_W\rangle/2\ge S^{-1},\qquad
Z'=ZJ(M)-x'Z+e_W .
$$
第一式的下界用 $\zeta\ge m/S$ 与 $m\to\infty$。故 $x$ 最终为严格递增的时间，$x\to\infty$。

利用 $\nabla_W F=WJ(M)$ 和 $\langle Z,Z_x\rangle=0$ 直接微分，
$$
\begin{aligned}
\theta_x
&=x'\|Z_x\|_F^2+2(\zeta-\theta)-\langle e_W,Z_x\rangle\\
&\ge (x'/2)\|Z_x\|_F^2+\zeta-\theta .
\end{aligned}\tag{4}
$$
这里 $\|e_W\|^2/(2x')=o(1/S)$，可以用 (3) 吸收。$\theta$ 受有限行的算子范数控制，故 $\theta\uparrow\gamma>0$、$\zeta,x'\to\gamma$、$\log\|W\|_F=\gamma s+o(s)$，且 $\int^\infty\|Z_x\|_F^2dx<\infty$。

### 2.2　方向收敛与速度趋零

令
$$
T_0=ZJ(M)-\zeta Z,\qquad Z'=T_0+e_\perp,\qquad
e_\perp=e_W-\langle Z,e_W\rangle Z/2.
$$
按[正权重证明](entropy.md) §5，在 $\|Z\|_F=\sqrt2,\|b\|=1$ 上考察四次多项式
$$
\Psi(Z,b)=\sum_i b_i^2\big(m_i(Z)-\gamma\|Z\|_F^2/2\big).
$$
在 $b_i=\sqrt{p_i}$ 它等于 $\zeta-\gamma$，对 $Z$ 的梯度为 $T_0+(\zeta-\gamma)Z$，对 $b$ 的梯度各项为 $2b_i(\mu_i-\gamma)$。用 (3)，其梯度范数至多为 $C(\|T_0\|_F+|\Psi|+S^{-1})$。在这一紧集的零水平附近使用[多项式 Łojasiewicz 梯度不等式](https://cs.nyu.edu/~exact/pap/mesh/Kurdyka_EffectiveGradientIneq.pdf#page=2)，取有限覆盖及统一指数 $1/2\le\nu<1$。吸收 $C|\Psi|$ 后，由 (3) 和 $T_0=x'Z_x-e_\perp$ 得
$$
(\gamma-\theta)^\nu\le C(\|Z_x\|_F+e^{-x}).
$$
在 $\|Z_x\|_F\ge e^{-x}$ 的部分，由 (4) 有 $\|Z_x\|_F\le C\theta_x(\gamma-\theta)^{-\nu}$，其余直接积分 $e^{-x}$。故 $Z$ 的总弧长有限，特别地有极限。

为得到速度对齐，只微分 $T_0$，避免对误差的导数作假定。记 $a_i=\langle T_0,ZJ(X_i)\rangle$。利用 $Z'=T_0+e_\perp$ 和 $x'-\zeta=o(S^{-1})$，
$$
m_i'=S(a_i+2\zeta\mu_i)+o(1).
$$
因有限行、$Z,T_0,Z'$ 都有界，且 $p_i'=p_i(\sum_j p_jm_j'-m_i')$、$\langle Z,T_0\rangle=0$，
$$
\begin{aligned}
\tfrac12(\|T_0\|_F^2)'
&=\langle T_0,Z'(J(M)-\zeta I)\rangle+\sum_i a_i p_i'\\
&\le C-S\operatorname{Var}_p(a_i)-2S\zeta\operatorname{Cov}_p(a_i,\mu_i)+o(1)\\
&\le C+S\zeta^2\operatorname{Var}_p(\mu_i)+o(1)=O(1).
\end{aligned}
$$
另一方面 $\int^\infty\|T_0\|_F^2ds<\infty$，由 (4)、$x'\to\gamma>0$ 及 $e_\perp=o(e^{-2x})$ 得到。若范数平方反复超过一个正数，则由导数上界，每次之前都有一段统一正长度的时间保持至少其一半，矛盾。所以 $T_0\to0$ 且 $Z'\to0$。

此时 $\Delta/S\to0$ 给出极限因子平衡，故 $G/S\to Y$ 且 $\|Y\|_*=1$。$\zeta\to\gamma$ 及指数权重给出任一 $M$ 聚点均是最小极限分差行的凸组合，与 $Y$ 的内积为 $\gamma$。由 $T_0\to0$ 还得到[全局证明 §1](tame.md)的切空间对齐。

## 3　逐时锥下界

以 $\lambda_{d_1}(\Delta)\ge c$ 为例。取 $B$ 为当前 $\Delta$ 的 $d_1$ 个正特征向量组成的正交列阵，$D=B^\top\Delta B\succeq cI$，$R=W^\top B$。则 $R^\top J_0R=D$，故 $\operatorname{im}R$ 是 $J_0$ 的极大正定子空间。其 $J_0$ 正交补负定，因为这是非退化正交直和，正指数已全部用完。将 $J_0z$ 按此直和投影到 $\operatorname{im}R$，投影为 $R D^{-1}B^\top Wz$。于是
$$
z^\top J_0z\le (B^\top Wz)^\top D^{-1}(B^\top Wz)\le c^{-1}\|Wz\|^2 . \tag{5}
$$
另一侧将 $J_0$ 换成 $-J_0$。这就得到[增长率定理式 (4)](dual-rate.md)，不需要沿插值保持某个固定的正定子空间。

## 4　移动坐标中误差的传递

此处详细核对[增长率定理](dual-rate.md)的证明对 (1) 的适用性。该定理使用主阶结论、锥下界、有界与无界法向估计、以及奇异值分块方程。前两项已分别见 §§2–3。

1. [全局证明 §2–4](tame.md)的选图、切口及下半径选择只用轨迹为 $C^1$，范数发散且方向收敛。约化指数平均下 $W'=\nabla_W F+E$，故[速率引理](upper-rate.md)的 $o(1)$ 假设成立。
2. [有界图证明](flag.md) §§2.2–2.5 只将速度误差记为 $o(1)$。在该文式 (14) 的时刻，$W'-P'\to0$ 保持。§2.6 中以 $WJ(M)$ 代替 $W'$ 另付 $o(1)$，故高阶项除以发散奇异值后仍趋零，该文式 (15) 也只增加 $o(1)$。
3. [球内和球面证明](sphere.md)的半径 $a$ 在所用实际时刻满足 $a=O(\sqrt S)$。真实球面有 $a=\rho=o(\|b\|)$，球内则用该文式 (7) 和 $h=o(\|b\|)$。故 $E=o(1/a)$。式 (8) 中水平速度增加 $O(\|E\|)$，竖直速度增加 $O(\|E\|/a)$，由式 (6) 的度量可比性即得。两者分别被 $a e_0$ 和 $e_0$ 吸收，其中 $e_0=a^{-2}$。式 (26) 在球内延伸只要求速度误差不超过 $1/a$，同样成立。该文 §§3、5–6 其余微分与积分只用这些速度估计及 $C^1$ 性。因此[增长率证明](dual-rate.md)的次指数法向误差、有限列表选择和式 (8) 的图上速率均保留。
4. 唯一还需要显式改动的是[球面证明 §4.2](sphere.md)的 Schur 导数。沿[增长率证明 §3.1](dual-rate.md)所选 $a\eta\to0$ 时刻，记 $\widehat E=A_1^\top E A_2$，$\widehat W=\bigl(\begin{smallmatrix}D_h&Y_0\\ Z_0&T\end{smallmatrix}\bigr)$，$R=D_h^{-1}Y_0$，$Q=T-Z_0R$。精确生成元方程的右端增加 $\widehat E$，故两个导数增加的项分别为
   $$
   \begin{aligned}
   \delta R'&=D_h^{-1}(\widehat E_{hl}-\widehat E_{hh}R)=o(a^{-2}),\\
   \delta Q'&=\widehat E_{ll}-\widehat E_{lh}R-Z_0\delta R'=o(a^{-1}).
   \end{aligned}
   $$
   这里 $\|D_h^{-1}\|=O(1/a)$，$R=o(1)$，$Z_0=O(a)$。若无高阶块则只余第二式的 $\widehat E_{ll}$。高阶元估计中另加的误差至多 $\|E\|/\sigma_i=o(1)$。因 $\eta\ge a^{-2}$，式 (20) 中的 $O(\eta)$ 和 $O(a\eta)$ 足以分别吸收以上两项。因此[增长率证明式 (9)](dual-rate.md)及对正负特征向量的修正成立。

最后，[增长率证明 §4](dual-rate.md)对 $I+W^\top W$ 取对数时只用图上奇异值、法向误差上界和已证的谱结论。把 $W^\top W$ 换为 $2J(G)_+$ 的步骤只要求 $\Delta$ 一致有界。故 (2) 得证。其 $\liminf$ 等式用 $\langle Y,M_\infty\rangle=\gamma$ 给全部聚点下界，再用所选时刻达到下界。

## 5　两组的有限弧长估计

取 $d=2n$、$T=\operatorname{diag}(I_n,-I_n)$ 和[两组内球假设](interior.md)式 (1)，内半径为 $\eta_0$。由静态几何和 (2)，$\gamma=1/d$ 且 $Y/\gamma$ 在最优线段上。为证明不选中端点，要把[定理 F](face.md)的剩余弧长估计改成允许速度误差的形式。

写 $Z=[u\ v]$，用 $Y_c=u^\top v$ 表示当前位置的归一化乘积。取
$$
g=\gamma-\theta>0,\quad K=M/\zeta,\quad
a=\|Z_x\|_F,\qquad a_0=\|T_0\|_F/\zeta=\|ZJ(K)-Z\|_F.
$$
因 $\zeta,x'\to\gamma>0$，$T_0=x' Z_x-e_\perp$，由 (3)–(4) 有
$$
-g_x=\theta_x\ge c_2(a^2+a_0^2+\zeta-\theta) \tag{6}
$$
在整个充分晚的尾段成立。此处用 $\|e_\perp\|^2=o(1/S)$ 被 $\zeta-\theta$ 控制，常数 $c_2>0$ 与选定的起点无关。

固定尾段的一点 $x_0$，记 $g_0=g(x_0)$，取 $\beta=\sqrt{2dg_0}$。先在 $u,v$ 的最小奇异值均至少为 $\beta$ 的区间内估计。令 $Q$ 为 $Y_c$ 的任意正交极因子，$h_0=2(1-\|Y_c\|_*)$，$H_c=(I+\langle T,Y_c\rangle T)/d$。由硬行内球和 $F\le m$，
$$
\|H_c-Y_c\|_F\le\sqrt{\eta_0^{-2}+d}\,g,\qquad
0\le h_0\le 2dg\le\beta^2 .
$$
[定理 F 式 (4)](face.md)为逐点代数恒等式，给出 $a_0^2\ge h_0+\beta^2\|K-Q\|_F^2$。由于 $\|Y_c\|_*\le1$，$dH_c$ 在可行线段上，故 $\langle H_c,M\rangle\ge\gamma$，又 $\langle H_c-Y_c,Q\rangle\le h_0/2$。因此
$$
\begin{aligned}
g&\le \zeta-\theta+\zeta\langle H_c-Y_c,K\rangle\\
 &\le C\theta_x+C g a_0/\beta .
\end{aligned}
$$
在 $a\ge\sqrt g$ 处，由 (6) 得 $a\le C\theta_x/\sqrt g$。其余处将上式乘 $a/g$，用 $aa_0\le C\theta_x$，得 $a\le C\theta_x(1/\sqrt g+1/\beta)$。积分即
$$
\int_{x_0}^{x_1}\|Z_x\|_F\,dx
\le C(\sqrt{g_0}+g_0/\beta)\le C'\sqrt{g_0}. \tag{7}
$$
若起点处两个最小奇异值均大于 $\beta+C'\sqrt{g_0}$，则 (7) 排除首次降到 $\beta$。由归一化极限因子平衡，极限乘积此时满秩，故最优线段上只能取内点。

为找到这样的起点，使用[增长率定理 §5](dual-rate.md)中仅依赖对偶证书、硬行内球和矩阵代数的部分。式 (2) 与迹条件给 $M_*=I/d$，因而 $\mathcal A(G)/\log m\to I$。沿 $M\to I/d$ 的时刻列，硬行条件平均趋于 $I/d$，所以可见残差有界。对照 $\mathcal A(G)$ 与其两组对角均值的反双曲正弦可知，两组均值 $b_1,b_2$ 均趋于正无穷。于是
$$
U^\top U,V^\top V=\operatorname{diag}(b_1I_n,b_2I_n)+O(1),\qquad
S=n(b_1+b_2)+O(1),\quad F=(b_1+b_2)/2+O(1).
$$
故 $g_0=O(S^{-1})$，而两侧最小奇异值至少为 $\sqrt{(\min(b_1,b_2)-O(1))/S}$，可以满足 (7) 后的条件。这就证明内部选解。
