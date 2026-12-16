# Q101　余秩二时再消去一层因子

**结论。** [定理 B](residual.md) 的次级方向可能完全落在已占用的隐藏空间内。如果所有这样的正增长候选都增长得足够慢，且它们所在子空间的线性作用不依赖候选乘子，就能同时消去这一层。剩余因子必须继续增长，并占用至少一个新奇异方向。余秩二时，[定理 B §7](residual.md) 的增长率矛盾由此恢复。§4 给出一组四维秩一测量，展示这一判据增加的覆盖范围。

## 1　静态假设

沿用[定理 A 条件 (I)](flow.md) 和[定理 B](residual.md) 的全部记号。考虑一个归一化乘积极限候选 $Y$，余秩 $c=d-r=2$。令
$$
\begin{aligned}
\mathcal D&=\{x:x\perp Z,\quad xZ^\top=Zx^\top,\quad
xJ_0Z^\top+ZJ_0x^\top=0\},\\
\mathcal E&=\{x\in\mathcal D:\langle x,V_i\rangle=0\ (i\in I_*)\},\\
B_q x&=\Pi_{\mathcal E}(xJ_q)\qquad(x\in\mathcal E,\ q\in K).
\end{aligned}
$$
$\Pi$ 表示正交投影，$B_q$ 是 $\mathcal E$ 上的自伴算子。这里 $\mathcal E$ 表示子空间，下文直接写出指数小误差。称满足[定理 B 式 (1)](residual.md)、$0<\mu\le\gamma$ 且 $Lx=0$ 的三元组 $(x,p,\mu)$ 为**已占用空间中的候选**。

**判据。** 满足以下假设时，若 $Y$ 确为该流的极限，则 $Y/\gamma$ 全局最小化核范数。

1. $K$ 中有一个对每个活跃行都赋严格正权的概率向量。等价地，$\gamma PQ^\top$ 在活跃行切空间投影的凸包相对内部。允许投影缺秩。
2. 对所有已占用空间中的候选，$\mu<\gamma/3$。
3. 存在子空间 $\mathcal E_0\subseteq\mathcal E\cap\{x:Lx=0\}$，包含所有上述候选的 $x$。每个 $B_q$ 都保持 $\mathcal E_0$，其在该空间上的限制是同一个算子 $B_0$。

可直接尝试取 $\mathcal E_0=\mathcal E\cap\{x:Lx=0\}$。若限制不随 $q$ 变化，且其最大特征值小于 $\gamma/3$，第二、三条同时成立。$\gamma/3$ 来自下文的三次误差 $b^3/a$，没有证明它是必要分界。

**投影与完整驻点。** 第一条中，$V_q=0$ 等价于 $\Pi_{\mathcal T_Y}X_q=\gamma PQ^\top$，用有限凸包的严格正表示即得相对内部表述。于是 $\operatorname{cone}\{V_i\}=\operatorname{span}\{V_i\}$，且定理 B 中 $\ell_i(x)\ge0$ 迫使每项取等。每个 $V_i$ 属于 $\mathcal D$，因为活跃性给出 $\langle Z,V_i\rangle=0$，$J_i$ 对称，$J_iJ_0$ 反对称且 $ZJ_0Z^\top=0$。又 $J_qZ^\top=\gamma Z^\top$，故右乘 $J_q$ 保持 $\mathcal D$。具体地，$xJ_qZ^\top=\gamma xZ^\top,\ xJ_qJ_0Z^\top=-\gamma xJ_0Z^\top$。所以对任意 $x\in\mathcal E$，定理 B 式 (1) 中的锥约束等价于
$$
B_qx=\mu x . \tag{1}
$$
这是因为 $\mathcal D\ominus\mathcal E=\operatorname{span}\{V_i\}$。特别地，$\mathcal E_1=\mathcal E\ominus\mathcal E_0$ 由每个 $B_q$ 保持，$\mathcal E_1$ 上的特征方程就是 (1)，无须再补一个沿 $\mathcal E_0$ 的乘子。

## 2　消去增长较慢的已占用方向

反设该极限非全局。由[定理 B §5–7](residual.md)，$a=e^{\gamma s+o(s)}$，$b=e^{\mu s+o(s)}$，$\int^\infty v^2\,ds<\infty$。这里的 $\mu$ 就是 $b'/b$ 的极限。对这个固定的 $\mu$，必须存在 $Lx=0$ 的候选。否则该文 §6 的全部时间窗极限都有 $\operatorname{rank}(Lx)=1$，直接应用 §7 即产生矛盾。由第二条假设可取 $\tau>0$ 使
$$
b^3/a\le e^{-\tau s},\qquad \omega(s)=e^{-\tau s}(1+v(s)).
$$
于是 $\omega\in L^1\cap L^2$，且 $\int_s^\infty\omega=O(e^{-\tau s})$。记 $p(s)$ 为该文 §3 的活跃 Gibbs 权重，$q(s)$ 为其到 $K$ 的最近点。分解
$$
z_0=\Pi_{\mathcal E_0}H,\quad Y_1=\Pi_{\mathcal E_1}H,\quad H=z_0+Y_1+H_\perp .
$$
由第一条假设与该文 §4，每个 $\ell_i(H)=O(b^2/a)$。$H\perp Z$ 和 $HZ^\top$ 对称精确成立。对有界的 $\widetilde WJ_0\widetilde W^\top$ 展开一次得到 $HJ_0Z^\top+ZJ_0H^\top=O(b^2/a)$。这些都是固定线性方程，故 $\|H_\perp\|=O(b^2/a)$。由该文式 (8)–(10)，
$$
\|p-q\|\le C(b/a)(1+v),\qquad
\|\Omega\widetilde W\|\le C\omega/b .
$$
把该文式 (6) 投到 $\mathcal E$ 后，$aV_p$ 消失。因 $b\|p-q\|+\|H_\perp\|=O(\omega/b)$，得到
$$
\begin{aligned}
\Pi_{\mathcal E}D_H&=B_0z_0+B_qY_1+O(\omega/b),\\
z_0'&=B_0z_0+O(\omega/b),\qquad
Y_1'=B_qY_1+O(\omega/b).
\end{aligned} \tag{2}
$$

令 $\Phi=\Psi-\tfrac12\langle z_0,B_0z_0\rangle$，$E(p)=-\sum_i p_i\log p_i$。有
$$
\begin{aligned}
\Phi'&\ge\|B_qY_1\|^2-C\omega,\\
\Phi&\le\min_{\pi\in K} f_\pi(Y_1)+C e^{-\tau s},\\
\Phi&= f_q(Y_1)-E(p)+O(\omega).
\end{aligned} \tag{3}
$$
第一行用 $\Psi'=\|D_H\|^2+(a'/a)b^2\delta+O(e^{-\eta a^2})$、$\delta\ge-C\|V_p\|$ 和 (2)。下界中可丢掉误差的平方，交叉项为 $O(b\cdot\omega/b)$，投影后得到的 $\|B_0z_0\|^2$ 与被减二次项的导数抵消。第二行用 Gibbs 变分界 $\Psi\le f_\pi(H)$，因为 $\ell_\pi=0$。将 $H$ 换成 $z_0+Y_1$ 只损失 $O(b^3/a)$，两个分量在 $B_\pi$ 下正交。第三行用 $\Psi=b^2\delta+f_p(H)-E(p)$ 与[定理 B §4](residual.md) 的 $|\delta|\le C(b/a)(1+v)$，这里 $b^2\ge s$ 最终成立。

**未占用方向仍有梯度下界。** 设 $P_N=\operatorname{diag}(I-PP^\top,I-QQ^\top)$。子空间 $\mathcal H=\{x:x=LxP_N\}$ 包含于 $\mathcal E_1$，因为它与 $Z,V_i,\mathcal E_0$ 正交并满足两项矩阵约束。由 $J_qP_N=P_NJ_q$，
$$
\Pi_{\mathcal H} B_qY_1=L\widetilde W P_NJ_q .
$$
假定条件 (I) 给出 $\widetilde U^\top\widetilde U\succeq c_0 I$，另一侧同理。由 $LHZ^\top=0$ 和 $LHJ_0Z^\top=O(b^2/a)$，得 $L\widetilde U P=O(b^2/a)$。又 $R^\top\widetilde U P=aD+O(b)$，$D\succ0$。对任意单位向量 $w$，可取 $u=O(b/a)$ 满足
$$
R^\top\widetilde U(Pu+P_\perp w)=0 .
$$
故 $\|L\widetilde U P_\perp w\|\ge\sqrt{c_0}-O(b^3/a^2)$。由非全局假设，[定理 B 式 (4)](residual.md) 使每个 $q\in K$ 的余块算子范数至少为 $\gamma+\kappa$。因此 $\|B_qY_1\|\ge c_1>0$。由 (3)，最终 $\Phi\ge c_2s$。

## 3　再一层的方向约束

令 $h_1^2=1+\|Y_1\|^2,\ y=Y_1/h_1,\ u_1=\Phi/h_1^2,\ \nu=\langle y,B_q y\rangle$。由 (3) 有 $h_1^2\ge c_3s$，$u_1$ 有界且最终为正，$\nu\ge 2u_1-O(e^{-\tau s}/h_1^2)>0$。由 (2)–(3)，
$$
\begin{aligned}
(\log h_1)' &= \nu+O(\omega/h_1^2),\qquad
\nu=2u_1+O((1+\omega)/h_1^2),\\
y'&= B_qy-\nu y+O(\omega),\\
u_1'&\ge\|B_qy\|^2-2u_1\nu-C\omega
\ge \|B_qy-\nu y\|^2-C'\omega .
\end{aligned} \tag{4}
$$
末步利用 $\|y\|\le1$。故 $u_1$ 收敛，$y'$ 平方可积，且 $\log h_1/s\to\mu_1=2\lim u_1\le\mu$。若 $\mu_1=0$，从 (4) 积分到无穷得到 $u_1\le C e^{-\tau s}$，与 $u_1\ge c_2s/h_1^2$ 和 $h_1=e^{o(s)}$ 矛盾。故 $0<\mu_1\le\gamma$。

在每个固定长度时间窗上，$y$ 的变化量趋零，$\nu$ 以局部 $L^1$ 意义趋于 $\mu_1$。取任意窗口起点值与 $q$ 的窗口均值的联合聚点 $(y_*,q_*)$。对 (4) 的第二行积分，并用 (3) 的第二行，得到
$$
\|y_*\|=1,\quad y_*\in\mathcal E_1,\quad q_*\in K,\quad
B_{q_*}y_*=\mu_1y_*,\quad
2\min_{\pi\in K} f_\pi(y_*)=\mu_1 .
$$
最后一式的反向不等式取 $\pi=q_*$ 即得。实际归一化乘积负梯度 $M=F/\sum_i w_i$ 与 $X_q$ 的窗口均值之差也趋零，因为 $M-X_p\to0$ 且 $\|p-q\|\to0$。由 §1，这些聚点都满足定理 B 式 (1)。若 $Ly_*=0$，则第三条假设给出 $y_*\in\mathcal E_0$，与其在 $\mathcal E_1$ 中且为单位向量矛盾。

因此上述固定 $\mu_1$、限定 $y_*\in\mathcal E_1$ 的所有候选都满足 $\operatorname{rank}(Ly_*)=1$。秩不可能为 2，因为余块还必须有一个奇异值大于 $\gamma$。该候选集合紧，固定 $y_*$ 的可行乘子集凸。于是[定理 B §7](residual.md) 的证明逐项适用。一个奇异方向由 $Ly_*$ 固定，另一个方向有严格增长间隙，符号由凸性确定。固定小步长跟踪后者产生增长指数大于 $\gamma$ 的线性解，与[定理 A 式 (3a)](flow.md) 矛盾。判据得证。

## 4　一个严格增加覆盖范围的例子

取[切换分析附录](switching.md) 的四维秩一测量，选 $0<\delta<1/3$ 足够小以保留椭圆型周期，再加入以下四行，其中 $e_1,e_2$ 均在占用空间，余空间分量为零
$$
2(e_2\pm e_1)e_2^\top,\qquad 2e_2(e_2\pm e_1)^\top .
$$
这些行在 $Y=\operatorname{diag}(1,1,0,0)/2$ 及附录给出的较低代价可行解上都取等。它们只增加第二个占用坐标所对应的约束，故第一类行在 $K$ 中的总权重仍为 $1/2$。对正负符号等权，且给每类正的总权重，即可令全部乘子严格为正。候选余块集合不变，仍含可外部切换的三角形，且所有 $C$ 满足 $l^\top C t=\delta$。附录中 $Lx=0,\ \mu=\delta$ 的候选仍然成立。

为核对新判据，写 $Z_U=Z_V=[E,0]/2$，其中 $E$ 的两列为正交单位向量。对 $x\in\mathcal E$ 且 $Lx=0$，写 $x_U=[EA,EF],\ x_V=[EB,EG]$。两条矩阵约束给出 $B=A^\top$。一阶乘积变化为
$$
Z_U^\top x_V+x_U^\top Z_V
=\begin{pmatrix} A^\top & G/2\\ F^\top/2&0\end{pmatrix}.
$$
所有活跃行与该变化的内积为零。正负行取平均及新增四行取差，得 $A=0$。第一类行取差得 $F_{1,:}u+G_{1,:}v=0$。按附录构造，$u=(1,a)^\top$，$v=(c,(\delta\sqrt{1+\kappa^2}/a-c)/\kappa)^\top$。分别比较 $a,1/a$ 及常数项，且 $c$ 有两个不同取值，故 $F_{1,:}=G_{1,:}=0$。其余行恰好要求 $F_{2,:}=\lambda l^\top,\ G_{2,:}=\xi t^\top$。

于是 $\mathcal E_0=\mathcal E\cap\{x:Lx=0\}$ 恰为这两个参数构成的平面。每个 $B_q$ 保持该平面，因为右乘 $J_q$ 保持隐藏行所在的子空间，且 $\mathcal E$ 按隐藏投影 $L$ 正交分解。限制算子在 $(\lambda,\xi)$ 坐标中为 $\left(\begin{smallmatrix}0&\delta\\\delta&0\end{smallmatrix}\right)$，最大特征值 $\delta<\gamma/3$。新判据因此排除了该次优候选。这里仅排除指定的 $Y$。若其他问题中的已占用次级方向增长过快，或限制算子随乘子变化，本页的判据不足，统一结论见[定理 G](tame.md)。
