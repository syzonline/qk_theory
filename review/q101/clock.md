# Q101　损失、分差和实际时间

**在同一批有限可分行上，直接训练的损失与 $1/t$ 同阶，联合训练与 $1/(t\log t)$ 同阶。** 在[定理 G](tame.md)及[固定步长定理](gd.md)的条件下，首项常数由两个静态最优值给出。这里 $t$ 为真实流时间，同步梯度下降取 $t=\eta j$，损失 $L$ 按实际使用的权重计算。等权齐次连续流的量级和对齐推论已有先例，见[文献定位 §3](../q105/literature.md)。

## 1　首项

令 $\nu_F=\|G_F\|_F,\ \nu_N=\min_{G\in\mathcal N}\|G\|_*=1/\gamma$，$\mathcal N$ 为单位分差最小核范数解集。记 $m$ 为最小训练分差。则
$$
\begin{array}{c|c|c}
 &L & m\\\hline
\text{直接}&\nu_F^2(1+o(1))/t&\log t+O(1)\\
\text{联合}&\nu_N(1+o(1))/(2t\log t)&\log t+\log\log t+O(1).
\end{array}\tag{1}
$$
两类更新在所有数据上都以 $m$ 归一化方向。式 (1) 不提供任何给定数据的最后一次误选时刻。

写 $R=\sum_i w_i,\ M=\sum_i w_i X_i/R$，则 $R/L\to1$，$m=\log(1/L)+O(1)$。取归一化时钟 $s$，$ds/dt=R$，离散步取 $\delta_j=\eta R_j$。

**直接更新。** $M\to M_F=G_F/\nu_F^2$。为证此结论，令 $F=-\log\sum_i\omega_i e^{-m_i}$，$M_e=\nabla F$ 为指数平均。其 Hessian 为负协方差，一致有界。按[定理 G §5](tame.md)以及[离散证明 §5](gd.md)，$G/m\to G_F$。与任一可行矩阵的内积给出 $m\gtrsim s$，因为 $\langle G-G_0,G_F\rangle\ge s$。在离散步之间作直线插值，$G'=M_e+O(e^{-c s})$ 几乎处处成立，因为 $M_e-M=O(e^{-m})$ 且步长 $\delta_j=O(e^{-m_j})$。连续轨道同样满足此式。

由凹性，$(\|M_e\|^2)'\le Ce^{-c s}$，故范数有极限 $\ell\ge1/\nu_F$。另一方面 $F'=\|M_e\|^2+O(e^{-c s})$ 给 $m/s\to\ell^2$。积分 $G'$ 得 $\limsup\|G\|/s\le\ell$，于是 $\nu_F\ell^2\le\ell$。故 $\ell=1/\nu_F$，再用 $\langle M_e,G_F\rangle\ge1$ 及 Cauchy 等号即可。这也给出任意正权重下直接训练的唯一极限乘积梯度，无须活跃行线性无关。

**联合更新。** 由[方向对齐](interpolation.md) §2.2，$S=\|W\|^2/2$、$W=[U\ V]$ 满足
$$
\|WJ(M)-\gamma W\|=o(\sqrt S),\qquad m/S\to\gamma .
$$
所以 $\|\nabla_W L\|^2/L^2\sim 2\gamma m$。这只用到最高增长率上的对齐，不要求 $M$ 在所有方向上都已收敛。直接更新对应 $\|\nabla_G L\|^2/L^2\sim1/\nu_F^2$。

**还原时间。** 连续时 $(1/L)'_t=\|\nabla L\|^2/L^2$。离散情形沿每步线段的 Hessian 为 $O((1+S_j)L_j)=o(1)$（直接更新为 $O(L_j)$），见[离散证明](gd.md) §2、§3.3。由 Taylor 公式及 $L_{j+1}/L_j\to1$，
$$
\frac{1/L_{j+1}-1/L_j}{\eta}
=(1+o(1))\frac{\|\nabla L_j\|^2}{L_j^2}.
$$
上述相邻损失比由步内分差变化 $o(1)$ 得到。写 $x=1/L$，离散时可在物理时间上对 $x$ 线性插值。直接流积分常数即得 (1)。联合训练中 $dx/dt\sim2\gamma\log x$，故 $d(x/\log x)/dt\to2\gamma$，先得 $\log x\sim\log t$，再得 $x\sim2\gamma t\log t$。最后由[最大秩证明式 (10)](max-rank.md)，存在轨迹相关常数 $c_*>0$ 使 $e^{-2\gamma s}m\to c_*$，所以
$$
2\gamma s=\log\log t-\log c_*+o(1).
$$

## 2　每条训练分差的加性常数

直接更新由 §1 取 $M_*=M_F$，联合更新由[完整对偶极限定理](dual-limit.md)取 $M_*=\lim M$。令 $\pi^*$ 为所有满足 $\sum_i\pi_i X_i=M_*$ 的概率向量中 $\sum_i\pi_i\log(\pi_i/\omega_i)$ 最小者。严格凸性给唯一性。$M_e$ 处对应的最小者正是指数平均权重，因为在其约束集上 $\sum_i\pi_i m_i$ 恒定。由[熵稳定性式 (3)](entropy.md)，真实归一化权重也收敛到 $\pi^*$。因此
$$
m=\log(1/L)+\min_{i:\pi_i^*>0}\log\frac{\omega_i}{\pi_i^*}+o(1),\qquad
m_i=\log(1/L)+\log\frac{\omega_i}{\pi_i^*}+o(1)\quad(\pi_i^*>0). \tag{2}
$$
当 $\pi_i^*=0$ 时，$m_i-\log(1/L)\to+\infty$。两条权重都趋零的行，不能据此确定分差之差。式 (2) 适用于本文条件下的全部直接和联合轨迹，包括满足[离散定理](gd.md)的固定步长迭代。原试点四个零极限分差的定号只用到 (2) 两项相减，见[平局证明](gap.md)。
