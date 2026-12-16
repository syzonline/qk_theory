# Q101　静态最优解与测试符号的证书

[全部决策](../checks-indep/out/q101_trials.csv)的验收条件是原问题全局最优性，以及对原问题全部最优解的严格负分差数量作出判定。求解、证书和抽样不确定性分别由 [候选搜索](../checks-indep/q101_limits.py)、[整数核验](../checks-indep/q101_certify.py)、[统计汇总](../checks-indep/q101_statistics.py) 处理。数据定义与运行命令见[风险报告](risk.md)。

## 1　需要验什么

把每个比较向量存成 $C_i=\operatorname{vec}(2X_i)^\top$，元素为 $-1,0,1$。按行展开 $g=\operatorname{vec}G$，训练约束为 $Cg\ge2$。设 $M=\operatorname{mat}(C^\top\mu)$，$\mu\ge0$，且所有正权重对应的约束取等。以下都是充分证书。

- **Frobenius**　$G=M$。这是严格凸二次规划 $\|G\|_F^2/2$ 的 KKT 条件，解唯一。
- **核范数**　$\|M\|_{\rm op}\le1$，$G=MP$，$P=P^\top\succeq0$，$(I-M^\top M)P=0$。任意可行 $H$ 满足 $\|H\|_*\ge\langle M,H\rangle\ge2\sum_i\mu_i$，$G$ 处两步同时取等。因此是全局最优解。其他最优解也须在正权重的约束上取等，且可写为 $H=MQ$，$Q\succeq0$，$(I-M^\top M)Q=0$。最后一步对 $H$ 的每个正奇异值对应的左右单位奇异向量 $u,v$ 使用 $u^\top M v\le1$，取等要求 $Mv=u$ 和 $M^\top u=v$。
- **整条线段**　若硬约束原点在全空间凸包内部，或满足[抽样定理 1](sampling.md)的较弱充要条件，直接返回 $G_F=I$、$\mathcal A_N=\{I+bT:|b|\le1\}$。快速路径用全部硬行去掉最后一个对角坐标后求 $C_{\rm hard}^\top\mu=\operatorname{vec}I$ 的正权重和右逆。硬行与 $I$ 均正交于 $T$，故遗漏坐标由其余坐标确定。整数右逆判据见[抽样核验](sampling.md)。这类记录的 N_ties_max 是端点处的最大平局数。

## 2　把最优性写成局部方程

浮点内点法或约束优化提出紧约束。去重后以带主元 QR 提出行基 $W$，行数 $r\le64$。对于省略的紧约束，逐条给出有理数向量 $a$，核实 $a^\top W=C_i$ 且 $\sum a_j=1$。将省略行的非负乘子固定为二进有理数，合计贡献记 $M_0$。待求乘子 $x\in\mathbb R^r$，$M=M_0+\operatorname{mat}(W^\top x)$。记 $\mathrm{vech}$ 为含对角的上三角部分。需要解的方程 $h=0$ 为

$$
\begin{array}{ll}
F:& W\operatorname{vec}M-2\mathbf1=0,\\[2pt]
N,\ \operatorname{rank}G=8:&
 W\operatorname{vec}(MP)-2\mathbf1=0,\quad
 \mathrm{vech}(M^\top M-I)=0,\\[2pt]
N,\ \operatorname{rank}G=7:&
 W\operatorname{vec}(MP)-2\mathbf1=0,\quad
 \mathrm{vech}(M^\top M+zz^\top-I)=0,\quad Pz=0 .
\end{array}
$$

核范数的额外变量是 $P$ 的 36 个上三角元素，秩七时另有 $z\in\mathbb R^8$。秩八要求 $P\succ0$。秩七要求某个 $z_j\ne0$ 且去掉对应行列的主子矩阵正定。由 $Pz=0$，该主子矩阵和核向量确定 $P$ 的二次型，所以 $P$ 半正定且秩为 7。$M^\top M=I-zz^\top$ 保证 $M$ 在 $z^\perp$ 上等距。这些方程没有假设所有数据的最优解只能有这两种秩。

**唯一性依据。** 验出 $x>0$ 和 $Dh$ 非奇异后，若还有核范数最优解 $H=MQ$，则 $W\operatorname{vec}(M(Q-P))=0$。秩七还满足 $(Q-P)z=0$。只在 $P$ 变量上扰动 $Q-P$ 就是雅可比矩阵的核向量，必须为零。这样由对偶等号把局部证书提升为全局唯一性。

## 3　用整数验证根

变量向量记作 $y$。定点数中心 $y_0$ 和近似逆矩阵 $B$ 由浮点数提议。向量范数用最大绝对值，矩阵算子范数用最大行绝对值和。若半径 $\rho>0$ 满足

$$
\|B h(y_0)\|_\infty\le\rho/2,\qquad
\|I-BDh(y_0)\|_\infty+\|B\|_\infty L\rho\le1/2 ,
$$

则 $y\mapsto y-Bh(y)$ 在闭球上是映入自身的压缩映射。第二式还保证 $B$ 和球内的 $Dh$ 可逆，故不动点是精确方程根。

$L$ 是 $Dh$ 的全局 Lipschitz 上界。Frobenius 取零。对核范数，每个 $\delta M$ 元素的绝对值至多 $r\|\delta y\|_\infty$。第一组的二阶双线性项按 $2\cdot64\cdot8\cdot r$ 控制。第二组按 $2\cdot8r^2$ 控制，含 $z$ 时再加 2。$Pz$ 的界为 16。故满秩可取 65536，秩七可取 66000。

### 3.1　快速核验

中心分母 $D=2^{49}$。记 $J=D\,Dh(y_0)$，$h_0=D^2h(y_0)$。$J$ 为整数，$h_0$ 用任意精度整数。令 $B=B_0/b$，$B_0$ 为整数矩阵，$b$ 是至多 $2^{23}$ 的二次幂。设 $j=2^{24}$，$J_s=\lfloor jJ/D\rfloor$，$n=\dim y$，$b_N=\|B_0\|_\infty$。则

$$
\|I-BDh(y_0)\|_\infty\le
\frac{\|bjI-B_0J_s\|_\infty+n b_N}{bj}.
$$

取 $t=1+\lfloor 2\|B_0 h_0\|_\infty/(bD)\rfloor$、$\rho=t/D$，交叉相乘核验两式。若 $F$ 方程接近退化，也可以整数消元精确解出权重再验原始与对偶条件。

**精度与溢出。** $C$ 与 $W$ 元素绝对值至多 1，省略乘子按总量限制在 $2^{60}$ 内。$x,M,P$ 的中心元素按绝对值不超过 8 验收。形成 $J$ 时最大的 64 位内积上界是 $64\cdot8\cdot8D=2^{61}$。逆矩阵乘积要求 $b_N\max |J_s|+bj<2^{62}$，取行和前另验 $n\max |bjI-B_0J_s|<2^{63}$。乘积 $MP,M^\top M$ 的定点分子、残差和最终不等式使用 Python 任意精度整数。正定性使用无分数消元验证顺序主子式。

### 3.2　高精度核验

少数接近总体解集、奇异或约束切换的样本改用分母 $D=2^{144}$ 的整数迭代改进。此时 $B=B_0/D$，$J,h_0$ 的比例同上，直接用 $\|D^2I-B_0J\|_\infty/D^2$ 和 $\|B_0h_0\|_\infty/D^3$。高精度求根与重新选择紧约束只影响能否找出证书。验收仍使用上面两条压缩不等式与全局条件。

## 4　约束、符号与平局

正乘子通过 $x_{0,i}>\rho$ 核实。正定性用 $P_0-8\rho I\succ0$，或同样检验秩七的主子矩阵并核实 $|z_{0,j}|>\rho$。令 $m,p$ 分别是 $M_0^{\rm center},P_0$ 的元素绝对值最大值。乘积相对中心的元素误差上界为

$$
u=8\rho(rp+m+r\rho)
$$

并加上向下取整的误差。Frobenius 情形直接用 $r\rho$。未进入紧约束集合的训练行，比较误差至多 $64u$。单比特的两倍分差 $s_b(s^\top G)_b$ 误差至多 $8u$。若区间含零，仅在证得对应行 $v=a^\top W$ 且 $\sum a_i=0$ 时记录为精确平局。训练约束若贴住边界，使用 $\sum a_i=1$ 的同样检验。原试点的两对平局都是两条紧约束相减，分差无需任何浮点容差即可判零。

代码没有把缺失证书当成零误选。候选搜索全部失败时输出未决。此次试点和主实验没有未决记录。通过核验得到的是给定训练数据上的结论。把各训练集当作独立随机观测后的推断见[统计命题](risk.md)。
