# Q101　联合训练的完整对偶极限

**定理。** 对任意有限可分矩形测量 $X_i$，取 $G=U^\top V$、$W=[U\ V]$、$m_i=\langle G,X_i\rangle$、$m=\min_i m_i$。采用[全局定理 §5](tame.md)中固定正权重的成对 logistic、分组 softmax 或指数损失 $L$。令
$$
w_i=-\partial L/\partial m_i,\qquad \pi_i=\frac{w_i}{\sum_jw_j},
\qquad M=\sum_i\pi_iX_i,\qquad \gamma=\lim\frac{2m}{\|W\|_F^2}>0 .
$$
若 $\Delta=U_0U_0^\top-V_0V_0^\top$ 满足 $n_+(\Delta)=d_1$ 或 $n_-(\Delta)=d_2$，其中 $d_1,d_2$ 分别为 $U,V$ 的列数，则联合连续流满足
$$
\boxed{\quad M(s)\longrightarrow M_* =\lim_{s\to\infty}\frac{\mathcal A(G(s))}{2s},
\qquad \|M_*\|_{\rm op}=\gamma .\quad} \tag{1}
$$
这里 $ds/dt=\sum_i w_i$，$\mathcal A$ 保持奇异向量并把奇异值替换为其反双曲正弦。$M_*/\gamma$ 是单位间隔核范数问题的全局最优对偶证书。结论涵盖两侧同时落在 $M_*$ 零空间的矩阵块，允许最优对偶解不唯一。

同样结论适用于满足[插值定理](interpolation.md)式 (1) 的轨迹，以及[固定步长定理](gd.md)两个充分条件之一成立时的全部离散状态 $M_j$。后者取 $s_{j+1}-s_j=\eta\sum_i w_{i,j}$。该文的插值经过所有节点且 $s_j\to\infty$，因此逐时极限直接给出逐步极限。

## 1　证明导引

[增长率定理](dual-rate.md)及[插值证明](interpolation.md)先得到 (1) 的右端极限，以及一列时刻上的 $M\to M_*$。下表穷尽[选图引理](tame.md)给出的 $W=P(b)+N(b)u$，其中 $\rho=\|u\|$，基点 $b$ 对所有半代数条件的归属最终固定。

| 法向距离 | 逐时证明 | 关键估计 |
|---|---|---|
| $\rho$ 有界 | [有界法向](bounded-dual.md) | 小竖直梯度处的相对能量聚点不含区间 |
| $\rho$ 无界且有正半代数芽 $h$ 满足 $0<\limsup\rho/h(b)<\infty$ | [球内情形 A](normal-dual.md) | 极限纤维保留临界微分关系 |
| 其余情形 B，$\bar L$ 有最大元 | [下半径证明](cut-dual.md)与[商群推广](lower-dual.md) | 按商阶吸收无界球内坐标的多项式误差 |
| 情形 B，$\bar L$ 没有最大元 | [上半径证明](upper-dual.md) | 只需选定有限组导数，利用最近高度排除有限慢时间上的能量逃逸 |

**表中商群的定义。** 情形 B 中正半代数基点芽按比值趋于有限正数划分阶。乘法诱导全序加法群 $\Gamma$，其中 $[f]<[g]$ 意味着 $f=o(g)$。下类 $L$ 满足 $\limsup\rho/f(b)=\infty$，上类 $U$ 满足 $\rho/f(b)\to0$。令 $H=\{v\in\Gamma:L+v=L\}$，这是凸子群。$\bar L,\bar U$ 是两类在全序商群 $\Gamma/H$ 中的像。下半径证明式 (1) 的积分发散只用[球面证明 §§5–6](sphere.md)，对每个下类芽成立，两个商群分支均可引用。

各分支都先在每个足够晚的单位时间窗内找一个时刻，利用[Schur 消去与正负特征向量的修正](dual-rate.md)识别该时刻的证书。随后将权重带回窗的起点。无界时用[相对分差输运和相对熵恒等式](normal-dual.md)，不要求归一化权重的时间导数有界。这给出 (1)。用真实损失时，指数平均权重与 $\pi$ 相差 $O(e^{-m})$，故极限一致。

## 2　每条训练行的极限

写 $\omega_i$ 为[全局定理 §5.1](tame.md)中的指数尾部系数，分组时 $\omega_i=\nu_g c_i$。有
$$
\pi\longrightarrow\pi^*
=\arg\min_{q\ge0,\ \sum_iq_i=1,\ \sum_iq_iX_i=M_*}
\sum_iq_i\log(q_i/\omega_i).\tag{2}
$$
事实上，给定当前指数平均矩阵，指数权重就是相应约束下的唯一极小点，因为约束固定了 $\sum_i q_i m_i$。由[熵稳定性式 (3)](entropy.md)及 (1)，
$\|\pi-\pi^*\|_1\le C(\|M-M_*\|_F+e^{-m})$。因此相对熵是在**给定选中矩阵**的概率纤维内最小化。该式本身没有在不同最优矩阵之间作选择。

由[实际时钟式 (1)–(2)](clock.md)，对连续流的实际时间 $t$ 或固定步长时的 $t=\eta j$，
$$
m_i-\log t-\log\log t\longrightarrow
\begin{cases}
\log(2\gamma\omega_i/\pi_i^*),&\pi_i^*>0,\\
+\infty,&\pi_i^*=0 .
\end{cases}
$$
取最小值即可得到最小训练分差的加性常数。对测试行的极限零分差仍需单独定号。

[符号验算脚本](../checks-indep/q101_tame.py)与[输出](../checks-indep/out/q101_tame.txt)逐项核对坐标、度量、输运与截断的恒等式。多解时 (1) 可以依赖初值，见[唯一原问题最优解的反例](lex.md)。
