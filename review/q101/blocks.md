# Q101(c)　多个属性组的增长尺度与正反响应

**各组学习速度由它们的最小训练贡献除以组宽决定。** 在下述凸包条件及 (I) 下，每组平均对角元都有正的增长系数，所有单比特测试最终严格正确。最快组决定核范数方向，其余组虽被这个归一化消掉，仍按可计算的幂次增长。任意正权重决定一个可见残差。对完整硬行上的指数倾斜，任意跨组边都有显式的正反向修正，包括组宽相同、不同及多个匹配共享属性的情形。

这将[两组不等宽定理](unequal.md)从特定配权、标量初值及邻域推广到任意满足 (I) 的初值。原有入口证明仍可处理一些不满足 (I) 的对称轨迹。[更高阶响应](unequal-cross.md)处理首项为零时的初值依赖。

## 1　数据条件与结论

在 $d\times d$ 打分矩阵上用固定的正交分组 $P_j$，$j=1,\ldots,g$，$\sum P_j=I$，组宽 $n_j=\operatorname{tr}P_j$。记
$$
\mathcal W=\{P_1,\ldots,P_g\}^{\perp},\qquad
\Pi=\Pi_{\mathcal W},\qquad
\lambda_j=c_j/n_j,\quad c_j>0,\qquad
M_0=\sum_j\lambda_j P_j,\quad \gamma=\max_j\lambda_j .
$$
给定有限个训练矩阵 $X_i$。每组都有迹下界，称同时达到全部下界的行为硬行，集合为 $\mathcal H$。要求
$$
\operatorname{tr}_j X_i=\langle P_j,X_i\rangle\ge c_j,\qquad
\min_{i\in\mathcal H}\langle X_i,Y\rangle
\le-\xi\|Y\|_F\quad(Y\in\mathcal W),\qquad \xi>0 . \tag{1}
$$
第二式要求非空硬行的投影在可见空间内包围零。不需要独立位、均匀配权或正反向成对出现。由此 $M_0$ 是硬行凸组合。用[定理 G](tame.md)的固定正权重 logistic、分组 softmax 或指数损失及归一化时钟 $s$。令 $\omega_i$ 为相应的指数尾权重，
$$
\begin{gathered}
a_j=\operatorname{tr}_j G/n_j,\qquad D=\sum_j a_jP_j,\qquad
Y=G-D,\qquad r=\sum_j c_j a_j,\qquad b=\min_j a_j,\\
\phi(Y)=\log\sum_{i\in\mathcal H}\omega_i e^{-\langle X_i,Y\rangle},\qquad
Y_*=\arg\min_{\mathcal W}\phi,\qquad \mathcal H_*=\nabla^2_{\mathcal W}\phi(Y_*).
\end{gathered}
$$
由 (1)，$\phi$ 至少线性增长，Hessian 是可见投影的正权协方差，对每个有限点均正定。故 $Y_*$ 唯一。

**定理。** 直接流从任意有限起点出发，有常数 $A_{F,j}\in\mathbb R,\ \kappa>0$，使
$$
a_j=\lambda_j s+A_{F,j}+O(e^{-\kappa s}),\qquad
Y=Y_*+O(e^{-\kappa s}). \tag{2}
$$
联合流从满足 (I) 的任意起点出发，存在 $A_j>0$，有
$$
\begin{gathered}
a_j=A_j e^{2\lambda_j s}+O(1),\qquad Y=Y_*+O(1/b),\\
M=M_0-\nabla_{\mathcal W}\phi(Y)+O(e^{-\kappa b}),\qquad
m=\min_i\langle G,X_i\rangle=r+O(1).
\end{gathered}\tag{3}
$$
两者也适用于[固定步长定理](gd.md)中的同步全批量迭代，在相应节点 $s_\ell=\sum_{h<\ell}\eta R_h$ 取值。按实际时间 $t$（离散步用 $t=\eta\ell$），直接训练 $r=\log t+O(1)$，联合训练 $r=\log t+\log\log t+O(1)$，故后者 $a_j\asymp(\log t)^{\lambda_j/\gamma}$。对坐标分组、符号查询和单比特翻转，分差是所在组的 $a_j/2+O(1)$。

**逐块首项。** 写 $Y_{ij}=P_i Y P_j$，同样记其他分块，取
$$
\lambda_{ij}^+=\max(\lambda_i,\lambda_j),\qquad
\lambda_{ij}^-=\min(\lambda_i,\lambda_j),\qquad
R_{ij}=\lambda_{ij}^+Y_{*,ij}+\lambda_{ij}^-Y_{*,ji}^\top .
$$
则 $R\in\mathcal W$，在联合训练下
$$
\boxed{\quad(a_i+a_j)(\nabla_{\mathcal W}\phi(Y))_{ij}\longrightarrow R_{ij}.\quad} \tag{4}
$$
令 $\mathcal D H=DH+HD$，则 $Y-Y_*=\mathcal H_*^{-1}\mathcal D^{-1}R+o(1/b)$。不同块的曲率可以耦合，不能把这个统一余项直接改为 $o(1/(a_i+a_j))$。§5 给出对掩码倾斜可以逐边使用的版本。

## 2　直接方向和联合训练的第一层极限

任意可行解满足 $\langle M_0,G\rangle\ge1$。直接训练的最小 Frobenius 解为 $M_0/\|M_0\|_F^2$，它可行且取等。对连续直接流 $G'=M$，$a_j'\ge\lambda_j$。损失趋零可由与分离矩阵配对得到，或直接用[固定步长证明](gd.md) §5 的梯度下界。两种时钟均发散。充分晚时各 $a_j$ 都正，故
$$
\tfrac12(\|Y\|^2)'=\langle G,M\rangle-\langle D,M\rangle
\le m+C-r\le C-\xi\|Y\|.
$$
这里及下文无下标的矩阵范数用 Frobenius 范数。故 $Y$ 有界。每个非硬行比分差最小的硬行多出至少 $c s-O(1)$，因为至少一个组迹有固定正增量。因此 $M=M_0-\nabla_{\mathcal W}\phi(Y)+O(e^{-c's})$。取组迹并积分，再对 $Y-Y_*$ 用有界球上的强凸性，缩小指数即得 (2)。

直接迭代中，$G_{\ell+1}=G_\ell+\delta_\ell M_\ell$，$\delta_\ell=\eta R_\ell$，$\sum\delta_\ell=\infty$，否则打分有界。$a_{j,\ell}$ 至少以 $\lambda_j s_\ell$ 加常数的速度增长。由[直接收敛](gd.md)及该极限的正比例组迹，$m_\ell\ge c s_\ell$ 最终成立，故 $\delta_\ell=O(e^{-c s_\ell})$。在每段作直线插值，由 $M$ 对 $G$ 的导数一致有界，$G'=M+O(e^{-c s})$。上一段有界性估计的额外项至多为 $O(e^{-c s}\|Y\|)$，其余证明不变。$\mathcal W=\{0\}$ 时 $Y$ 恒为零，可直接略去关于 $Y$ 的强凸性论证。

对核范数，最优值为 $1/\gamma$，由 $M_0$ 给出下界，由任意 $\lambda_j=\gamma$ 的 $P_j/c_j$ 达到。任何最优解在 (1) 中都必须有 $Y=0$，因为
$$
1\le \langle M_0,G\rangle-\xi\|Y\|\le\gamma\|G\|_*-\xi\|Y\|.
$$
取等还强制所有 $a_j\ge0$，且 $\lambda_j<\gamma$ 的组为零。于是最优集是这些最快组 $P_j/c_j$ 的凸包。[最大秩定理](max-rank.md)已知最快组全都会出现。下面独立证明所有组的速度，只使用[增长率定理](dual-rate.md)和[逐时梯度](pointwise.md)，不以最大秩定理作前提。

## 3　逐次确定各组增长率

记 $\widehat M=\lim\mathcal A(G)/(2s)$ 为对偶增长率证书，$\mathcal A$ 对奇异值施加反双曲正弦。$M$ 是真实归一化梯度。以下用
$$
W'=WJ(M)+E,\qquad \|E\|=o(1/\|W\|),\quad
W^\top W=2J(G)_++O(1) . \tag{5}
$$
前者包含[同步更新的连续插值](gd.md)，后者为[增长率定理式 (10)](dual-rate.md)。撇号及以下微分均在连续时钟上。

将已经处理的组记为 $A$，其余为 $B$，同名字母也表示相应坐标块。初始 $A$ 为空。归纳假设为每个已处理组最终 $a_i>0$，且 $\widehat M$ 在这些组的行和列上等于 $M_0$，其 $\lambda_i$ 均不小于 $\|\widehat M_{BB}\|_{\rm op}$。由[逐时梯度定理](pointwise.md)在正奇异方向上的结论，
$$
\delta=\|P_A(M-M_0)\|+\|(M-M_0)P_A\|\longrightarrow0 .
$$
若 $B$ 非空，置
$$
N=1+\sum_{j\in B} N_j,\qquad N_j=\|U P_j\|^2+\|V P_j\|^2,\qquad
\lambda=\max_{j\in B}\lambda_j,\qquad \mu=\|\widehat M_{BB}\|_{\rm op}.
$$
$\widehat M$ 是训练行的凸组合，故 $\mu\ge\lambda>0$。

**余下组的能量上界。** 由 $\langle G,M\rangle\le m+C\le r-\xi\|Y\|+C$，丢去已处理组的非负迹超额，含 $A$ 的 $Y$ 项至多为 $C\delta\|Y\|$，得到
$$
\langle G_{BB},M_{BB}\rangle
\le \sum_{j\in B} c_j a_j-(\xi-C\delta)\|Y\|+C .
$$
两端除去 $Y$ 的各项均为 $O(N)$，故 $\|Y\|=O(N)$。同时 (5) 给
$$
\begin{aligned}
N'&=4\langle G_{BB},M_{BB}\rangle
+2\langle G_{AB},M_{AB}\rangle+2\langle G_{BA},M_{BA}\rangle+o(1)\\
&\le 4\sum_{j\in B} c_j a_j-2\xi\|Y\|+C\le 2\lambda N+C ,
\end{aligned}\tag{6}
$$
因为 $2n_j|a_j|\le N_j$，两个交叉项可由 $O(\delta\|Y\|)$ 吸收。因此 $N\le C'e^{2\lambda s}$。

**下界和对偶块。** 由 $\|Y\|=O(N)$ 得 $G=\sum_{i\in A}a_i P_i+O(N)$。$J(G)_+$ 对输入按 Frobenius 范数 Lipschitz，可用两个特征基逐项比较。式 (5) 表明 $W^\top W$ 与一个秩至多为 $h_A=\sum_{i\in A}n_i$ 的矩阵相差 $O(N)$。增长率定理和归纳中的排序给
$$
C N\ge \sigma_{h_A+1}(W)^2=e^{2\mu s+o(s)} .
$$
故 $\mu=\lambda$，且 $\log N=2\lambda s+o(s)$。对 $\lambda_j=\lambda$ 的每个余下组，$\operatorname{tr}_j\widehat M\ge n_j\lambda$。算子范数取等迫使 $\widehat M$ 在其每个坐标的行列均等于 $\lambda I$，因为对应对角元必须等于该行列的最大允许长度。

**至少能处理一组。** 仅凭指数无法判定哪个组的平均对角元为正。这里使用[增长率定理 §2](dual-rate.md)的图上近似 $\|W-P(b_0)\|\le e^{o(s)}$，其中 $b_0$ 表示该文选定的基点。余下组因子合起来的范数是 $e^{\lambda s+o(s)}$。因此将这些因子全部换成对应的图上坐标，对 $a_j/N,\ N_j/N$（$j\in B$）只产生 $o(1)$ 误差。图上比值有界且半代数，故都有极限。由 (6)，
$$
0\le 2\lambda-4\sum_{j\in B}c_j a_j/N
\le 2\lambda-(\log N)'+C/N .
$$
右端平均趋零，故左端本身趋零。又 $\sum_{j\in B}N_j/N\to1$，每个 $2n_j a_j\le N_j$，所以 $N_j/N$ 极限为正的组都满足 $\lambda_j=\lambda$ 和 $2n_j a_j/N_j\to1$。取至少一个这样的组加入 $A$，归纳假设保持。有限次后所有组最终都正，$\widehat M=M_0$，从而 $M\to M_0$。


**从正号到精确增长率。** 现在 $\langle D,M\rangle\ge r$，而 $\langle Y,M\rangle=o(\|Y\|)$，故 (1) 给 $\|Y\|=O(1)$。由 (5) 或[两组 Gram 界](unequal.md)式 (8)，
$$
L=U^\top U=D+O(1),\quad K=V^\top V=D+O(1),\quad
G'=LM+MK+o(1).
$$
每个 $a_j$ 都趋于正无穷，因为 $G=D+O(1)$ 且 $\widehat M$ 的最小奇异值为正，故 $\sigma_{\min}(G)$ 按正指数增长。取组迹给 $a_j'=2(\operatorname{tr}_j M/n_j)a_j+O(1)$。特别地 $a_j'/a_j\to 2\lambda_j$，$b$ 指数增长且 $\max a_j$ 至多为 $b$ 的某个固定幂。

每个易行至少在一组上额外贡献固定正量乘 $b$，而 $m=r+O(1)$。用真实损失的指数尾部，得到 (3) 中的 $M$ 展开，$\operatorname{tr}_j M=c_j+O(e^{-\kappa b})$。所以
$$
a_j'=2\lambda_j a_j+O(1).
$$
其对数导数的误差绝对可积，故 $e^{-2\lambda_j s}a_j\to A_j>0$。再积分尾项得 (3) 第一式。现在 $r'\sim2\gamma r$，$r$ 严格增加。直接训练有 $r'\to\sum c_j\lambda_j$。两条连续流均有 $dt/ds=\Theta(e^r)$。直接流积分得 $t\asymp e^r$，联合流对比 $(e^r/r)'$ 得 $t\asymp e^r/r$。离散情形把实际时间按节点线性插值，段上分差变化 $o(1)$，相同的比较几乎处处成立。故两种实际时间结论也成立。

## 4　不同增长尺度下的响应

置 $h=\nabla_{\mathcal W}\phi(Y)$，由 $M\to M_0$ 得 $h\to0$，进而 $Y\to Y_*$。若 $\mathcal W=\{0\}$，以下残差结论直接成立。否则 (3) 的梯度展开和 $a_j$ 的增长给
$$
Y'=-\mathcal D h+\Pi[(L-D)M_0+M_0(K-D)]+o(1). \tag{7}
$$

**常数强迫项。** 记 $L_1=L-D,\ K_1=K-D$。由
$L^2=GG^\top+U^\top\Delta U,\ K^2=G^\top G-V^\top\Delta V$，逐块取出
$$
\begin{aligned}
(a_i+a_j)L_{1,ij}&=a_jY_{ij}+a_iY_{ji}^\top+U_i^\top\Delta U_j+O(1),\\
(a_i+a_j)K_{1,ij}&=a_iY_{ij}+a_jY_{ji}^\top-V_i^\top\Delta V_j+O(1).
\end{aligned}
$$
这里 $U_i=UP_i,\ V_i=VP_i$。$\Delta$ 一致有界。若 $\lambda_i>\lambda_j$，则 $a_j/a_i\to0$，不平衡项除以 $a_i+a_j$ 后至多为 $O(\sqrt{a_j/a_i})$。此时 $L_{1,ij}\to Y_{*,ji}^\top,\ K_{1,ij}\to Y_{*,ij}$。反向情形交换两组。若 $\lambda_i=\lambda_j$，两组均值可比。计算 $\lambda_j L_{1,ij}+\lambda_i K_{1,ij}$ 时，不平衡项之差除以 $a_i+a_j$ 趋零。因为 $\|U_i-V_i\|^2=\operatorname{tr}_i(L+K-G-G^\top)=O(1)$，另一组同理。因此每个块的极限都是 (4) 中的 $R_{ij}$，对角块已经迹零。式 (7) 化为
$$
Y'=-\mathcal D h+R+o(1). \tag{8}
$$
这里的不平衡消去只用有界性，不要求初始两侧相同。

**说明为何每个块都能得到首项。** 写 $z=\mathcal D h-R$，在 $\mathcal W$ 中选分块正交坐标。$\mathcal D$ 在每块为正标量 $a_i+a_j$。将同阶者合并，按增长率从快到慢分成 $l$ 层，记
$$
\mathcal D=\operatorname{diag}(d_\nu(s)(B_\nu+o(1))),\quad
B_\nu\succ0,\quad d_\nu\to\infty,\quad d_{\nu+1}/d_\nu\to0 .
$$
可取 $d_\nu=e^{2\lambda s}$，$\lambda$ 为该层所含块的 $\max(\lambda_i,\lambda_j)$。取 $D_s=\operatorname{diag}(d_\nu I)$，$B_0=\operatorname{diag}(B_\nu)$。由 (8)、$\mathcal D'\mathcal D^{-1}=O(1)$ 和 $\nabla^2\phi\to\mathcal H_*$，
$$
z'=-D_s[(B_0\mathcal H_*+o(1))z+o(1)] . \tag{9}
$$
所有 $o(1)$ 都指系数或独立的强迫项，不预先假设 $z$ 有界。

令 $u=B_0^{-1/2}z$，则常矩阵变为对称正定 $C=B_0^{1/2}\mathcal H_*B_0^{1/2}$。按上述次序逐块消元得 $C=T^\top P T$，其中 $T$ 单位块上三角，$P$ 块对角正定。令 $w=Tu$。因 $D_s^{-1}T D_s\to I$，有
$$
w'=-D_s[(T^\top P+o(1))w+o(1)] .
$$
极限系数为块下三角，各对角块正定。取小常数 $\epsilon>0$，再将第 $\nu$ 块乘 $\epsilon^\nu$，使每一行所有严格下三角块的范数之和小于该行对角块最小特征值的四分之一。上三角扰动因缩放固定仍趋于零。令 $v$ 为缩放后各块欧氏范数的最大值，在达到最大值的每一块上，范数的上右导数至多为
$$
d_\nu(-c v+o(1))
$$
对某个 $c>0$ 成立。故 $v$ 一旦晚时高于任意给定的正容差，就以至少固定正数乘 $\min d_\nu$ 的速度下降，越过后不能反向穿越。得 $z\to0$，即 (4)。这一步允许最快块与最慢块之间的比无界。

由 (4)，$\|h\|=O(1/b)$。在 $Y_*$ 处逆映射的 Taylor 展开给 $Y-Y_*=\mathcal H_*^{-1}h+O(\|h\|^2)$，故得 (3) 的残差及 (4) 后的统一余项。

## 5　掩码模型与命题 C

取全部符号查询，对每组至少翻一位，$X=\sigma(\sigma\odot m)^\top/2$。硬行在每组恰翻一位，训练含全部硬行，任意正权，易行可任意取舍。则 $c_j=1/2,\ \lambda_j=1/(2n_j)$。假设至多一组宽度为 1。均匀硬行平均为 $M_0$。在 $\mathcal W$ 上，每个组内迹零块的协方差是 $I/(4n_i)$，不同跨组无序位置的协方差为零。对组宽 $p\le q$ 的两个属性 $u,v$，按 $E_{uv},E_{vu}$ 排列的协方差为
$$
H_{pq}=\frac1{4pq}\begin{pmatrix}p&1\\1&q\end{pmatrix}.
$$
这些公式直接用查询符号的正交性与各组选列独立性。各块正定，故 (1) 成立。若两组同时是单点，跨组的两个位置在硬行中恒相等，(1) 在此空间上失败。

若硬行权重正比于 $\exp\langle Z,X\rangle$，则 $Y_*=\Pi Z$，此处重新加权后硬行均匀，$\mathcal H_*$ 就是上述协方差。设 $a,\tilde a$ 为 $u,v$ 所在两组的均值。由 (4) 得
$$
\boxed{\quad
(a+\tilde a)
\binom{G_{uv}-Z_{uv}}{G_{vu}-Z_{vu}}
\longrightarrow
\frac{2}{pq-1}
\begin{pmatrix}
q^2-p&q(p-1)\\
p^2-q&p(q-1)
\end{pmatrix}
\binom{Z_{uv}}{Z_{vu}} .
\quad}\tag{10}
$$
式中的矩阵是 $H_{pq}^{-1}\bigl(\begin{smallmatrix}1/(2p)&1/(2q)\\1/(2q)&1/(2p)\end{smallmatrix}\bigr)$。同组有多个匹配甚至共用属性也允许，要求的是硬行指数倾斜这一联合配权。

**逐边余项。** 在 $E=Y-Y_*$ 坐标中，$E\mapsto h$ 及局部逆对同时反转某组的行列符号等变，因为均匀硬行的集合和分布不变。把 $u$ 所在的组整体反转。局部逆的非线性余项 $R_2(h)$ 的导数是 $O(\|h\|)$，而 $h$ 与翻转值的差只在涉及这一组的跨组块上非零，由 (4) 至多为 $O(1/a)$。两边相减，$(R_2)_{uv},(R_2)_{vu}=o(1/a)$，又 $\tilde a=O(a)$。因此在这两个位置只需把 (4) 左乘 $H_{pq}^{-1}$，得 (10)。

对单向 $Z_{uv}=\lambda,\ Z_{vu}=0$，若 $p<q$，$\tilde a/a\to0$，式 (10) 就是[不等宽响应](unequal-cross.md)式 (1)。反向首项在 $q=p^2$ 消失，不能由 (10) 推出反向量恒零。若 $p=q$，用两组的平均进度 $(a+\tilde a)/2$，两个位置的极限系数均为 $p\lambda/(p+1)$。两组各四位时，这一进度恰为 $\alpha=\operatorname{tr}G/8$，于是
$$
G_{uv}=\lambda+\frac{4\lambda}{5\alpha}+o(\alpha^{-1}),\qquad
G_{vu}=\frac{4\lambda}{5\alpha}+o(\alpha^{-1}).
$$
[定理 R](face.md)在等宽两组上还给出 $O(\alpha^{-2})$ 的连续流余项。X3 的单向倾斜取 $Z=\lambda E_{uv}+\log(1-\gamma_0^2)E_{vv}$、$\lambda=2\operatorname{artanh}\gamma_0$。原试点没有加入该倾斜。有限抽样可改变最优方向或协方差，不能据此式推算其误选数。


## 6　独立检查

[脚本](../checks-indep/q101_blocks.py)枚举 $(2,2,2)$ 和 $(1,2,3)$ 两种三组设计，用整数和有理数逐项核对全部 36 维协方差及其秩 33。对符号变量 $p,q$ 验证式 (10) 的矩阵乘法和两条退化条件。另验[边界选解和正定误选](selection.md)的代数。用非对称初值、多条边共享属性和不同组宽积分一次实际因子轨道，在 $s=14$ 时四条边中仍有一条的反向读数与首项预测不同号，说明此时还不能用首项判断有限时刻的符号。浮点积分仅作诊断，渐近符号来自解析证明。[完整输出](../checks-indep/out/q101_blocks.txt)在 `review/checks-indep` 中重算。

```sh
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -IB q101_blocks.py > out/q101_blocks.txt
```
