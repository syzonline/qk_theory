# Q101(c)　两组不等宽时的真实增长、反向分量与检索

**组宽改变了反向分量的符号，也改变了用最大间隔预测测试错误的方式。** 小组 $A$ 有 $p$ 位，大组 $B$ 有 $q$ 位，$1\le p<q$。联合流中，小组平均对角元 $a$ 以 $\log t$ 量级增长，大组平均对角元 $b$ 以 $(\log t)^{p/q}$ 量级增长。用训练间隔归一化后，整个大组都给出平局。保留第二个尺度可见，**所有单比特测试最终都严格选对**。在 X3 的单向倾斜下，反向项的 $1/a$ 系数正比于 $p^2-q$，临界时还要看初值。

[主报告](README.md) · [任意正权重、(I) 与多组推广](blocks.md) · [标量起点的入口](unequal-entry.md) · [系数和临界项的证明](unequal-cross.md) · [文献边界](../q105/unequal.md)

## 1　设定和主结论

取 $d=p+q$，$P_A,P_B$ 为两个坐标投影。比较矩阵 $X=\sigma(\sigma\odot m)^\top/2$，$\sigma\in\{\pm1\}^d$，掩码 $m$ 在每组至少翻一位。每组恰翻一位称为硬行，其余称为易行。**每条硬行必须出现**，易行可缺失，所有出现的行有固定正权重 $\pi_i$。训练的损失和梯度时钟为
$$
L_{\rm loss}=\sum_i\pi_i\log(1+e^{-m_i}),\qquad
m_i=\langle G,X_i\rangle,\quad w_i=\frac{\pi_i}{1+e^{m_i}},\qquad
\frac{ds}{dt}=\sum_i w_i,\qquad M=\frac{\sum_i w_i X_i}{\sum_i w_i}.
$$
撇号表示对 $s$ 求导。直接流 $G'=M$。联合流 $G=U^\top V$ 满足 $U'=VM^\top,\ V'=UM$。记
$$
\begin{gathered}
a=\operatorname{tr}(P_A G)/p,\quad b=\operatorname{tr}(P_B G)/q,\quad
D=aP_A+bP_B,\quad Y=G-D\in\mathcal W=\{P_A,P_B\}^\perp,\\
M_*=\frac{P_A}{2p}+\frac{P_B}{2q},\quad
r=(a+b)/2,\quad
\phi(Y)=\log\sum_{i\ {\rm hard}}\pi_i e^{-\langle Y,X_i\rangle},\qquad Y_*=\arg\min_{\mathcal W}\phi .
\end{gathered} \tag{1}
$$

**两尺度定理。**

1. 直接流允许任意有限初值。存在常数 $A_F,B_F$ 和 $c>0$ 使
   $$
   a=s/(2p)+A_F+O(e^{-cs}),\quad b=s/(2q)+B_F+O(e^{-cs}),\quad
   Y=Y_*+O(e^{-cs}).
   \tag{2}
   $$
2. 对联合流，若满足 (I)，则下式 (3) 对任意所述正权重成立，见[多组定理](blocks.md)。还有一条包含部分不满足 (I) 初值的证明。先取[入口定理](unequal-entry.md)的配对权重和标量初始 Gram 阵。特别包括若干互不相交的跨组配对及其余单点，在每对内同时改变两个查询符号、对每个单点单独改变符号均保持权重不变，且
   $$
   U_0^\top U_0=uI,\quad V_0^\top V_0=vI,\quad G_0=x_0 I,\quad
   u,v\ge0,\quad uv\ge x_0^2,\quad (u+v)/2+x_0>0 .
   $$
   对每个这样的起点与配权，在因子和同一支持上正权重的一个开邻域内，存在 $A_0,B_0,c>0$ 使
   $$
   \begin{aligned}
   a&=A_0e^{s/p}+O(1),& b&=B_0e^{s/q}+O(1),&
   b&=C a^{p/q}+O(1),\qquad C=B_0 A_0^{-p/q}>0,\\
   Y&=Y_*+O(1/b),&
   M&=M_*-\nabla_{\mathcal W}\phi(Y)+O(e^{-cb}).
   \end{aligned} \tag{3}
   $$
   在邻域中可以打破所有配对对称性。更一般地，只要在任一时刻满足 §3 的严格不等式，(3) 都成立。
3. 直接流 $r=\log t+O(1)$，联合流 $r=\log t+\log\log t+O(1)$。两者最小训练分差均为 $r+O(1)$。以此归一化，极限分别为
   $$
   F_*=\frac{2q}{d}P_A+\frac{2p}{d}P_B,\qquad N_*=2P_A.
   \tag{4}
   $$
   它们分别是单位训练间隔下唯一的 Frobenius 范数与核范数最优解。联合流最小单比特测试分差为 $b/2+O(1)$，直接流为 $\min(a,b)/2+O(1)$。

若硬行 $\pi_i\propto \exp\langle Z,X_i\rangle$，则 $Y_*=\Pi_{\mathcal W}Z$。例如 X3 的硬行相对权重为 $1+\gamma\sigma_i\sigma_j\mathbf1_{\{m_j=1\}}$，$i\in A,j\in B,|\gamma|<1$。取
$$
\lambda=2\operatorname{artanh}\gamma,\qquad
Z=\lambda E_{ij}+\log(1-\gamma^2)E_{jj}.
$$
由 (3) 和[跨组响应式 (1)、(3)–(4)](unequal-cross.md)，
$$
a(G_{ij}-\lambda,G_{ji})
\longrightarrow
\frac{2\lambda}{pq-1}\,(q^2-p,\ p^2-q) . \tag{5}
$$
对 $\lambda>0$，$q>p^2$ 时反向分量最终为负。$(2,4)$ 时从标量起点反向量为正、量级 $a^{-3/2}$，但在同一 $G_0=0$ 下任意小的因子扰动即可产生两种符号，量级 $a^{-5/4}$。这些结论都与晚期判对相容。$(3,5)$ 时 $1/a$ 首系数固定，初值可以影响趋近速度。令 $p=q$ 会失去下面的尺度分离，此时须用[等宽定理](matching.md)得到 $p\lambda/(p+1)$。

## 2　硬行几何与直接流

均匀硬行的均值恰为 $M_*$。在 $\mathcal W$ 上，其协方差的 AA、BB 组内迹零块分别为 $I/(4p),I/(4q)$，每对 $E_{ij},E_{ji}$ 的跨组块为
$$
H=\frac1{4pq}\begin{pmatrix}p&1\\1&q\end{pmatrix}.
$$
这是因为硬行在每组只选一列，给定列后行的相对符号相互正交。两个方向同时选中需要该对的两个列事件，概率 $1/(pq)$。不同无序对的相对符号正交。两个对角迹零块的均值都为零、选列独立。因此全协方差在该空间正定。由零均值和单位球紧性，存在 $\xi>0$ 使
$$
\min_{i\ {\rm hard}}\langle Y,X_i\rangle\le -\xi\|Y\|_F\qquad(Y\in\mathcal W).
\tag{6}
$$
$\phi$ 至少线性增长，在每个紧球上强凸，$Y_*$ 存在且唯一。指数倾斜时在 $\Pi_{\mathcal W}Z$ 处权重还原为均匀分布，投影梯度为零。

可行 $G$ 必有 $\langle M_*,G\rangle\ge1$，$F_*=M_*/\|M_*\|_F^2$ 可行，故给出唯一 Frobenius 最优解。$2pM_*$ 的算子范数为 1，给出核范数下界 $2p$，由 $N_*$ 达到。达到该值的矩阵在每一条硬行上都必须取等，由 (6) 得 $Y=0$。此时 $a+b=2$ 且 $p|a|+q|b|=2p$ 迫使 $a=2,b=0$。两个最优值及唯一性只依赖硬行支持。

两种时钟都走到无穷大，因为 $M$ 有界，有限 $s$ 内打分有界，$ds/dt$ 就有正下界。直接流的损失趋零。事实上每个 $m_i$ 由初始损失给出一致下界，故 $\sum_iw_i\ge c_0 L_{\rm loss}$，且 $\operatorname{tr}M\ge1$。于是 $dL_{\rm loss}/dt\le -c_0^2 L_{\rm loss}^2/d$。充分晚时所有 $m_i\ge0$，且 $a'\ge 1/(2p), b'\ge 1/(2q)$ 保证 $a,b>0$。记 $m_{\min}=\min_i m_i$，用一条最小行给分母下界并用 $x e^{-x}\le 1/e$，有
$$
\langle G,M\rangle\le m_{\min}+O(1)
  \le r-\xi\|Y\|_F+O(1),\qquad
\langle D,M\rangle\ge r .
$$
故 $(\|Y\|_F^2/2)'=\langle Y,M\rangle\le -\xi\|Y\|_F+O(1)$，$Y$ 有界。每条易行较最小硬行至少多出 $\min(a,b)/2-O(1)$。用 logistic 尾部代换，得 $M=M_*-\nabla_{\mathcal W}\phi(Y)+O(e^{-cs})$。分别取两组迹并积分得到 (2) 的前两项。在包含轨道和 $Y_*$ 的紧球上用强凸性对 $\|Y-Y_*\|_F$ 微分，缩小 $c$ 即得 (2) 的末项。

## 3　联合流如何稳定在两个不同的尺度上

以下论证不要求配对对称。记
$$
L=U^\top U,\quad K=V^\top V,\quad \Delta=UU^\top-VV^\top .
$$
联合流满足 $G'=LM+MK$，$\Delta$ 守恒。先取 $\Delta$ 有界、支持固定且正权重属于紧集的初值与配权族。令 $\Psi=\phi(Y)-\phi(Y_*)$。任取 $R>q/p$，存在 $\epsilon>0$ 足够小、$B$ 足够大，使
$$
\boxed{\quad b>B,\qquad 2b<a<b^R,\qquad \Psi<\epsilon b \quad} \tag{7}
$$
构成向前不变区域，并导致 (3)。

**预条件矩阵。** 区域内 $D\succ0$，有
$$
\|L-D\|_F+\|K-D\|_F\le C(1+\|Y\|_F) . \tag{8}
$$
例如令 $L_*=\sqrt{GG^\top}$，$L^2-L_*^2=U^\top\Delta U$。若 $(L-L_*)v=\mu v$，则
$|\mu|v^\top(L+L_*)v\le \|\Delta\|_{\rm op} v^\top L v$，故 $|\mu|\le\|\Delta\|_{\rm op}$，分母为零时 $\mu=0$。$K$ 同理。对实对称阵 $H_1,H_2$，在两个本征基之间逐项用 $||x|-|y||\le|x-y|$，平方求和得
$\||H_1|-|H_2|\|_F\le\|H_1-H_2\|_F$。分别用 $G,D$ 的对称扩张 $\left(\begin{smallmatrix}0&G\\G^\top&0\end{smallmatrix}\right)$ 等即得 (8)。

**区域内的方程。** 由 (6) 得 $\|Y\|_F\le C(1+\Psi)$，在 (7) 闭包中至多 $C(1+\epsilon b)$。取足够小的 $\epsilon$ 和充分大的 $B$ 后，所有硬行分差至少 $c a$，每条易行比最小硬行多出至少 $c b$。由于硬行上的 $\langle D,X_i\rangle=r$ 相同，
$$
M=M_*-\nabla_{\mathcal W}\phi(Y)+O(e^{-cb}).
$$
梯度的两个组迹均为零，且 $DP_A=aP_A, DP_B=bP_B$。把 $LM+MK$ 的两组迹和 $\mathcal W$ 分开，得到
$$
\begin{aligned}
 a'&=a/p+O(H_0),\qquad b'=b/q+O(H_0),\\
 Y'&=-D\nabla_{\mathcal W}\phi(Y)-\nabla_{\mathcal W}\phi(Y)D+O(H_0),\\
 H_0&=1+\|Y\|_F+a e^{-cb}.
\end{aligned} \tag{9}
$$
最后一项由 $a\le b^R$ 有界。所有常数可取为上述族的一致常数。

**边界与收敛。** 令 $\epsilon$ 继续减小、$B$ 增大，则 $(\log a)',(\log b)'$ 与 $1/p,1/q$ 的偏差任意小。因此 $b'>b/(2q)$，$(\log(a/b))'>0$、$(\log(a/b^R))'<0$。此外
$$
\Psi'\le -2b\|\nabla_{\mathcal W}\phi\|_F^2+C H_0\|\nabla_{\mathcal W}\phi\|_F .
$$
固定 $\eta>0$。在 $\Psi\ge\eta$ 时梯度有正下界，由凸性 $\Psi\le \|\nabla\phi\|_F\|Y-Y_*\|_F$ 与 (6) 得到。再缩小 $\epsilon$ 并增大 $B$ 使 $\epsilon B>\eta$，在 $\Psi\ge\eta$ 上有 $\Psi'\le-c_1 b$。故 (7) 的每个边界指向内部，轨道在有限时间内进入并留在 $\Psi\le\eta$。

在这个紧集上 $H_0=O(1)$，$\sqrt\Psi,\|Y-Y_*\|_F,\|\nabla_{\mathcal W}\phi\|_F$ 两两可比。对 $v=\sqrt\Psi$ 取上右导数得 $D^+v\le-c_2 b v+C$，在 $v=0$ 时由 (9) 及局部二次上界同样成立。因 $b'/b$ 有界，对 $bv$ 作比较得到 $bv=O(1)$。这证明 (3) 的残差。最后 $a'=a/p+O(1), b'=b/q+O(1)$，先积分对数导数的可积误差得到正的 $A_0,B_0$，再将加性误差从 $s$ 积到无穷得到 (3) 的 $O(1)$ 余量。

**有限时刻的入口。** 如 $u\ne v$，以 $\theta=(u-v)/2$ 将初始 $L,K$ 改为 $L-\theta I,K+\theta I$。这个平移保持 $G'=LM+MK$，$L',K'$ 也都只依赖 $G,M$。因此可在虚拟宽度 $2d$ 下取相同打分和共同初始 Gram 阵 $r_0 I,\ r_0=(u+v)/2\ge |x_0|$，实现完全相同的打分轨迹。见[平移恒等式](zero.md)。

[配对起点证明](unequal-entry.md)给出 $b\to\infty$、$a/b\to\infty$、$\log a/\log b\to q/p$ 和 $\|Y\|_F=o(b)$。$\phi$ 至多线性增长，故在某个有限 $s_0$ 已严格满足 (7)。$Y_*$ 随正权重连续，由有限时间连续依赖性得同一 $s_0$ 对某个开邻域也适用。缩小到紧邻域可得共同的 $\Delta$ 界、进入 $\Psi\le\eta$ 的共同时间上界，以及 (3) 一致的余项界和正的指数增长系数下界。对数导数的尾积分也一致收敛，故 $A_0,B_0$ 连续。这给出[跨组响应证明 §5](unequal-cross.md)使用的初值一致性。

## 4　物理时间、测试与配权

记 $Z_h=\exp\phi(Y_*)$。两种流上 $ds/dt=Z_h e^{-r}(1+o(1))$，$r$ 最终严格增加。直接流 $r'=(1/p+1/q)/4+o(1)$，故 $e^r/t\to Z_h(1/p+1/q)/4$。联合流 $r'=(r/p)(1+o(1))$，故 $e^r/(tr)\to Z_h/p$，由此得 §1 的时间尺度。每个单比特列的分差为 $a/2$ 或 $b/2$ 加上一致有界量。尽管 $N_*$ 对 B 组上的每个测试都给零，实际轨道以发散的余量判对。这与[等宽、只激活一组的因子起点](rank-endpoint.md)在最优端点仍会误选的结论有不同的适用条件。

**可把低阶统计量控制也保留。** 若 $p\ge3$，将[等宽构造式 (6)](matching.md)中的 $m_A$ 保持 $p$ 位，B 组相邻点改为在 $q$ 位上循环，归一化分母改为 $2^{p+q}(2^p-1)(2^q-1)$。原证明中的补集配对只涉及 A 组，B 单点与相邻点对不重合且各键对应掩码互不重复。因此两边的边缘、三阶以内联合矩和 $\mathbb E[X\mid\sigma]$ 仍保持。每个查询属性、键属性至多各用一次时，硬层是配对指数倾斜，(3) 与 (5) 同时适用于每条边。特别可取 $p=3,q=10$ 使正向匹配诱发负向反向分量，同时保持这些低阶统计量。X3 原有的 hardtilt 本身不要求这种额外控制。

## 5　D201　旧读数的修正与独立检查

[旧脚本 exp_unequal_long](../checks-indep/indep_flows.py#L343) 记 $\alpha=\operatorname{tr}G/d$、字段 `b` 为 $\beta=(pa-qb)/(pa+qb)$。输出 `mean_diag_A` 和 `mean_diag_B` 时用了等宽换算 $\alpha(1\pm\beta)$。不等宽时应取
$$
a=\frac{d\alpha(1+\beta)}{2p},\qquad b=\frac{d\alpha(1-\beta)}{2q}.
$$
字段 `one_minus_b_times_alpha` 本身等于其名称所示的量，解释为 B 组平均对角元时也需乘 $d/(2q)$。修正不影响原始的 $\alpha,\beta$、跨组元素、最小测试分差及等宽实验。比如直接流 $\beta\to0$ 表示两组总迹接近相等，按每位算 $a/b\to q/p$。

| $(p,q)$ | 流 | $\alpha$ | $a$ | $b$ | $\alpha G_{ji}$ | 该反向读数的极限 |
|---|---|---:|---:|---:|---:|---:|
| 3,5 | 直接 | 640 | 852.179 | 512.692 | 约 0 | 0 |
| 3,5 | 联合 | 640 | 1507.430 | 119.542 | 0.104760 | 0.086885 |
| 3,5 | 联合 | 10240 | 26201.494 | 663.104 | 0.092691 | 0.086885 |
| 2,4 | 联合 | 640 | 1798.877 | 60.561 | 0.007260 | 0 |
| 2,4 | 联合 | 10240 | 30223.494 | 248.253 | 0.001882 | 0 |
| 2,6 | 联合 | 640 | 2484.082 | 25.306 | −0.035924 | −0.036860 |
| 2,6 | 联合 | 10240 | 40767.009 | 64.330 | −0.036632 | −0.036860 |

取 $\gamma=0.2$、起始 $[U_0\ V_0]=I_{2d}$，其他易行均匀。在 `review/checks-indep` 执行 `python -IB q101_unequal.py > out/q101_unequal.txt`。[独立脚本](../checks-indep/q101_unequal.py)先从[原档案](../checks-indep/out/unequal_long.jsonl)换算。另按所选两位的翻转、相对符号和其余位置的翻转数分组。以 $\log(1+\alpha)$ 为时钟，独立积分打分矩阵的六个坐标，包括一对上的 $2\times 2$ 块和其他位置的两组共同对角元。规范起点有 $L=\sqrt{I+GG^\top},K=\sqrt{I+G^\top G}$，故无需积分因子。两种算法在全部 30 个原记录点上，对两个组均值、两个缩放交叉项及最小测试分差均在绝对加相对容差 $2\cdot10^{-7}$ 内相符。

[复核输出](../checks-indep/out/q101_unequal.txt)还以有理数检查跨组协方差方程及临界项。在 $(2,4)$ 上，反向读数与[临界式 (4)](unequal-cross.md)首个非零项的比从 0.8633 上升至 0.9635。数值用作独立对照，极限和符号由解析证明给出。
