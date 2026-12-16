# Q101　从硬行分离到单比特严格误选

**每个查询抽 1 至 7 个负键时，组宽增加后，两种范数的所有最优解都以高概率出现严格误选，但误选占全部测试项的比例趋于零。** 对同一批解，最优值的相对降幅与平均单比特分差相对总体解的绝对偏移都为 $\Theta_k(1/\sqrt{\log p})$，见 §3–4。这里的渐近结论使用全部查询。[八位试点](risk.md)与[临界档 $k=8$](critical.md)分别讨论。

与[恢复阈值](groups.md)相同，两组各 $p$ 位，使用所有 $Q=4^p$ 个查询。每个查询在 $M=(2^p-1)^2$ 个合法掩码中独立均匀无放回抽 $k$ 个，$k$ 是固定正整数。记
$$
X_{s,m}=s(s\odot\mathbf1_m)^\top,\qquad
r_j(G,s)=s_j s^\top G_j,\qquad
e_j(G)=\Pr_{s\sim\mathrm{Unif}\{\pm1\}^{2p}}[r_j(G,s)<0].
$$
约束是 $\langle X_{s,m},G\rangle=\sum_{j\in m} r_j(G,s)\ge2$。硬行恰为 $|m|=2$ 的行。$e_j$ 衡量单独翻转第 $j$ 位时严格误选的比例，平局不计入。$G_j$ 表示第 $j$ 列。

## 1　从硬行到所有训练约束和测试错误

**转移定理。** 在[独立硬行模型](width-lower.md)中，各跨组边独立出现 $\mathrm{Pois}(\lambda)$ 次，每次的查询独立均匀，$\lambda=k+O_k(2^{-p})$。假设对某个常数 $C$，以趋于 1 的概率存在矩阵 $D$ 满足
$$
\boxed{\qquad D_{jj}=0,\qquad \|D\|_{\mathrm{op}}\le C,\qquad
\langle X_{s,m},D\rangle\ge2\quad\text{对全部抽中硬行成立。}\qquad} \tag{1}
$$
则在原来的无放回抽样下，存在常数 $c,A>0$，以趋于 1 的概率同时有以下两条结论。

1. Frobenius 范数和核范数的最优值分别不超过 $(1-c/\sqrt{\log p})\sqrt{2p}$ 和 $(1-c/\sqrt{\log p})\,2p$。
2. **每种范数的每个最优解** $G$ 至少有 $c p/\sqrt{\log p}$ 列满足 $e_j(G)\ge p^{-A}$。特别地，存在严格误选的概率趋于 1，全部 $2pQ$ 项的平均误选率也有多项式下界。

**适用范围。** [两列联合分离](separate.md)对所有固定整数 $1\le k\le7$ 都证明了 (1)，故以上结论在这些档位成立。第 2 节还给出 $1\le k\le3$ 时的逐列构造。

证明先给出两个目标都能省下的代价。随后证明若绝大多数列几乎不犯错，单靠硬行就必须付出更高的代价。整个论证只要求存在 (1) 的一个见证，允许它随硬行变化。

### 1.1　非硬行留下多少余量

先说明两种抽样的硬行分布相差 $o(1)$。[单向耦合](width-lower.md)中，Poisson 多重样本包含原硬行，均值参数为
$\lambda_+=-Q\log(1-k/(M-p^2+1))$。多出的总行数期望为
$$
p^2(\lambda_+-Qk/M)=O_k(p^4/4^p)=o(1).
$$
故以趋于 1 的概率两份硬行完全相同。若 (1) 使用另一 $\lambda=k+O_k(2^{-p})$，还可用独立 Poisson 增量耦合，期望差异至多 $p^2|\lambda-\lambda_+|=o(1)$。

在原样本中只依硬行选取一个满足 (1) 的 $D$。对每份有限硬行记录预选即可。给定全部硬行，任一查询的任一非硬掩码被抽到的条件概率至多 $k/(M-p^2)$。固定 $m$，记 $h=|m|\ge3$。为计数，暂令 $s$ 为新的均匀符号。给定 $m$ 内的符号，
$$
\langle X_{s,m},D\rangle
=s_m^\top D_{m,m}s_m+s_{m^c}^\top D_{m^c,m}s_m .
$$
第一项绝对值至多 $Ch$，第二项是系数平方和至多 $C^2 h$ 的独立符号和。取充分大的常数 $B$，分差低于 $-B h\sqrt{\log p}$ 的查询比例至多 $p^{-4h}$。故条件于已固定的硬行，抽中任一这样的非硬行的概率至多
$$
\frac{Qk}{M-p^2}\sum_{h=3}^{2p}\binom{2p}{h}p^{-4h}=o(1).
$$
这里用全部查询逐个计数，没有假设非硬行的查询额外独立。

置
$$
\varepsilon=\frac{1}{4(1+B)\sqrt{\log p}},\qquad
G_*=(1-\varepsilon)I+\varepsilon D .
$$
硬行由 (1) 可行。非硬行的分差至少 $h(1-\varepsilon-\varepsilon B\sqrt{\log p})\ge3h/4>2$。又因对角正交，
$$
\frac{\|G_*\|_F^2}{2p}\le(1-\varepsilon)^2+C^2\varepsilon^2\le1-\varepsilon,\qquad
\frac{\|G_*\|_*}{2p}\le \frac{\|G_*\|_F}{\sqrt{2p}}\le1-\varepsilon/2.
$$
这给出第一条结论。以下两个目标都用相对降幅 $\varepsilon/2$。

### 1.2　单列很少误选时的必要条件

令 $x$ 为列 $G_j$ 去掉对角后的向量，$a=G_{jj}$。单比特分差分布为 $a+\langle\xi,x\rangle$，其中 $\xi$ 各坐标独立均匀取 $\pm1$。令 $r\ge12$ 为不超过 $2p-1$ 的整数，$x^{(1)}$ 保留绝对值最大的 $r$ 个坐标，$x^{(2)}=x-x^{(1)}$。存在绝对常数 $c_0,C_0>0$ 使
$$
e_j(G)<e^{-C_0 r}
\quad\Longrightarrow\quad
a\ge c_0\big(\|x^{(1)}\|_1+\sqrt r\|x^{(2)}\|_2\big). \tag{2}
$$

**证明。** 以至少 $2^{-r}$ 的概率，最大的 $r$ 个坐标在符号和中的贡献等于 $L=\|x^{(1)}\|_1$。设 $v=\|x^{(2)}\|_2$。若 $L\ge\sqrt r v$，再要求尾部和非负即可。否则尾部每个坐标绝对值至多 $L/r<v/\sqrt r$。按顺序每次累积到平方和至少 $v^2/(2r)$ 就切出一块，每块平方和至多 $3v^2/(2r)$，可以切出 $\lfloor r/3\rfloor$ 块。每块的符号和以至少 $3/32$ 的概率达到其标准差的一半，这是对平方用 Paley–Zygmund 不等式、四阶矩至多方差平方的 3 倍并利用对称性得到的。要求这些事件同时发生且剩余和非负，其概率至少为 $(3/32)^{\lfloor r/3\rfloor}/2$。以上两种情形都使总和以至少 $e^{-C_0r}$ 的概率达到 $c_0(L+\sqrt r v)$。再用符号对称性取反即可，严格误选的定义允许 (2) 右边取等。

### 1.3　少量坏列不能解释目标下降

设 $\eta=1/\sqrt{\log p}$，取常数 $R$ 充分大、$\alpha>0$ 充分小，置
$$
r=\lceil R\log p\rceil,\qquad b=\lfloor\alpha\eta p\rfloor.
$$
以下高概率事件只涉及硬行，可在独立硬行模型中证明后按 §1.1 转移。

- 总数 $n=kp^2+O_k(p^{5/3})$，每列的度数 $n_j=kp+O_k(p^{2/3})$。任意 $2b$ 个顶点内部的边数至多 $K b^2$，其中 $K$ 只依赖 $k$。前两项用 Poisson 上下尾。最后一项对固定集合的均值至多 $(k+1)b^2$，取足够大的 $K$ 后失败概率为 $e^{-\Omega_k(b^2)}$，可对至多 $2^{2p}$ 个集合取并集。
- 记 $A_j$ 为第 $j$ 列关联行中非对角符号组成的 $n_j\times (2p-1)$ 阵。所有列同时有 $\|A_j\|_{\rm op}\le K\sqrt p$、$\|A_j^\top\mathbf1\|_\infty\le K\sqrt{p\log p}$。给定边序列，每个固定 $A_j$ 均为独立符号阵。第一项用两个单位球的 $1/4$ 网和固定双线性形式的符号指数矩，第二项逐坐标估计。两项对所有列取并集，必要时增大 $K$。

若 $e_j(G)\ge e^{-C_0r}$ 的列不超过 $b$ 个，将它们纳入大小为 $b$ 的集合 $U$。只要外面有顶点与 $U$ 相连的边数超过 $K b$，就把它加入 $U$。该过程在 $|U|<2b$ 时停止，否则最后的 $2b$ 个顶点内部已有超过 $K b^2$ 条边。删去所有接触 $U$ 的硬行，共删去 $O_k(pb)$ 行。保留的每列至多损失 $Kb$ 行。此处理允许 $U$ 和 $G$ 都依赖数据。

对保留的列，用 $z_j$ 标记其关联行中仍保留的那些行。则
$$
\|A_j^\top z_j\|_\infty\le K\sqrt{p\log p}+Kb,\qquad
\|A_j^\top z_j\|_2\le\|A_j\|_{\rm op}\sqrt{n_j}=O_k(p).
$$
由 (2)，该列对保留硬行的总分差贡献至多
$$
n_j a+(K\sqrt{p\log p}+Kb)\|x^{(1)}\|_1+O_k(p)\|x^{(2)}\|_2
\le kp\left[1+O_k\left(\sqrt{\log p/p}+p^{-1/3}+b/p+1/\sqrt r\right)\right]a .
$$
这里 $a\ge0$。求和后，全部保留硬行的分差均至少为 2，故
$$
\sum_{j\notin U}G_{jj}
\ge 2p\left[1-O_k\big((\alpha+R^{-1/2})\eta\big)-o_k(\eta)\right]. \tag{3}
$$
另一边，该和至多为 $\|G\|_*$，也至多为 $\sqrt{2p}\|G\|_F$，分别用坐标投影的算子范数和 Frobenius 范数配对。先选 $R$ 大、$\alpha$ 小，使 (3) 所损失的比例严格小于 $\varepsilon/2$。对任一最优解，这都与 §1.1 矛盾。故至少 $b+1$ 列的误选比例达到 $e^{-C_0r}\ge p^{-A}$，证明第二条。

## 2　每列分别构造，覆盖 $1\le k\le3$

**结论。** 当 $1\le k\le3$ 时，可以让每条硬行两个端点在 $D$ 上各贡献至少 1，并同时满足 (1) 的算子范数界。因而转移定理的两条结论成立。这里把每条硬行拆成两个单列约束，舍弃了端点间互相补偿的可能性。

### 2.1　带逐坐标上界的符号分离

令 $d=2p-1$，固定 $0<k_+<4$。$A$ 是 $N\times d$ 独立均匀符号阵，$1\le N\le k_+p$。设
$$
a=9/20,\qquad Y=\{y:\|y\|_2\le1,\ \|y\|_\infty\le p^{-a}\}.
$$
我们证明存在 $c>0$，使除 $e^{-\Omega(p)}$ 的概率外，
$$
\min_{u\ge0,\ \|u\|=1}\max_{y\in Y}u^\top A y\ge c\sqrt p. \tag{4}
$$
将 $u$ 换成概率单纯形中的任意向量，其范数至少为 $1/\sqrt N$。线性极小极大定理给出某个 $y\in Y$ 使 $Ay\ge(c/\sqrt{k_+})\mathbf1$。等价地，也可将紧凸集 $A Y$ 与 $(c/\sqrt{k_+})\mathbf1+\mathbb R_+^N$ 分离来证明，两者若不交，严格分离向量必能归一化为概率向量。因此有可行向量
$$
A x\ge\mathbf1,\qquad \|x\|_2\le C_1,\qquad \|x\|_\infty\le C_1p^{-a}. \tag{5}
$$

**极小极大的期望。** 固定一个坐标集 $S\subseteq[N]$，$|S|\le p^{2a}$。考虑非空的紧集
$$
U_S=\{u\ge0:\|u\|=1,\ \max_{i\notin S}u_i\le p^{-a}\}.
$$
若 $S$ 是全集，最后一个条件自动满足。所有这些集合覆盖非负单位球面。固定小常数 $\zeta>0$，加入二次项，记
$$
F_S(A)=\min_{u\in U_S}\max_{y\in Y}
\big[u^\top A y-\zeta\sqrt p\,\|y\|^2\big].
$$
先固定 $A_S$ 的各行，仅把 $A_{S^c}$ 换成独立标准高斯阵。由[三阶替换估计](column.md)式 (4)，此操作改变期望至多 $o(\sqrt p)$，一致于 $S$。具体地，两侧取半径 $p^{-3}$ 的欧氏网，网点在各自集合内。对数网格数为 $O(p\log p)$，替换前后矩阵的 Frobenius 范数期望为 $O(p)$，故离散误差可忽略。取光滑化参数 $\sqrt p\log^2 p$。每个被替换随机数的系数 $u_i y_j$ 至多 $p^{-2a}$，故总误差为
$$
O\left(\frac{\sqrt p}{\log p}+p^{3-6a}\log^4 p\right)=o(\sqrt p).
$$

写 $u=(x,w)$，依次对应 $S,S^c$。对高斯块使用[带偏移的高斯比较](column.md)式 (5)。给原过程补一项 $z\|w\|\|y\|$，其中 $z$ 为独立标准正态，代价至多 $\mathbb E|z|$。对应辅助过程为
$$
y^\top(A_S^\top x+\|w\|h)+\|y\|g^\top w-\zeta\sqrt p\,\|y\|^2,
$$
其中 $h\in\mathbb R^d$、$g\in\mathbb R^{N-|S|}$ 为独立标准高斯向量，独立于 $A_S$。增广过程减辅助过程的协方差差值等于
$(\|w\|\|w'\|-\langle w,w'\rangle)(\|y\|\|y'\|-\langle y,y'\rangle)$，
非负且同一个 $u$ 时为零，所以原极小极大期望不低于辅助期望减去上述代价。第二项一致地至少为 $-\|g_-\|$，其期望损失至多 $\sqrt{N/2}$。

对第一项，置 $V=[A_S^\top\ h]$。以趋于 1 的概率，对全部单位向量 $v\in\mathbb R^{|S|+1}$，
$$
\max_{y\in Y}y^\top Vv\ge(1-o(1))\sqrt d.
$$
证明时将 $Vv$ 各坐标截到 $[-p^{1/40},p^{1/40}]$，记所得向量为 $z_v$。对固定 $v$，截断前各坐标独立、均值零、方差 1，且有统一的次高斯上界。因此截断后平方的期望为 $1-o(1)$，偏离均值的指数矩在零点附近统一由 $e^{Ct^2}$ 控制。后者可将指数展开到一次，余项用截断前坐标平方的指数矩估计。对每个固定 $\eta>0$，$\|z_v\|^2<(1-\eta)d$ 的概率至多 $e^{-c_\eta p}$。在半径 $p^{-3}$ 的网上取并集，网的对数大小为 $O(p^{2a}\log p)=o(p)$。截断为 1-Lipschitz 且以趋于 1 的概率 $\|V\|_F\le p^2$，故结论延至整个球面。取 $y=z_v/\|z_v\|$，其最大坐标绝对值为 $O(p^{-1/2+1/40})\le p^{-a}$，且内积至少为 $\|z_v\|$，证得所需下界。这里的 $o(1)$ 可理解为任意固定误差，随后令误差趋零。

取 $v=(x,\|w\|)$，注意第一项的最大值总非负。合并得
$$
\mathbb E F_S(A)\ge
\big[\sqrt2-\sqrt{k_+/2}-\zeta-o(1)\big]\sqrt p. \tag{6}
$$
常数 $4$ 正是方括号在 $\zeta\downarrow0$ 时变号的位置。

### 2.2　覆盖所有大坐标集合所需的下尾界

加入二次项的目的是控制单个符号翻转对最优值的影响。记 $A^{ij}$ 为翻转位置 $(i,j)$ 后的阵，固定 $A$ 的极小点 $u$ 和对应极大点 $y$。在翻转后的问题里沿用 $u$。原内层目标在 $y'$ 处比在 $y$ 处至少低 $\zeta\sqrt p\|y'-y\|^2$，由二次项与凸集上的极大点一阶条件得到。故
$$
[F_S(A^{ij})-F_S(A)]_+
\le2|u_i y_j|+\sup_{t\ge0}(2|u_i|t-\zeta\sqrt p\,t^2)
=2|u_i y_j|+\frac{u_i^2}{\zeta\sqrt p}.
$$
所有位置右侧的平方和至多 $8+2d/(\zeta^2p)\le8+4/\zeta^2$。

**所用的单侧集中不等式。** 对独立均匀符号的任意函数 $F$，若每份样本都有 $\sum_i(F^{(i)}-F)_+^2\le v$，其中上标表示翻转一个符号，则
$$
\Pr(F\le\mathbb EF-t)\le e^{-t^2/(2v)}.
$$
为证此式，写 $Z=e^{-\lambda F}$、$\lambda>0$，定义 $\mathrm{Ent}(Z)=\mathbb E Z\log Z-\mathbb E Z\log\mathbb E Z$。有
$\mathrm{Ent}(Z)\le\sum_i\mathbb E\mathrm{Ent}_i(Z)$，其中 $\mathrm{Ent}_i$ 只平均第 $i$ 个符号。此式由逐坐标恒等式 $\mathrm{Ent}(Z)=\mathbb E\mathrm{Ent}_i(Z)+\mathrm{Ent}(\mathbb E_iZ)$ 归纳得到，因为其余坐标的熵对输入凸，可用 Jensen 不等式。凸性可由 $(x,y)\mapsto x\log(x/y)-x+y$ 的联合凸性看出。

固定其他符号，设 $F$ 两值为 $f\le f'$，则由 $\log\mathbb E_iZ\ge\mathbb E_i\log Z$，
$$
\mathrm{Ent}_i(Z)\le
\tfrac14(e^{-\lambda f}-e^{-\lambda f'})\lambda(f'-f)
\le\tfrac{\lambda^2}2\mathbb E_i[Z(F^{(i)}-F)_+^2].
$$
令 $\psi(\lambda)=\log\mathbb E e^{-\lambda F}$，得 $\lambda\psi'-\psi\le v\lambda^2/2$。对 $(\psi/\lambda)'$ 积分并优化指数矩即得所述下尾。

在 (6) 取 $0<\zeta<(\sqrt2-\sqrt{k_+/2})/2$。每个非空 $U_S$ 下的失败概率至多 $e^{-\Omega(p)}$，而所有 $S$ 的个数为 $\exp(O(p^{2a}\log p))$。最后在极大值中去掉非正二次项，得到 (4)。

### 2.3　把可行列拼成有界算子

取 $k<k_+<4$。以趋于 1 的概率，所有列度数都在 $[1,k_+p]$ 内。此后给定满足该条件的全部硬边标号，每列 $A_j$ 都可使用 (5)。为保留独立性，对每列取 (5) 中欧氏范数最小的向量，补上对角位置的零，记为 $D_j$。若该列无解则置零。可行集紧凸，有解时最小范数向量唯一。对 $2p$ 列取并集，所有硬行两个端点都贡献至少 1 的概率趋于 1。下文不条件化于成功事件。

同一组的列使用互不相交的行，给定边标号后独立。任一列在非对角位置的分布对任意位置置换、任意符号翻转都不变。因为 $A_j$ 的列具有这些对称性，最小范数的选择也保留这些对称性。由此对 $l\ne j$，
$$
|D_{lj}|\le C_1p^{-a},\qquad
\mathbb E D_{lj}^2\le C_1^2/(2p-1).
$$
对一组中的每一行使用独立有界变量的 Hoeffding 界，其平方和超过充分大常数的概率为 $e^{-\Omega(p^{4a-1})}$。故各行、各列的平方和均以高概率一致有界。

最后分别处理两组，记其中一组的列阵为 $D_0$。给定该组各元的绝对值，非零元的符号相互独立且均匀。对对称阵
$$
\begin{pmatrix}0&D_0\\D_0^\top&0\end{pmatrix}
$$
使用 [Bandeira 与 van Handel，推论 3.12](https://arxiv.org/pdf/1408.6185#page=20)。它的上三角各元独立且对称，条件方差的行和一致有界，各元绝对值上界为 $C_1p^{-a}$。故 $\|D_0\|_{\rm op}$ 超过某固定常数的条件概率至多 $3p\exp(-c p^{2a})$。对两组取并集，再拼接两组列，得到 (1) 的算子范数界。两组之间不需要相互独立。

## 3　最优值降幅的匹配上界

记 $v_F,v_N$ 为原训练约束下 Frobenius 范数与核范数的最小值。对每个固定整数 $1\le k\le7$，存在只依赖 $k$ 的 $0<c<C<\infty$，以趋于 1 的概率同时有
$$
\boxed{\qquad
\frac{c}{\sqrt{\log p}}
\le 1-\frac{v_F}{\sqrt{2p}}
\le 1-\frac{v_N}{2p}
\le \frac{C}{\sqrt{\log p}}.
\qquad} \tag{7}
$$
中间的不等式来自 $\|G\|_*\le\sqrt{2p}\|G\|_F$，左侧由 (1) 及[联合分离](separate.md)给出。若 $F$ 的目标写成 $\|G\|_F^2/2$，相对降幅为 $1-v_F^2/(2p)$，仍是同一量级。

为证最右侧，取任一核范数最优解 $G$。有 $\sum_j |G_{jj}|\le v_N$，因为可与对角符号阵配对。由左侧下界，这个对角绝对值和至多 $2p(1-c/\sqrt{\log p})$。所以[三位翻转给出的平均误选上界](width-upper.md)同时适用于这些解，得到
$$
\frac1{2p}\sum_j e_j(G)\le C_k\frac{\log p}{p}.
$$
在 §1.3 取 $r=\lceil(\log p)/(2C_0)\rceil$，$b=\lfloor p/\sqrt{\log p}\rfloor$。此时误选比例达到 $e^{-C_0r}$ 的列数至多 $O_k(\sqrt p\log p)=o(b)$，故可用 (3)。该式的推导对任何固定 $R,\alpha>0$ 都成立，只有用它导出误选下界时才需要 $R$ 大、$\alpha$ 小。于是
$$
v_N\ge\sum_{j\notin U}G_{jj}\ge2p\left(1-\frac{C}{\sqrt{\log p}}\right),
$$
完成 (7) 的证明。这里两个方向各用了一次非硬行。构造可行解时要避免它们的最坏分差，反向界则利用三位翻转约束排除平均误选率过高的解。

## 4　预测分差离总体解还有多远

在同样的 $1\le k\le7$ 下，最优值和**平均单比特分差**以同一速度趋于总体水平。对矩阵集合 $\mathcal S$ 定义
$$
d_{\rm test}(G,\mathcal S)
=\inf_{H\in\mathcal S}\frac1{2p}\sum_j\mathbb E_s
|r_j(G,s)-r_j(H,s)|.
$$
使用均匀查询和本文的双倍分差约定。令 $T=\operatorname{diag}(I_p,-I_p)$、$\mathcal L=\{I+bT:|b|\le1\}$。以趋于 1 的概率，以下界对全部最优解同时成立，隐含的上下界常数只依赖于 $k$，
$$
\boxed{\quad
d_{\rm test}(G_F,\{I\})=\Theta_k((\log p)^{-1/2}),\qquad
d_{\rm test}(G_N,\mathcal L)=\Theta_k((\log p)^{-1/2}).
\quad} \tag{8}
$$
单列分差的二阶矩等于该列欧氏范数的平方，四阶矩至多为二阶矩平方的 3 倍。故令 $L(U)=\sum_j\|U_j\|_2$，把 $d_{\rm test}$ 中的平均替换为 $L(G-H)/(2p)$，结论也成立。式 (8) 衡量分差大小的偏移，严格误选还取决于分差是否跨过零点。

**下界。** 每个 $H\in\mathcal L$ 都有迹 $2p$。由 (7)，两种最优解都满足 $\operatorname{tr}G\le2p(1-c\eta)$，其中 $\eta=(\log p)^{-1/2}$。平均绝对偏移至少为平均有符号偏移的绝对值，即至少 $c\eta$。

### 4.1　控制少数误选较多的列

沿用 §3 的 $r,b$，把其中误选比例达到 $e^{-C_0r}$ 的列称为例外列，集合记作 $J$。对两种范数的最优解都有 $\sum_j|G_{jj}|\le2p$ 以及
$$
|J|=O_k(\sqrt p\log p),\qquad
\sum_{j\in J}|G_{jj}|=O_k(p\eta).
$$
前者同 §3，后者由 (3) 的 $U\supseteq J$ 得到。对 $j\notin J$，式 (2) 给出 $\|G_j\|_2\le C G_{jj}$，故这些列的欧氏范数和为 $O(p)$。

为控制例外列，还需要如下估计，以趋于 1 的概率，
$$
\|G_i\|_2\le C_k(1+|G_{ii}|)\quad\text{对所有列同时成立。} \tag{9}
$$
对固定 $i$，只看翻转 $i$ 及另组两位的三位掩码。可在 §1.1 的耦合中同时包含所有二位、三位掩码。其总数 $P=O(p^3)$，把耦合公式中的 $p^2$ 个指定掩码改为 $P$ 个，多出的期望行数为 $O_k(P^2/4^p)=o(1)$。因此可假定这些掩码的计数独立服从参数 $k+o(1)$ 的 Poisson 分布，给定掩码后各行查询独立均匀。

每个 $i$ 有 $\Theta_k(p^2)$ 条上述行，记作 $E_i$。每个另组的 $j$ 在其中出现 $O_k(p)$ 次。由 Poisson 尾界，上述估计同时成立的概率趋于 1。还可要求下列估计同时成立，$s_e$ 为该行的查询，
$$
\begin{aligned}
\sum_{e\in E_i}(-r_i(G,s_e))_+
&\ge p^2\big(c_k\|G_i\|_2-C_k|G_{ii}|\big),\\
\sum_{e\in E_i}r_i(G,s_e)^2&\le C_k p^2\|G_i\|_2^2,\\
\sum_{e\in E_i:\ j\in e}|r_j(G,s_e)|&\le C_k p\|G_j\|_2
\qquad(j\text{ 在另组}).
\end{aligned} \tag{10}
$$
这里 $j\in e$ 表示第 $e$ 行翻转了 $j$。后两项由符号阵算子范数界和 Cauchy 不等式得到，对角位置是常数列，单独加入即可。第一项先令对角元为零，在其余坐标上取任一单位向量。均匀符号和的负部至少以 $3/32$ 的概率超过或等于 $1/2$，由 §1.2 的四阶矩论证可知。故对固定方向失败概率至多为 $e^{-\Omega_k(p^2)}$。取充分小的常数半径的球面网，网点至多 $e^{O_k(p)}$ 个，用第二项延到整个球面。最后恢复对角元，负部每项最多减少 $|G_{ii}|$。以上论证只要求各个固定 $i$ 或 $i,j$ 的设计内独立，再取并集。

从 $E_i$ 删掉另两位中有例外列的行，至多删去 $O_k(p|J|)$ 条。由 (10) 第二项，它们对第一项左边的贡献至多 $o(p^2)\|G_i\|_2$。剩下每行的可行性要求 $(-r_i)_+$ 不超过另两列分差的绝对值和。由第三项，剩余总贡献至多
$C_k p\sum_{j\notin J}\|G_j\|=O_k(p^2)$。结合第一项即得 (9)。因此
$$
\sum_{i\in J}\|G_i\|_2=O_k(p\eta). \tag{11}
$$

### 4.2　从抽到的硬行回到总体分差

把例外列置零，其余列只保留对角元及绝对值最大的 $r$ 个非对角元，得到 $P_G$。由 (2)、(11)，
$$
L(G-P_G)=O_k(p\eta),\qquad L(G)=O_k(p).
$$
记 $n$ 为硬行总数。对任意矩阵 $U$，由 §1.3 的关联符号阵算子范数界，
$$
\frac1n\sum_{e=1}^n|\langle X_e,U\rangle|\le C_k L(U)/p.
$$
另一方面，$P_G$ 每列至多 $r+1$ 个非零坐标，故 §1.3 的度数及符号和逐坐标界给出
$$
\frac1n\sum_e \langle X_e,P_G\rangle
=\frac{\operatorname{tr}P_G}{p}
+O_k(p^{-1/3}+\sqrt{r\log p/p})\le2+o(\eta).
$$
由于 $\langle X_e,G\rangle\ge2$，先把 $P_G$ 换回 $G$，再把非负分差余量写成绝对值，最后换回 $P_G$。这说明
$$
\frac1n\sum_e |\langle X_e,P_G-I\rangle|=O_k(\eta). \tag{12}
$$

还需把 (12) 从样本推广到总体，允许稀疏矩阵在抽样后才选定。在耦合的 Poisson 模型中，给定总数 $n=\Theta_k(p^2)$，硬行是独立均匀样本。令 $\mathcal C$ 为所有 $L(U)\le C_kp$、每列至多 $r+1$ 个非零坐标的矩阵组成的集合，常数取到足以包含 $P_G-I$。对新的均匀硬行 $X$，有
$$
\mathbb E\sup_{U\in\mathcal C}
\left|\frac1n\sum_e|\langle X_e,U\rangle|-\mathbb E_X|\langle X,U\rangle|\right|
\le \frac4n\mathbb E\sup_{U\in\mathcal C}
\left\langle\sum_e\epsilon_e X_e,U\right\rangle
=O_k\left(\sqrt{r\log p/p}\right). \tag{13}
$$
其中 $\epsilon_e$ 为独立公平符号。为证第一步，用独立副本的平均代替内层期望。交换每对原行和副本可引入 $\epsilon_e$，再用三角不等式消去副本，损失因子 2。上确界外的绝对值可再以因子 2 消去，因为 $0\in\mathcal C$ 且符号对称。逐项消去内层绝对值时，固定其余项之和为 $f(U)$、当前项为 $x(U)$。两个上确界 $\sup(f+|x|)+\sup(f-|x|)$ 之和不超过 $\sup(f+x)+\sup(f-x)$，取前者的两个极大点并用 $|x_1|-|x_2|\le|x_1-x_2|$ 即得。最后，符号矩阵和中每个坐标是 $n$ 个中心化、绝对值至多 1、方差至多 $1/p$ 的独立变量之和。由 Bernstein 界对 $4p^2$ 个坐标取并集并积分，最大绝对值的期望为 $O_k(\sqrt{p\log p})$。配合 $\sum_{i,j}|U_{ij}|\le C_kp\sqrt{r+1}$，证得 (13)。

(13) 的右侧为 $o(\eta)$。用 Markov 不等式和 (12)，得到总体 $\mathbb E_X|\langle X,P_G-I\rangle|=O_k(\eta)$。写
$$
P_G-I=\alpha I+\beta T+W_0,\qquad W_0\perp I,T .
$$
由硬行总体均值 $I/p$ 得 $2|\alpha|=O_k(\eta)$。再用[一阶矩下界](width.md)式 (1)，得到 $L(W_0)=O_k(p\eta)$。由 $\sum_j|(P_G)_{jj}|\le 2p$ 可知 $|\beta|\le1$。放回删去的列和坐标，便有
$$
L(G-I-\beta T)=O_k(p\eta).
$$
这已经给出核范数解所需结论。对 Frobenius 解，向两个可行端点 $I\pm T$ 的一阶最优性还给出
$$
|\langle G_F,T\rangle|
\le\operatorname{tr}G_F-\|G_F\|_F^2=O_k(p\eta),
$$
最后一步用 (7)。故 $|\beta|=O_k(\eta)$，可将比较对象换成 $I$，证明 (8)。
