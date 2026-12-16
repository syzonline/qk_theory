# Q101　七个负键时，两种最优解都必然出现严格误选吗

**以趋于 1 的概率，答案是肯定的。** 本页证明下列硬行分离定理。代入[转移定理](width-errors.md)，原分层抽样中每个固定整数 $1\le k\le7$、两种范数的**所有**最优解，至少有 $c p/\sqrt{\log p}$ 列的单比特严格误选比例达到 $p^{-A}$，其中 $c,A>0$ 与 $p$ 无关。这里使用全部 $4^p$ 个查询，组宽 $p\to\infty$。这比[不能恢复总体解集](width-lower.md)多了一步。单靠最优值与 $I$ 有差别，无法判定测试有没有错误。

**硬行分离定理。** 两组各 $p$ 位。每条跨组边独立出现 $\operatorname{Pois}(\lambda_p)$ 次，$\lambda_p\to k$，这里允许任意固定实数 $0<k<8$。每次出现 $e=(i,j)$ 独立抽一个均匀符号向量 $s_e\in\{\pm1\}^{2p}$。记
$$
X_e=s_e(s_{e,i} e_i+s_{e,j}e_j)^\top,\qquad
Y_e(D)=\langle X_e,D\rangle .
$$
存在仅依赖于 $k$ 的常数 $C$，使得以趋于 1 的概率存在一个实矩阵 $D$ 满足
$$
\boxed{\qquad \operatorname{diag}D=0,\qquad
\|D\|_{\rm op}\le C,\qquad Y_e(D)\ge 2\quad\text{对全部硬行同时成立。}\qquad} \tag{1}
$$

关键是由同一条边的**共同权重**获得常数 8。让每列各自把相邻行的分差抬高，相应的充分条件只到 $k<4$。在本页的高斯辅助问题中，两个端点的涨落先相加，再取负部。用两端权重范数的调和平均控制这一项，可以利用同一边两列间的补偿。另一个困难是必须控制 $D$ 的算子范数，否则[转移定理 §1.1](width-errors.md)中未参与分离的其他训练行可能失去余量。

## 1　对偶目标与抽样条件

给边行非负权重 $u_e$。在第 $i$ 列上的限制记为 $u^{(i)}=(u_e)_{e\ni i}$，记 $r_i=\|u^{(i)}\|_2$，$M(u)=\sum_i r_i$。设 $A_i$ 的每一行是 $s_{e,i}s_e^\top$ 但把第 $i$ 坐标置零，行按 $e\ni i$ 排列。对零对角矩阵，
$$
\sum_e u_e Y_e(D)=\sum_i\langle A_i^\top u^{(i)},D_i\rangle ,
\qquad D_i\text{ 是 }D\text{ 的第 }i\text{ 列}.
$$
取固定紧凸集 $\mathcal D=\{D:\operatorname{diag}D=0,\ \|D_i\|_2\le1,\ \|D\|_{\rm op}\le30\}$。我们要证明对某个 $c>0$，以趋于 1 的概率，
$$
\inf_{u\ge0,\ M(u)=p^{3/2}}\ \max_{D\in\mathcal D}\ \sum_e u_eY_e(D)\ge c p^2 . \tag{2}
$$
归一化的目的在于允许权重集中在少数列上。若最大度数为 $O(p)$，有 $2\sum_e u_e\le O(\sqrt p)M(u)$。由齐次性，(2) 在概率单纯形 $\sum u_e=1$ 上给出统一正常数下界。现在才对这个凸单纯形与 $\mathcal D$ 交换极小极大，得到每条边都有正常数分差的同一个 $D$。等价地，若打分向量的紧凸集不与该正常数加正正交锥相交，严格分离超平面就给出一组违反下界的非负权重。最后整体放大即得 (1)。

令 $d_i$ 为度数，$n_{ij}$ 为边重数。以趋于 1 的概率，某个常数 $K\ge 16$ 使以下各式一致成立，
$$
d_i=kp+o(p),\quad \max_{i,j} n_{ij}\le\log^2p,\quad
\max_i\sum_j n_{ij}^2\le K^2 p,\qquad \|A_i\|_{\rm op}\le K\sqrt p. \tag{3}
$$
前三项由 Poisson 指数矩以及对平方在 $\log^4p$ 截断后的有界和尾界得到。最后一项给定边序列后，每个 $A_i$ 去掉零坐标是独立符号矩阵，取两侧 $1/4$ 网即可，详见[定理 W §1.1](groups.md)。下文可以先固定满足前三项的任意边序列。对同一属性组的各列，所用边行互不相交，故这些 $A_i$ 彼此独立。**两组之间不作独立假设。**

## 2　当每列只有少数非零权重

存在常数 $a>0$、$\delta_0>0$，除概率 $e^{-\Omega(p)}$ 外，对每列任意至多 $\delta_0 p$ 个非零元的向量 $v_i\in\mathbb R^{d_i}$ 同时有
$$
\max_{D\in\mathcal D}\sum_i\langle A_i^\top v_i,D_i\rangle
\ge a\sqrt p\sum_i\|v_i\|_2. \tag{4}
$$
可以要求 $v_i=0$ 时 $D_i=0$。这里不同列的权重甚至不必相容。总范数较大的一组至少占一半，故只需对每组单独证明。

**固定向量的投影。** 给定一个单位向量 $v_i$，$z=A_i^\top v_i$ 除第 $i$ 位为零外，其余坐标独立、均值零、方差 1，指数矩满足 $\mathbb E e^{tz_l}\le e^{t^2/2}$。若 $P$ 是秩至少 $p$、$P e_i=0$ 的固定正交投影，则
$$
\Pr(\|Pz\|\le\sqrt p/2)\le e^{-c_1p} .
$$
下面给出所用二次型估计。对角项 $\sum_lP_{ll}z_l^2$ 均值至少 $p$，其低于 $3p/4$ 的概率为 $e^{-\Omega(p)}$，因独立性、$0\le P_{ll}\le1$、$\mathbb E z_l^4\le3$ 与 $e^{-x}\le1-x+x^2/2$（$x\ge0$）。对非对角项 $Q$，独立以一半概率将每坐标放入集合 $B$，则
$Q=4\mathbb E_B z_B^\top P_{B,B^c}z_{B^c}$。
由 Jensen 不等式，固定 $B$ 后先对 $z_{B^c}$ 取期望，故
$$
\mathbb E e^{-tQ}\le\mathbb E_B\mathbb E e^{8t^2\|z_B\|^2}
\le(1-16t^2)^{-p}.
$$
末式来自独立性与一维高斯积分，见[一阶矩证明](width.md)。取小常数 $t>0$ 得 $Q<-p/2$ 的概率也为 $e^{-\Omega(p)}$，证明投影界。

**控制所有前缀。** 每列在所有至多 $\delta_0 p$ 维坐标集的单位球面取半径 $\epsilon=1/(10K)$ 的网。每列网点总数至多 $\exp(\xi p)$，其中 $\xi$ 可由缩小 $\delta_0$ 任意减小。这来自 $\sum_{l\le\delta_0p}\binom{d_i}l(1+2/\epsilon)^l$。取同组任意有序的 $m\le p$ 列及每列一个网点 $w_i$。按此顺序为它们构造正交单位列 $D_i$。第 $i$ 步先将 $A_i^\top w_i$ 投影到垂直于已选列及 $e_i$ 的空间，取其单位方向。若投影为零就在该空间任选单位向量。这样 $D_{ii}=0$。每步可用空间维数至少为 $p$，条件于以前各步，上述投影界仍成立。称投影长度小于 $\sqrt p/2$ 的列为失败。至少 $m/10$ 步失败的概率至多 $2^m e^{-c_1 pm/10}$，由逐步条件化和对失败位置取并集得到。

选择 $\xi<c_1/20$，再对至多 $p^m e^{\xi pm}$ 个序列及所有 $m$ 求和。于是以所述概率，每个序列的每个前缀都至多有十分之一失败。这里每一步只用当前和以前的数据，零投影的选择也预先固定。对任意非零 $v_i$，按 $\|v_i\|$ 降序选取归一化后的最近网点。由分部求和，失败列的总权重至多是本组的十分之一。对网点，加权投影之和至少是 $\sqrt p$ 乘总权重的 $9/20$。放回原向量损失至多 $K\epsilon\sqrt p$ 乘总权重，由 (3) 得到。另一组的列置零，所构矩阵算子范数至多 1，得到 (4)，例如可取 $a=1/8$。

## 3　两列共享密集权重时的下界

固定任意 $\tau>0$、$R\ge1$。取部分列 $L$，只对它们构造 $D_i$，其余列置零。将接触这些列的行分成两类。

- 冻结行 $\mathcal F$ 包括只有一端在 $L$ 的全部行，还可包括至多 $R p^{2-1/10}$ 条两端都在 $L$ 的行。对 $i\in L$，该列的冻结行不超过 $\delta p$ 条，$\delta>0$ 待选。
- 余下行 $\mathcal E$ 均有两端在 $L$，称为未冻结行。

写 $r_i^d=\|u_{\mathcal E}^{(i)}\|$，$r_i^f=\|u_{\mathcal F}^{(i)}\|$。考虑所有满足以下条件的非负权重，作为确定紧集 $\mathcal U$，不使用未接触 $L$ 的行，
$$
r_i\le R\sqrt p\ (i\in L),\qquad
\sum_{i\in L}r_i\le p^{3/2},\qquad
\sum_{i\in L}r_i^d\ge \tau p^{3/2},\qquad
u_e\le p^{1/20}\ (e\in\mathcal E). \tag{5}
$$

**密集部分引理。** 对仅依赖 $k,K,\tau$ 的足够小 $\delta>0$，以趋于 1 的概率，所有上述选择与权重同时有
$$
\max_{D\in\mathcal D,\ D_i=0\ (i\notin L)} \sum_e u_e Y_e(D)
\ \ge\ c_2 p^2 . \tag{6}
$$
这里 $c_2>0$ 亦可与 $R$ 无关。阈值 $p$ 的大小可以依赖固定的 $R$。以下忽略空的 $\mathcal U$。

### 3.1　固定各端点符号和冻结行

只按边序列、列集与行编号确定上述类别。对这一固定选择，给定所有冻结行的查询，以及每条未冻结行的 $t_e=s_{e,i}s_{e,j}$。要求冻结行在每列截出的矩阵 $A_i^f$ 满足 $\|A_i^f\|_{\rm op}\le K\sqrt p$。这只用已冻结的符号。最终未条件化时，(3) 同时保证这些界。未冻结行的 $\xi_{el}=s_{e,i}s_{e,l}$，$l\ne i,j$，仍独立均匀。

在 $\mathcal D$ 上额外限制 $D_i=0$（$i\notin L$）以及 $|D_{li}|\le p^{-2/5}$，记所得凸集为 $\mathcal D_0$。考虑随机极小极大值
$$
Z=\min_{u\in\mathcal U}\max_{D\in\mathcal D_0}
\left[\sum_{i\in L}\langle A_i^{f\top}u_{\mathcal F}^{(i)},D_i\rangle
+\sum_{e=(i,j)\in\mathcal E}u_e
  \sum_{l\ne i,j}\xi_{el}(D_{li}+t_eD_{lj})
-\epsilon p\|D\|_F^2\right]. \tag{7}
$$
$\epsilon>0$ 是待选的小常数。未冻结行中丢掉了 $t_e(D_{ij}+D_{ji})$，乘权后总绝对值至多 $2p^{-2/5}\sum_{e\in\mathcal E}u_e=O(p^{8/5})$，由 (3)、(5) 得到。故若 $Z$ 有正常数乘 $p^2$ 的下界，(6) 即成立。

### 3.2　条件期望的高斯比较

以下期望均保留 §3.1 的条件，所有估计对满足条件的选择一致。先用[单列引理式 (4)](column.md)逐项替换。对 $u,D$ 两域逐元用步长 $p^{-6}$ 的网格，每个非空格内选一点。两个网的对数规模为 $O_R(p^2\log p)$，候选误差的期望是 $o(p^2)$。例如 (7) 中至多 $O(p^3)$ 个线性随机项，权重和矩阵元绝对值至多 $O_R(\sqrt p)$，随机变量的绝对一阶矩有界。取 $\beta=\log^2 p$ 对极小极大作对数指数和光滑化。每个符号的系数至多 $2p^{-7/20}$，所以把 $\xi_{el}$ 换成独立标准高斯的期望代价至多
$$
O_R(p^2\log p/\beta+\beta^2p^{3-21/20})=o(p^2).
$$
再用独立高斯补上 $l=i,j$ 两项。因每个新增项系数至多 $2p^{-7/20}$，绝对值和上确界的期望为 $o(p^2)$。

每条未冻结行现有共同的标准高斯向量 $g_e$，对应 $u_e\langle g_e,D_i+t_eD_j\rangle$。将其改为两个独立向量对应的 $u_e(\langle g_{ei},D_i\rangle+\langle g_{ej},D_j\rangle)$。与[定理 W §2.3](groups.md)相同，对任意两组候选，中心过程的协方差误差至多
$$
p^{1/10}\sum_{e=(i,j)\in\mathcal E}
\big(|\langle D_i,D'_j\rangle|+|\langle D_j,D'_i\rangle|\big)
\le 2p^{1+1/10}\log^2 p\,\|D^\top D'\|_F
=O(p^{8/5}\log^2p).
$$
这里 $\|D\|_{\rm op}\le30$、$\|D'\|_F\le\sqrt{2p}$。在同一网格上对协方差插值，光滑极小极大的二阶偏导绝对值和至多 $4\beta$，故期望代价仍为 $o(p^2)$。两个高斯向量独立化以后，两个端点仍共用 $u_e$。

记 $v_i=u_{\mathcal E}^{(i)}$。给中心过程加入 $\sum_{i\in L}z_i\|v_i\|\|D_i\|$，其中 $z_i$ 为独立标准正态。期望代价至多 $O_R(p^{3/2})$，由 (5) 可得。按[单列证明式 (5)](column.md)，增广过程的期望极小极大值下界为将中心部分换成
$$
\sum_{i\in L}\left[
r_i^d\langle g_i,D_i\rangle+\|D_i\|\langle h_i,v_i\rangle\right] \tag{8}
$$
后的期望极小极大值。其中 $g_i$ 为 $2p$ 维独立标准高斯向量，$h_i$ 是对应列未冻结行数维的独立标准高斯向量，所有这些向量相互独立。比较适用是因为协方差差值为
$$
\sum_i(\|v_i\|\|v'_i\|-\langle v_i,v'_i\rangle)
       (\|D_i\|\|D'_i\|-\langle D_i,D'_i\rangle)\ge0 ,
$$
在相同的极小指标 $u$ 内等于零。冻结项与二次项作为共同偏移保留。这里比较的是期望，允许同一行的 $v_i,v_j$ 受共同权重约束。

### 3.3　同一条边的两个高斯系数

在辅助过程取 $D_i=g_i^\circ/\|g_i^\circ\|$（$i\in L$），$g_i^\circ$ 是将 $g_i$ 第 $i$ 坐标置零后的向量。以趋于 1 的概率，这个矩阵属于 $\mathcal D_0$。事实上 $\|g_i^\circ\|=(\sqrt2+o(1))\sqrt p$ 一致成立，最大坐标绝对值为 $O(\sqrt{\log p})$。未归一化矩阵的算子范数至多 $20\sqrt p$，用两侧 $1/4$ 网与每个固定双线性形式的方差至多 1 即可证明。

为估计 (8) 的第二项，设 $H_e=(-h_{i,e}-h_{j,e})_+$。每条边 $\mathbb E H_e^2=1$，且不同边行相互独立。给定边序列与冻结行集，指数尾界和 (3) 给出
$$
\max_i\sum_{e\ni i,\ e\in\mathcal E}H_e^2\le(k+o(1))p
$$
以趋于 1 的概率成立，因为每列至多有 $kp+o(p)$ 行，$H_e^2$ 有有限的正指数矩。对任意 $u$，省去 $u_e=0$ 的行，对其余用 Cauchy 不等式得到
$$
\begin{aligned}
\left(\sum_{e\in\mathcal E}u_e H_e\right)^2
&\le \left(\sum_{e=(i,j)}u_e^2(1/r_i^d+1/r_j^d)\right)
\left(\sum_{e=(i,j)}
 \frac{r_i^dr_j^d}{r_i^d+r_j^d}H_e^2\right)\\
&\le \left(\sum_i r_i^d\right)
\left(\sum_{e=(i,j)}\frac{r_i^d+r_j^d}{4}H_e^2\right)
\le \frac{(k+o(1))p}{4}\left(\sum_i r_i^d\right)^2 .
\end{aligned} \tag{9}
$$
因此 (8) 的下界为
$$
(\sqrt2-\sqrt{k/4}-o(1))\sqrt p\sum_i r_i^d
\ \ge\ (\sqrt2-\sqrt{k/4}-o(1))\tau p^2 .
$$
令 $\Delta=\sqrt2-\sqrt{k/4}>0$。用 (9) 时权重允许根据所有高斯变量变化。

对冻结项，每列的行空间维数至多 $\delta p$，且 $\|A_i^f\|_{\rm op}\le K\sqrt p$。因此以趋于 1 的概率，所有 $\|A_i^fD_i\|\le 2K\sqrt{\delta p}$，只需把 $g_i^\circ$ 投影到该固定行空间并用卡方上尾。故冻结项绝对值至多 $2K\sqrt\delta\,p^2$，二次项绝对值至多 $2\epsilon p^2$。先取 $\delta,\epsilon$ 使 $2K\sqrt\delta+2\epsilon<\tau\Delta/4$。在良好事件之外，取 $D=0$ 仍使极大值至少为零。综上，回到 (7)，
$$
\mathbb E Z\ge (\tau\Delta/2)p^2 \quad(p\ \text{充分大}). \tag{10}
$$

### 3.4　为何能同时覆盖所有冻结行集

固定前面的条件。单独翻转 $\xi_{el}$ 后的值记为 $Z^{(el)}$。在原问题取一对极小、极大点 $u,D$。保持 $u$，对翻转后的问题重新极大化可给 $Z^{(el)}$ 上界。因 $\mathcal D_0$ 凸，原极大目标在 $D'$ 处比在 $D$ 处至少小 $\epsilon p\|D'-D\|_F^2$。新增加的线性项系数的 Frobenius 范数至多 $2\sqrt2\,u_e$。配方得到
$$
(Z^{(el)}-Z)_+\le
2u_e(|D_{li}|+|D_{lj}|)+2u_e^2/(\epsilon p).
$$
因此在每一个符号阵列上，以同一对原极值点估计所有翻转，
$$
\sum_{el}(Z^{(el)}-Z)_+^2
\le C_\epsilon\left(\sum_{e\in\mathcal E}u_e^2+
p^{-1}\sum_{e\in\mathcal E}u_e^4\right)\le C_{\epsilon,R}p^2 . \tag{11}
$$
最后用列范数至多 1、$\sum_i(r_i^d)^2\le R p^2$ 及 $u_e\le p^{1/20}$。

为说明所用集中界，设 $H=-Z$，令 $\operatorname{Ent}(Y)=\mathbb E(Y\log Y)-\mathbb E Y\log\mathbb E Y$。独立坐标上有 $\operatorname{Ent}(Y)\le\sum_l\mathbb E\operatorname{Ent}_l(Y)$。这来自两组变量上的恒等式 $\operatorname{Ent}(Y)=\mathbb E_1\operatorname{Ent}_2(Y)+\operatorname{Ent}_1(\mathbb E_2Y)$，最后一项用熵泛函的凸性移入期望，再归纳。凸性由对数和不等式给出。单个公平符号上，令 $Y=e^{tH},t>0$，则
$$
\operatorname{Ent}_l(Y)\le\operatorname{Cov}_l(Y,tH)
\le(t^2/2)\mathbb E_l[Y(H-H^{(l)})_+^2].
$$
第一步是 Jensen 不等式，第二步将两个可能值相减并用 $1-e^{-x}\le x$。由 (11)，若 $f(t)=\log\mathbb E e^{tH}$，则 $tf'(t)-f(t)\le C_{\epsilon,R}p^2t^2/2$。积分 $(f(t)/t)'$ 再优化指数矩，得到
$$
\Pr(Z\le\mathbb EZ-x)\le
\exp[-x^2/(2C_{\epsilon,R}p^2)] .
$$
取 $x=\tau\Delta p^2/4$。给定边序列，$L$ 有至多 $2^{2p}$ 种选择，额外冻结行在 $O(p^2)$ 条行中至多选 $R p^{2-1/10}$ 条，合计 $\exp(o(p^2))$ 种。故可以先对每个选择分别在其冻结值上求平均，再取并集。仅需另加 (3) 失败的概率。结合 (10) 和丢弃的端点项，这就证明了 (6)。

## 4　合并两种权重，证明 (2)

选足够小的固定 $\tau>0$ 使 $a(1/2-\tau)-K\tau>a/4$，其中 $a$ 来自 (4)。取 $\delta\le\delta_0$ 满足密集部分引理。先选固定 $R_0$ 足够大，使 $K/\sqrt{R_0}<\delta/2$。在有限多个值 $R=2^j R_0$，$j=0,\ldots,J-1$ 上同时使用前面各概率事件，其中 $J>2/\tau^2$。所有常数均在令 $p\to\infty$ 前固定。

对任意 $u\ge0$、$M(u)=p^{3/2}$，可从上述列表中选取 $R$ 使
$$
A=\{i:r_i>R\sqrt p\},\qquad R|A|\le\tau^2 p .
$$
因为对每个 $i$，满足 $R<r_i/\sqrt p$ 的列表项之和至多 $2r_i/\sqrt p$，再对 $i$ 求和即可。记 $L=A^c$。由 (3)，每列指向 $A$ 的行数至多 $K\sqrt{p|A|}\le Kp/\sqrt R<\delta p/2$。

**若 $\sum_{i\in A} r_i\ge p^{3/2}/2$。** 将 $A$ 列上的权重分成内部边与连向 $L$ 的边。后者在 $A$ 侧的列范数和至多
$$
\sqrt{|A|\sum_{i\in L}r_i^2}
\le\sqrt{|A|R\sqrt p\,p^{3/2}}\le\tau p^{3/2}.
$$
内部边的列范数和故至少为 $(1/2-\tau)p^{3/2}$，每列内部行数少于 $\delta p$。用 (4) 只在 $A$ 上取 $D$，用 (3) 上界外连边的不利贡献，得到
$$
\sum_e u_eY_e(D)\ge [a(1/2-\tau)-K\tau]p^2>a p^2/4 .
$$

**若 $\sum_{i\in L}r_i\ge p^{3/2}/2$。** 将 $L$ 上连向 $A$ 的行及两端都在 $L$ 但 $u_e>p^{1/20}$ 的行冻结。后者对 $i\in L$ 的每列至多 $R^2p^{1-1/10}$ 条，合计至多 $R p^{2-1/10}$ 条，由 $\sum_{i\in L}r_i^2\le R p^2$ 得到。故对充分大的 $p$，每个 $i\in L$ 的冻结行数少于 $\delta p$。若未冻结权重的列范数和小于 $\tau p^{3/2}$，在 $L$ 上对冻结权重用 (4)，再由 (3) 扣去未冻结部分，同样得到 $a p^2/4$ 的下界。若该和至少为 $\tau p^{3/2}$，则 (5) 成立，直接用 (6)。这里允许 $A$ 与冻结位置全部依赖训练数据，因为所用估计对它们同时成立。

两类权重穷尽所有情形，得到 (2)。至此硬行分离定理得证。

## 5　临界档

本页和[定理 W](groups.md)从两个方向得到同一个常数。对任意固定 $k<8$，式 (9) 给出 $\sqrt2-\sqrt{k}/2>0$ 的余量。对任意固定 $k>8$，定理 W 的测试给出 $k/2-\sqrt{2k}>0$ 的余量。两边在 $k=8$ 都消失。[临界档证明](boundary.md)排除了恢复概率趋于 1，但没有证明严格误选的概率下界。八位问题的 5% 统计阈值另见[随机风险表](risk.md)。
