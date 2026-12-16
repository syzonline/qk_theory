# Q101　八键硬行的最小分差降到列长的平方根尺度以下

**定理。** 两组各 $p$ 位、全部 $4^p$ 个查询、每个查询抽八个合法负键。取两倍硬行分差 $Y_{e,H}$、两组对角和均为零的空间 $W$ 及列范数和 $L(H)=\sum_j\|H_j\|_2$，与[临界方向定理](critical.md)相同。以趋于 1 的概率同时对所有 $H\in W,\ L(H)=p$ 成立
$$
\boxed{\quad \min_e Y_{e,H}\ \le\ C p^{-1/2-\xi},\qquad \xi=1/80000 .\quad}\tag{1}
$$
这将[原来的 $p^{-1/1000}$ 界](critical.md)越过 $p^{-1/2}$。证明用[对角元估计](diagonal.md)和[半样本正则逆矩阵](resolvent.md)。先给出证明，再说明可以控制多少列的最坏测试。

## 1　半样本从哪里来

用[硬行耦合](width-errors.md)改成每对跨组端点有独立 $\operatorname{Pois}(8)$ 条硬行，各次查询独立均匀。两模型整个硬行记录不同的概率为 $o(1)$。令 $e=(i,j)$，$i,j$ 分属第一、第二组。取相互独立的公平符号 $t_e,\epsilon_{e\ell}$（$\ell\ne i,j$）及 $\sigma_e$，有
$$
\begin{gathered}
Y_{e,H}=\sqrt p\,\sigma_e A_e H+c_e(H),\\
A_e H=p^{-1/2}\sum_{\ell\ne i,j}\epsilon_{e\ell}
 (H_{\ell i}+t_e H_{\ell j}),\\
c_e(H)=a_i+a_j+t_e(H_{ij}+H_{ji}),\qquad a_i=H_{ii}.
\end{gathered}\tag{2}
$$
因为查询中 $s_i s_j=t_e$，其余 $s_i s_\ell=\sigma_e\epsilon_{e\ell}$ 仍独立均匀。$A$ 作用时忽略对角，写 $H^\circ$ 为将对角置零的矩阵。

以下 $\rho=1/1000$，$\eta=p^{-1/2-\rho/4}$，$\widetilde O$ 仅略去固定的对数因子。给定所有行的端点和 $t,\epsilon$。独立取标准高斯 $g$，再独立保留每行一半概率得到集合 $S$。在给定 $g$ 后按下式生成 $\sigma$，
$$
\begin{aligned}
v&=\eta^{3/2}(A_S A_S^\top+\eta^2 I)^{-1}g_S,\\
\sigma_e&=\operatorname{sgn} v_e\quad(e\in S),\\
\sigma_e&=\operatorname{sgn}(A_e A_S^\top v-\eta^{3/2}g_e)
                         \quad(e\notin S).
\end{aligned}\tag{3}
$$
**条件于 $A,t,g$，所得 $\sigma$ 仍是独立均匀符号。** 对固定 $S$，各个待判符号都是 $g$ 的非零线性函数。几乎必然对全部 $S$ 同时无平局。把 $v$ 在 $S$ 外补零，它正是闭正交象限 $\sigma_e z_e\ge0$ 上严格凸问题
$$
\min_z\ \frac12\|A^\top z\|_2^2+\frac{\eta^2}2\|z\|_2^2-\eta^{3/2}\langle g,z\rangle
$$
的唯一解，因为支撑内梯度为零，支撑外的可行方向导数严格为正。故两个不同 $S$ 不能产生同一个 $\sigma$。子集数等于符号向量数，得到双射。空集也按此定义。这是正定线性互补问题的经典双射，见[出处与适用范围](../q105/width.md)。

这样，实际硬行分布保持不变，而用来作对偶测试的 $S$ 在施加 $\sigma$ 前是独立的半样本，恰可应用[正则逆矩阵引理](resolvent.md)。$S$ 与最终的带符号行可以相关。以下计算不在给定最终行后再假定 $S$ 独立。

## 2　加权后哪些量已经足够小

现在起 $A$ 仅表示 $A_S$，$E_i$ 只计 $S$ 内与 $i$ 相接的行。$J_i$ 表示目标列 $i$ 的投影，$U_\ell$ 表示输入行 $\ell$ 的投影，均在去掉对角的位置空间上。记
$$
D=\sum_{e=(i,j)\in S}|v_e|\, t_e(E_{ij}+E_{ji}).
$$
对 $Y_{e,H}\ge0,\ L(H)=p,\ H\in W$ 的任一候选，
$$
0\le\sum_{e\in S}|v_e|Y_{e,H}
=\sqrt p\langle A^\top v,H^\circ\rangle+
\sum_i a_i\sum_{e\in E_i}|v_e|+\langle D,H^\circ\rangle .\tag{4}
$$
[正则逆矩阵引理式 (4)](resolvent.md)及[对角元界](diagonal.md)给出前两项的绝对值之和
$$
O(\eta p^2)+\widetilde O(p^{1-\rho/2}/\eta)
=\widetilde O(p^{3/2-\rho/4}).
$$
第一项用各目标列的范数上界，第二项先扣掉共同值 $4p/\sqrt{2\pi}$，因 $\sum_i a_i=0$。粗略地，$\max_i\|D_i\|_2\le\widetilde O(\sqrt p)$，由重数平方和及 $\max_e|v_e|$ 得到。故 (4) 至多 $\widetilde O(p^{3/2})$。由单列的 Cauchy 不等式和相同计数，
$$
\sum_{e\in S}|v_e|\,|c_e(H)|
\le\widetilde O(p)\sum_i |a_i|+\widetilde O(\sqrt p)L(H)
\le\widetilde O(p^{2-\rho/2}).
$$
两界代入 (2)，得 $\sum_{e\in S}|v_e|\,|A_e H|\le\widetilde O(p^{3/2-\rho/2})$。取 $u=p^{-\rho/3}$。$|v_e|\ge u$ 的行损失至多 $1/u$。其他行在任一顶点至多 $\widetilde O(pu)$ 条，由正则逆矩阵引理式 (4) 得到。每个目标列的设计矩阵满足 $\|AJ_i\|_{\rm op}\le C$，因为每行至多去掉一个额外坐标，原始符号矩阵除以 $\sqrt p$ 后有常数算子范数上界，被去掉部分每个坐标最多出现 $\log^2p$ 次。对所有目标列分别作 Cauchy 估计，合计
$$
\boxed{\qquad \|AH^\circ\|_1\le
 \widetilde O(p^{3/2-\rho/2}/u+\sqrt{pu}\,p)
=\widetilde O(p^{3/2-\rho/6}).\qquad}\tag{5}
$$
这是半样本的绝对值小量。它利用了非负分差及带符号线性和，不能把 (4) 的端点矩阵 $D$ 直接丢掉。

## 3　控制端点矩阵与实际方向的配对

取 $\beta=p^{-\rho/8}$，定义
$$
P=\beta^2(\beta^2I+A^\top A)^{-1},\qquad
Q=(\beta^2I+AA^\top)^{-1} A,\qquad I=P+A^\top Q .
$$
这里 $P$ 是[正则逆矩阵引理](resolvent.md)中的 $\widehat P_\beta$。将 $D$ 写成三部分，
$$
D_0=\sum_{e\in S}\frac{t_e}{\sqrt{2\pi}}(E_{ij}+E_{ji}),\qquad
D_1=D-\mathbb E_g D,\qquad D_2=\mathbb E_g D-D_0 .
$$
由逐行均值估计，$\max_i\|(D_2)_i\|_2\le\widetilde O(\sqrt p\,(p\eta)^{-1/2})$，直接与 $H^\circ$ 配对即可。下面证明对 $B=D_0,D_1$ 以趋于 1 的概率同时成立
$$
\|P B\|_F\le\widetilde O(p\sqrt\beta),\qquad
\max_i\|J_i P B\|\le\widetilde O(\sqrt p),\qquad
\|Q B\|_\infty\le\widetilde O(1/\beta) .\tag{6}
$$
矩阵按去对角向量理解。对角位置一直保持为零。

**独立翻转输入。** 给每个输入位置一个新的独立公平符号 $x_\ell$，写 $X=\sum_\ell x_\ell U_\ell$。条件于 $S,t$，$A$ 与 $A X$ 同分布。替换后 $v$ 不变，$P,Q$ 分别变为 $X P X,Q X$。$B$ 本身不变。因此只需对 $P X B,Q X B$ 证明 (6)。本段的等分布只涉及 $A,B$ 的函数，不对数据选出的 $H$ 作任何独立性假设。

**第一项。** 用 $0\preceq P\preceq I$ 和逆矩阵引理的输入块界，
$$
\sum_\ell\|P U_\ell B\|^2\le
 \sum_\ell \langle U_\ell B,P U_\ell B\rangle\le C\beta\|B\|^2 .
$$
$\|B\|_F\le\widetilde O(p)$。对分量逐个用符号尾界再相加即可。此论证也用于删掉任一顶点的所有入射行及相应目标列后的矩阵 $P^{(-i)}$，这时 $B$ 取 $D_0$ 去掉目标列 $i$ 的限制，输入列数不变。

### 3.1　中心化的随机部分 $D_1$

条件于 $A,S,t$。对任意确定行向量 $b$ 只支撑在输入位置 $\ell$ 的目标上，有
$$
\left|\langle b,U_\ell D_1\rangle\right|\le\widetilde O(\|b\|)
$$
以任意高的多项式概率成立。事实上左侧的未中心化版本为入射行 $E_\ell$ 的 $\sum_e d_e|v_e|$，$\sum d_e^2\le\max_{i,j}n_{ij}\|b\|^2$。$v_{E_\ell}$ 的条件协方差算子范数有常数上界，故应用高斯 Lipschitz 集中即可。这允许同时取 $P U_\ell,Q U_\ell$ 的所有行。再作输入翻转，于是
$$
|(P X D_1)_r|\le\widetilde O(\|P_{r,:}\|),\qquad
|(Q X D_1)_e|\le\widetilde O(\|Q_{e,:}\|).
$$
第一项逐列相加用 $P^2\preceq I$，第二项用 $\|Q\|_{\rm op}\le1/(2\beta)$，得 (6) 后两式。

### 3.2　由半样本端点决定的 $D_0$

令 $b=X D_0$，先删去目标 $i$ 及其入射行。在其余目标上取 $y=P^{(-i)} b_{-i}$，再补零目标 $i$。由第一项的证明，$\|y\|_F\le\widetilde O(p\sqrt\beta)$。给定全部端点、$t,x$ 和其余行，入射行的 $\epsilon_{e\ell}$ 与 $y$ 独立。故以任意高的多项式概率，对全部 $i$ 同时有
$$
\|A_{E_i}y\|^2\le\frac{\widetilde O(1)}p
 \sum_{e\in E_i}\|J_{j(e)}y\|^2
 \le\widetilde O(p\beta),
$$
其中 $j(e)$ 表示另一个端点。第一步逐行使用符号和尾界，第二步用边重数。这里只条件于删行以后的矩阵，随后才与其余高概率事件相交。

把只删去这些行、保留自由的空目标 $i$ 的矩阵记为 $A_-$，相应的 $P$ 记为 $P_-^{\rm row}$。有 $y=P_-^{\rm row}(I-J_i)b$。令 $D_E=A_{E_i}(P_-^{\rm row})^{1/2}$。恢复入射行时，Woodbury 恒等式给出
$$
\begin{gathered}
P(I-J_i)b=y-(P_-^{\rm row})^{1/2}D_E^\top
  (\beta^2 I+D_E D_E^\top)^{-1}A_{E_i}y,\\
(\beta^2 I+D_E D_E^\top)^{-1}
=[(\beta^2 I+AA^\top)^{-1}]_{E_i,E_i}.
\end{gathered}
$$
右侧逆块的算子范数至多 $C/\beta$。故左乘 $D_E^\top$ 后范数至多 $\sqrt{C/\beta}$，逐个奇异值平方即可。于是修正的范数至多 $\widetilde O(\sqrt p)$。用 $\|P J_i b\|\le\|J_i b\|\le C\sqrt p$ 就得到第二项。

再单独删去一行 $e$，令 $y_e=P_{-e} b$。给定端点、$t,x$ 和其余行，仍有
$$
|A_e y_e|\le\widetilde O(p^{-1/2})
   (\|J_i y_e\|+\|J_j y_e\|)
$$
对全部 $e=(i,j)$ 同时成立。相同的单行恒等式给 $\|P b-y_e\|\le(2\beta)^{-1}|A_e y_e|$，此处用 $\sigma/(\beta^2+\sigma^2)\le1/(2\beta)$。代回并利用第二项、$\beta\sqrt p$ 胜过任何固定对数幂，得 $\max_e |A_e y_e|\le\widetilde O(1)$。而
$$
(Q b)_e=[(\beta^2 I+AA^\top)^{-1}]_{ee}\,A_e y_e .
$$
逆矩阵引理的对角上界给出最后一项，完成 (6)。

## 4　合并

对 $B=D_0,D_1$，有
$$
|\langle B,H^\circ\rangle|
\le|\langle P B,H^\circ\rangle|+
    \|Q B\|_\infty\|A H^\circ\|_1 .
$$
第二项由 (5)、(6) 至多 $\widetilde O(p^{3/2-\rho/24})$。第一项将列长在 $p^\tau$ 处分开，$\tau=\rho/12$。较大列由[大列估计 (3)](diagonal.md)及 (6) 对每列的上界，贡献至多 $\widetilde O(p^{3/2-\tau/5})$。其余列的平方和至多 $p^{1+\tau}$，贡献至多 $\widetilde O(p^{3/2-\rho/16+\tau/2})$。这三个幂次相对于 $3/2$ 的降幅分别为 $\rho/24,\rho/60,\rho/48$。

回到 (4)，左端至少为 $\min_e Y_{e,H}$ 乘 $\sum_{e\in S}|v_e|\asymp p^2$，后者由端点估计求和后除以 2。于是 (1) 对全部非负硬分差候选同时成立，略缩小指数吸收对数因子。其余候选自动满足。联合抽样中的任一次成功见证已能约束由最终硬行确定的全部候选，所以结论直接投影到原硬行分布。


## 5　最坏查询能错多少列

对原问题的所有单位间隔可行且核范数不超过 $2p$ 的矩阵，记
$$
G=aI+bT+\theta H,\qquad H\in W,\qquad L(H)=p,\qquad \theta\ge0 .
$$
两种静态最优解均适用。$\theta>0$ 时，[临界方向证明 §1](critical.md)中的同一比较，把硬行上界替换为 (1)，令 $\delta_p=p^{-1/2-\xi}$，即得
$$
0\le1-a\le C\delta_p\theta,\qquad
a-|b|\ge c\theta/\delta_p,\qquad
\theta\le C\delta_p,\qquad 1-a\le C\delta_p^2 .\tag{7}
$$
事实上两组的 $\|\operatorname{skew}H_{DD}\|_*\ge c p$ 仍由该文独立给出。令 $t_D$ 为相应组的 $a\pm b$，则
$c'\theta^2\le(t_D+2(1-a))(1-a)$，代入第一式即可。$\theta=0$ 时 $a=1, |b|\le1$，式 (7) 仍成立。两种最优值相对降幅都至多 $O(p^{-1-2\xi})$，因为 Frobenius 范数至少为 $\sqrt{2p}\,a$、核范数至少为 $2pa$。

当 $\theta>0$ 且第 $j$ 列在**任一**查询上出现非正分差时，
$$
c\,\theta/\delta_p\le t_D\le \theta\|H_j\|_1
\le\theta\sqrt{2p}\,\|H_j\|_2 .
$$
故这类列都满足 $\|H_j\|_2\ge c'p^\xi$。由[大列估计 (3)](diagonal.md)取 $\tau=\xi/2$，同一矩阵中能出现非正分差的列至多 $O(p^{1-11\xi/10})$。$\theta=0$ 时允许静态端点有零分差，却无任何严格误选。若采用满足 (I) 的实际联合流，$\theta=0$ 的极限有迹 $2p$，故 $I$ 也是最优解。[最大秩定理](max-rank.md)保证 $|b|<1$。直接流在 $\theta=0$ 时选 $I$。所以对两种实际训练，充分晚时所有错误只能出现在上述例外列中。

这给出逐份数据对整个测试立方体的控制。要排除哪怕一个例外列，仍需证明最坏列更小，或证明其中负的部分不足以抵消该组的平均对角元。[随机查询概率](eight.md)则对所有列取并集后控制查询的比例。这两个条件不互相替代。后续用[重抽](promotion.md)和[关联矩阵校正](incidence.md)加强间隔，再控制[最坏列](close.md)，排除了两类最优解上的全部严格误选。

## 6　恒等式复核

在 `review/checks-indep` 中执行 `python3 -IB q101_ridge.py > out/q101_ridge.txt`。[脚本](../checks-indep/q101_ridge.py)在含重边的有理数例子上遍历 128 个行子集，检查支撑与象限一一对应、输入翻转、删一行、目标块 Schur 补、部分迹及式 (5)–(7) 所用的幂次运算。[输出](../checks-indep/out/q101_ridge.txt)记录逐项结果。
