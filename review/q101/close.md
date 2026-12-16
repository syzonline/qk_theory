# Q101　八键时如何从间隔和高斯宽度排除所有测试错误

**结论。** 两组各 $p$ 位，$k=8$。设 $B_p$ 是最大硬行间隔的上界，$W_p$ 是删一列后可行集的高斯宽度主项，精确定义见下。只需
$$
B_p\left(\sqrt p+W_p/\sqrt p\right)=o(1) .\tag{1}
$$
则以趋于 1 的概率，直接解和每个核范数最优解在整个测试立方体上都没有严格误选。只有 $I\pm T$ 可能有平局。在满足 (I) 的实际联合流和直接流上，充分晚时每个测试位的分差都严格为正。完整训练与硬行训练的两种最优解集分别完全相同。这些结论由[投影估计](projected.md)给出的具体幂次和下文的条件推论得到。

## 1　条件与量词

沿用[删列比较](cavity.md)的独立硬行模型、$Y_e,L,\mathcal H$ 和 Frobenius 范数界 $C_0\sqrt p$。第 $j$ 列相邻的全部行记作 $E_j$，两组坐标集记作 $A,B$。取确定的 $B_p>0,W_p\ge0$。假设以趋于 1 的概率，
$$
\sup_{H\in\mathcal H}\min_e Y_e(H)\le B_p .\tag{2}
$$
空集时自动成立。对每个列位置 $j$ 和确定的 $R>0$，记
$$
\begin{split}
\mathcal C_j(R)=\{D:\ &D_j=0,\quad L(D)\le p,\quad \|D\|_F\le C_0\sqrt p,\\
&|\operatorname{tr}D|\le R,\quad
|\textstyle\sum_{i\in U}D_{ii}|\le R\ (U=A,B),\\
&Y_e(D)\ge0\quad(e\notin E_j)\}.
\end{split}
$$
可以再要求未删列的那一组对角总和为零，以及 $\sum_i |D_{ii}|\le C p^{1-\rho/2}$，其中 $\rho$ 取[对角元估计](diagonal.md)式 (2) 的常数。可以在求宽度的目标中去掉对角并给上界加 $O(p)$，因为它的贡献至多 $C_0\sqrt p\,\mathbb E\|\operatorname{diag} Z\|_2=O(p)$。

第二个假设是对于充分大的**一个固定常数** $K$，取 $R_*=K(1+W_p/p)$，以趋于 1 的概率对全部 $j$ 同时有
$$
w_j(R_*):=\mathbb E_Z\sup_{D\in\mathcal C_j(R_*)}\langle Z,D\rangle
\le W_p+o(pR_*) ,\tag{3}
$$
其中 $Z$ 有独立标准正态元素，独立于训练行。这里的 $o(\cdot)$ 对 $j$ 一致。取 $K$ 只需依赖删列比较和下文的绝对常数。若已知对每个固定 $K$ 成立，则不必确定其数值。特别地，右侧若为
$$
W_p+C\log^C(p)\,pR_*/\sqrt{p\eta_p}+O(p)
$$
且 $\eta_p=p^{-a}$、$a<1$ 固定，可把 $O(p)$ 并入 $W_p$，第二项是 $o(pR_*)$。若高斯目标的界先在数据与 $Z$ 的联合分布下以任意多项式精度成立，则对 $2p$ 列取并集和条件 Markov 不等式后，以高概率在每列上均有至少 $3/4$ 的条件成功概率。上确界是 $C_0\sqrt p$-Lipschitz 函数，高斯集中把它转成期望界，仅增加 $O(\sqrt p)$。

## 2　截去高重数边，避免最大重数因子

删列时仍删去整个 $E_j$。在验证该列的长度下界时，每个对端 $l$ 只保留按原编号排列的前 8 行，若不足 8 行则全保留，所得子集记作 $E'_j$。条件在全部端点上，这些行的查询符号仍相互独立，也独立于 $\mathcal C_j(R_*)$。对每个 $j$，$|E'_j|$ 是 $p$ 个独立同分布有界随机变量之和，单项均值为
$$
k_0=\mathbb E\min(8,N)
=8-\tfrac12\mathbb E|N-8|\ge8-\sqrt8/2>6,\qquad N\sim\operatorname{Pois}(8).
$$
由有界独立和尾界和并集界，$\max_j ||E'_j|/p-k_0|$ 依概率趋零。据[单列引理](column.md)式 (1) 取 $k=k_0$，以趋于 1 的概率对全部 $j,H$ 有
$$
cp\|H_j\|_2\le Cp H_{jj}+\sum_{e\in E'_j}(-r_{ej}(H))_+ .\tag{4}
$$

写 $l(e)$ 为 $j$ 的对端。按[删列比较 §2.2](cavity.md)的副本交换、绝对值收缩和高斯比较，给定全部端点及 $E_j$ 之外的行后，
$$
Z'_j=\sup_{D\in\mathcal C_j(R_*)}
\sum_{e\in E'_j}|s_e^\top D_{l(e)}|,
\qquad
\mathbb E[Z'_j\mid\text{保留信息}]\le 8p+C\sqrt 8\,w_j(R_*).
$$
翻转每个独立符号时，函数值正下降量的平方和至多 $32 C_0^2p$。由同一节的单侧熵界，超过上述右侧 $p$ 的条件概率至多 $e^{-cp}$。先对每列使用自己的条件界，再取并集，最后与 (3) 取交，得到
$$
\max_j Z'_j\le C(p+W_p)+o(pR_*).\tag{5}
$$
这样无需在给定所有列的共同宽度事件后假设独立性。

## 3　用一个半径同时控制全部最优解

考虑仅用硬行训练的任一直接或核范数最优解，写 $G=\bar a I+bT+\theta H$、$H\in\mathcal H$，暂设 $\theta>0$。按[删列比较](cavity.md)式 (4)、(18)，对两种目标都成立
$$
u_j:=\|H_j\|_2\le C(1+d_j),\qquad d_j=(u_j-C_2 H_{jj})_+ .
$$
这里 $C_2$ 可直接取 (4) 中两个常数之比。确切地，直接解有 $H_{jj}\le C$，核范数解有 $H_{jj}\le C+C p^{-\xi}u_j$，任一固定 $C_2$ 都可吸收趋零项。由 (4) 和硬行非负性，
$$
u_j\le C+\frac C p\sum_{e\in E'_j}|s_e^\top H_{l(e)}|.
$$
将 $H$ 的第 $j$ 列置零，再除以 $m_j=\max(1,u_j/R_*)$。所得矩阵属于 $\mathcal C_j(R_*)$，因为组内对角总和的变动至多 $|H_{jj}|/m_j$。由 (5) 得
$$
\min(u_j,R_*)=u_j/m_j\le C'(1+W_p/p)+o(R_*).
$$
取 $K>2C'$，即知 $u_j<R_*$。这给出对**所有**最优解同时成立的界
$$
\boxed{\quad \max_j\|H_j\|_2\le K(1+W_p/p).\quad}\tag{6}
$$

因 $\|G\|_*\le2p$，有 $0\le1-\bar a\le\theta B_p/2$。用[硬行间隔比较](ridge.md)式 (7) 的证明，将其中的 $\delta_p$ 换成 $B_p$，得 $t_{\min}=\bar a-|b|\ge c\theta/B_p$。于是每个查询、每一位都有
$$
s_js^\top G_j\ge t_{\min}-\theta\sqrt{2p}\,K(1+W_p/p)>0
$$
只要 (1) 成立。

**最优集完全相同。** 任一合法非硬掩码含 $h\ge3$ 个翻转，两组各至少占一位。令 $u=\theta\sqrt{2p}\max_j\|H_j\|_2=o(t_{\min})$。对每个查询，任一这样的掩码给出的两倍分差至少为
$$
2\bar a+(h-2)t_{\min}-hu
\ge 2-\theta B_p+h(t_{\min}/3-u)>2,
$$
因为 $\theta B_p/t_{\min}\le C B_p^2=o(1)$，这里用 $t_{\min}\ge c\theta/B_p$。若 $\theta=0$，硬行和核范数预算给出 $\bar a=1$、$|b|\le1$，上述第一项与第二项之和至少为 2，无扰动。因而以趋于 1 的概率，两种硬行问题的每个最优解都满足**每一个合法非硬掩码和每一个查询的约束**。无论实际抽到哪些非硬行，两种原问题与相应硬行问题的最优值和最优解集都相等。这里只需[硬行耦合](width-errors.md) §1.1 将共同事件转回原分层抽样，无需对非硬行再次取概率。

同理，两种问题的**所有最优拉格朗日乘子**在每条非硬行上都是零。事实上，$\theta>0$ 时每个非硬约束都严格松弛，$\theta=0$ 时可用 $I$ 这个在所有非硬约束上都严格松弛的共同最优解。原问题有严格可行点 $2I$，故任一对偶最优解和该原始最优解满足互补松弛。两种目标各自的对偶最优集也就只相差为新增行补零。

若 $\theta=0$，直接解必为 $I$，核范数解在 $I+bT$、$|b|\le1$ 上，且 $I$ 也最优，此时[满秩选解](full.md)排除满足 (I) 的联合流选择端点。有限测试集上的严格正分差传给充分晚的轨迹。

## 4　幂次

按[投影估计](projected.md)取 $B_p=p^{-0.677}$。在 (2) 中，只需对 $H\in W,\ \|H\|_F\le C_0\sqrt p$ 最大化 $\lambda\in[0,1]$、约束 $Y_e(H)\ge\lambda$，这个域涵盖所需候选。对删列后的高斯目标，在每组对角总和绝对值至多 $R=p^{0.165}$ 时，高概率上界为
$$
p^{1.163}+p^{0.841}R=p^{1.163}+p^{1.006}.
$$
这是 §1 所需的条件期望界。取 $W_p=2p^{1.163}$，对任一固定 $K$，都有 $R_*=K(1+W_p/p)\le R$ 对充分大的 $p$ 成立。由可行集包含即得 (3)。于是
$$
\max_j\|H_j\|_2=O(p^{0.163}),\qquad
\frac{\theta\sqrt{2p}\max_j\|H_j\|_2}{t_{\min}}
=O(p^{0.5+0.163-0.677})=O(p^{-0.014}).
$$

一般地，若 $B_p=\widetilde O(p^{-a})$、$W_p=\widetilde O(p^w)$，只需 $a>1/2$ 且 $w<a+1/2$。若取 $w=3/2-a/2$，则所需幂次为 $1-3a/2<0$。在 $a=2/3$ 处，(1) 仍允许用乘积上的任意趋零因子完成证明。单凭 $B_p\le p^{-2/3+\epsilon},W_p\le p^{7/6+\epsilon}$ 代入仅给 $O(p^{2\epsilon})$，无法据此判定符号。

## 5　更强的定量结论

[投影估计 §4](projected.md)将参数改为 $\eta=p^{-3/4},\ \beta=p^{-1/2},\ L=\log^3p$。这里 $L$ 是该文的正弦频率。该文给出
$$
B_p=\widetilde O(p^{-3/4}),\qquad
w_j(R)\le\widetilde O(p^{9/8}+p^{7/8}R).
$$
仍取 $R=p^{0.165}$，第二项幂次 $7/8+0.165=1.04<9/8$，所以可以取 $W_p=\widetilde O(p^{9/8})$，且 $K(1+W_p/p)\le R$。下文的界以趋于 1 的概率对两种问题的所有最优解同时成立。

对 $\theta>0$，由 (6) 和 $c\theta/B_p\le t_{\min}\le1$，
$$
\max_j\|H_j\|_2\le\widetilde O(p^{1/8}),\qquad
\theta\le\widetilde O(p^{-3/4}),\qquad
0\le1-\bar a\le\theta B_p/2\le\widetilde O(p^{-3/2}).\tag{7}
$$
记 $t_j=\bar a+bT_{jj}$，$e_j$ 是第 $j$ 个坐标向量。由 $\|H\|_F\le C_0\sqrt p$ 和 (7)，
$$
\begin{aligned}
\|G-\bar a I-bT\|_F&\le\widetilde O(p^{-1/4}),&
\max_j\|G_j-t_je_j\|_2&\le\widetilde O(p^{-5/8}),\\
\max_{j,s}|s_js^\top G_j-t_j|
&\le\theta\sqrt{2p}\max_j\|H_j\|_2
\le t_{\min}\,\widetilde O(p^{-1/8}).
\end{aligned}\tag{8}
$$
直接解有 $b=0$，核范数解由[删列比较](cavity.md)式 (17) 有 $t_{\min}\ge c>0$。因此两种解在 $\theta>0$ 时的**最小单比特两倍分差都至少为正常数**。当 $\theta=0$ 时取扰动项为零，$\bar a=1$ 且 (8) 中各个偏差精确为零。核范数最优集含端点时，最小分差没有一致的正下界。

令 $F_*,N_*$ 分别为最小 Frobenius 范数和最小核范数。对任意 $G$ 都有 $\|G\|_F\ge\sqrt{2p}\,\bar a$ 和 $\|G\|_*\ge2p\bar a$。结合 $I$ 可行和 (7)，
$$
0\le 1-\frac{F_*}{\sqrt{2p}}\le\widetilde O(p^{-3/2}),\qquad
0\le 1-\frac{N_*}{2p}\le\widetilde O(p^{-3/2}).
$$
也即绝对降幅分别为 $\widetilde O(p^{-1})$ 和 $\widetilde O(p^{-1/2})$。

## 6　有限代数复核

在 `review/checks-indep` 运行 `/usr/bin/python3 -IB q101_cavity.py > out/q101_cavity.txt`。[脚本](../checks-indep/q101_cavity.py)的 `check_transfer` 用分数检查 §4–5 的幂次，再用以下八位例子复核删列缩放、非硬掩码和对偶乘子。

令 $S$ 是组内相邻两位互换的置换阵，$H=S/2$，取 $G=I+T/4+S/16$。每组按 $0,1,2,3$ 编号。每个查询只考虑从第一组 $i$ 到第二组 $i$ 或 $i+1\pmod 4$ 的八个跨组对，保留 $Y_e(S)=0$ 的行。每个查询至多选八条硬行，名额可用非硬掩码补齐。

$G$ 对称正定，核范数等于迹 8。对约束 $Y_e\ge2$ 的每一条已选硬行取乘子 $1/256$，其加权矩阵恰为 $I$，故 $G$ 核范数最优，$I$ 对核范数和平方 Frobenius 范数的一半都最优。取 $R_*=1/4$ 检查各列缩放后的对端分差，再遍历 53,504 个非硬测试约束。$G$ 的最小两倍分差超过 2 达 $9/16$，$I$ 也处处严格满足这些约束。[输出](../checks-indep/out/q101_cavity.txt)记录这份确定样本上的核对，抽样概率由前五节证明。

## 7　硬行抽样率的局部变动

上述高概率事件还允许有限的非均匀性。保留独立 Poisson 计数和条件均匀查询，把每对端点的平均硬行数从 8 改为 $8+\delta_{ij}\ge0$，其中 $\sum_{ij}\delta_{ij}^2\le C$。以原模型为基准，新模型的似然比为
$$
\Lambda=\prod_{ij}e^{-\delta_{ij}}(1+\delta_{ij}/8)^{N_{ij}},\qquad
\mathbb E_8\Lambda^2=\exp\left(\sum_{ij}\delta_{ij}^2/8\right).
$$
第二式由 $\mathbb E_8 x^{N_{ij}}=\exp(8(x-1))$ 逐项相乘。若所有硬行满足本文结论的事件为 $\mathcal E$，则新模型下 $\Pr(\mathcal E^c)\le e^{C/16}\Pr_8(\mathcal E^c)^{1/2}\to0$。这包括平均数 $8+c/p$，$c$ 是任意固定实数。这里变动的是每对端点在全部查询中的平均出现次数。每查询抽取的固定负键数仍按整数讨论。
