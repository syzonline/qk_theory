# Q101　属性组变宽时，每个查询需要多少个负键

**每组 $p$ 位、全部 $4^p$ 个查询都参与训练时，常数个负键就能以高概率恢复总体最优解集。** 更强的[定理 W](groups.md)已把充分条件推进到 $k\ge9$。本页保留另一条较短的证明，给出任何固定整数 $k\ge26$ 都充分，失败概率为 $e^{-\Omega_k(p)}$。这个上界还保证两种范数的所有最优解都没有严格单比特误选。[小样本下界](width-lower.md)讨论哪些 $k$ 无法恢复总体解集。两个结果只涉及属性组宽度，头宽未参与抽样。每查询的样本数是常数，训练比较总数仍为指数级。

这是 $p\to\infty$ 的解析结论。对 $p=4$ 的固定规模，请使用[八位风险表](risk.md)和[八位确定性界](sampling.md)。不能把下文的充分常数作为八位问题的最小阈值，也不能把恢复失败视为有误选。

## 1　只看最难层

沿用[抽样定理 1](sampling.md)。两组各 $p\ge2$ 位，$d=2p$，每个查询独立从 $M=(2^p-1)^2$ 个掩码中均匀无放回取 $k$ 个。硬掩码只在每组各翻一位，共 $p^2$ 个。设 $T=\operatorname{diag}(I_p,-I_p)$，$W=\{I,T\}^\perp$。令 $s$ 均匀取全部符号，$i,j$ 分别在两组均匀取一位，三者独立。用两倍训练行和对应线性形式
$$
X=s(s_i e_i+s_j e_j)^\top,\qquad
Y_G=\langle X,G\rangle=s_i s^\top G_i+s_j s^\top G_j ,
$$
其中 $G_i$ 表示第 $i$ 列。对 $G\in W$，两组分别有对角和为零，故 $\mathbb E Y_G=0$。若每个非零 $G\in W$ 在抽中硬行中都有 $Y_G<0$ 的一项，则投影硬行凸包以 0 为 $W$ 中的内点。按八位情形相同的对偶与等号证明，$G_F=I$，核范数最优集恰为 $\{I+bT:|b|\le1\}$。该内点性质在增加行时保持。

**从分层抽样到独立硬行。** 取 $N\sim\operatorname{Pois}(n)$，$n=kp^2$，独立抽取 $N$ 条上述硬行。每个查询的出现次数独立且均服从 $\operatorname{Pois}(n/4^p)$，给定次数后硬边独立均匀。原训练中任一查询至少抽到一条硬边的概率不小于
$$
1-(1-p^2/M)^k\ge1-\exp(-n/4^p).
$$
因此可以逐查询耦合，在 Poisson 计数为正时让第一条硬边也出现在原样本。具体地，先耦合两个存在事件，再按各自条件分布抽实际硬边数。双方都有硬边时共享一条均匀硬边，其余按条件补齐，原始掩码子集分布不变。某查询出现两次以上的概率合计至多 $n^2/(2\cdot4^p)$，由碰撞对的期望得到。除去这个事件，所有独立硬行都是原始行。因此证明独立样本的结论即可。

## 2　用总体一阶矩归一化

定义
$$
J(G)=p\,\mathbb E|Y_G|,\qquad L(G)=\sum_l\|G_l\|_2 .
$$
下面用到
$$
\frac{1-1/p}{2\sqrt3}L(G)\le J(G)\le L(G),\qquad
\mathbb E Y_G^2\le 2L(G)^2/p. \tag{1}
$$
上界来自每列的二阶矩及三角不等式。为证下界，固定 $i,j$，令 $u=s_i s_j$、$v=(s_i s_l)_{l\ne i,j}$，它们为独立均匀符号。记 $g_i=G_i|_{\{i,j\}^c}$，$g_j$ 同理。于是
$$
Y_G=G_{ii}+G_{jj}+u(G_{ji}+G_{ij})+\langle v,g_i+u g_j\rangle . \tag{2}
$$
对任意 $Z=b+\langle v,x\rangle$，展开有 $\mathbb E Z^4\le3(\mathbb E Z^2)^2$，故 $\mathbb E|Z|\ge\sqrt{b^2+\|x\|^2}/\sqrt3$。再用向量范数的凸性对 $u$ 平均，保留 $G_{ii}+G_{jj}$ 和 $g_i$。把 $g_i$ 缺失的坐标补零，对 $j$ 平均。$G_{jj}$ 均值为零，$G_i$ 的每个非对角坐标至少保留 $1-1/p$ 的比例。故 $\mathbb E(|Y_G|\mid i)\ge (1-1/p)\|G_i\|/\sqrt3$。交换组再取两界的均值得 (1)。

记 $\mathcal C=\{G\in W:J(G)=1\}$，为紧集，$L(G)\le4\sqrt3$。由于均值为零，$\mathbb E(-Y_G)_+=1/(2p)$。欲证
$$
Z_N=\min_{G\in\mathcal C}\sum_{r=1}^N(-Y_{r,G})_+>0.
$$

## 3　随机列和在对偶范数下的界

设 $m=c p^2$，其中 $c>0$ 固定，$N_m\sim\operatorname{Pois}(m)$。令 $S$ 为以下两种和之一
$$
S=\sum_{r=1}^{N_m}X_r-m\,\mathbb E X,\qquad
S=\sum_{r=1}^{N_m}\varepsilon_r X_r
$$
其中 $\varepsilon_r$ 是另取的独立均匀符号。证明
$$
\boxed{\quad
\mathbb E\sup_{G\in\mathcal C}\langle S,G\rangle
\le(\sqrt\pi+o(1))\sqrt{2m}.
\quad} \tag{3}
$$

### 3.1　列向量近于正交

取 $H=S/\sqrt{2m}$。以趋于 1 的概率，以下三项同时成立，所有误差均为一致的 $o(1)$，
$$
\max_l\|H_l\|\le1+o(1),\quad
\max_{l,r}|H_{lr}|=o(1),\quad
\max_{i\ne j}|\langle H_i,H_j\rangle|=o(1). \tag{4}
$$
这里概率可加强为任意多项式阶的尾界。先给定所有边的标号。各列出现次数 $D_l$ 边际为 $\operatorname{Pois}(cp)$，任一指定跨组边的出现次数为 $\operatorname{Pois}(c)$。用指数矩和并集界，除超多项式小概率外，$\max_l|D_l-cp|\le p^{2/3}$ 且单边重数至多 $p^{1/4}$。

固定一列，去掉对角元，每个坐标是 $D_l$ 个独立均匀符号之和，不同坐标独立。因为给定边标号，每个查询的 $(s_l s_j)_{j\ne l}$ 是均匀符号向量，额外的整行符号也不改变其分布。因此未归一化各坐标绝对值以高概率至多 $p^{2/3}$。对角元在第一种和中为 $D_l-cp$，第二种和中也是符号和。列范数的上界可由高斯积分直接得到。若 $x$ 是去掉对角元的未归一化列，$g$ 为标准高斯向量，则对 $0<t<1/2$，
$$
\mathbb E e^{t\|x\|^2/D_l}=
\mathbb E_{g,x}e^{\sqrt{2t/D_l}\langle g,x\rangle}
\le\mathbb E_g e^{t\|g\|^2}=(1-2t)^{-(2p-1)/2}.
$$
这里使用 $\cosh y\le e^{y^2/2}$。取 $t$ 为 $p^{-1/4}$ 的小常数倍，即得平方范数不超过 $(1+p^{-1/4})(2p-1)D_l$，失败概率 $e^{-\Omega(\sqrt p)}$。

对任意一对列，删去对角坐标及二者共享的样本。删除的每个共享样本在 $H$ 的每列中贡献范数至多 $\sqrt{2p}/\sqrt{2m}$，合计 $O(p^{-1/4})$。余下两列条件独立，给定其中一列且其范数至多 2，另一列与它的内积有方差参数 $O(1/p)$ 的次高斯界，仍由符号指数矩得出。对所有列对取并集得 (4)。在例外事件上，$\max_l\|H_l\|\le\|H\|_F$，且 $\mathbb E\|H\|_F^2=2p$，故其期望贡献为 $o(1)$。

### 3.2　将随机线性泛函放回总体测试

先固定满足 (4) 的 $H$，对一条新的均匀硬行用 (2)。记 $h_i,h_j$ 为 $H_i,H_j$ 同样删去 $i,j$ 两个坐标后的向量。由 (4)，可选 $b_p=\sqrt2+o(1)$ 使全部
$$
w=(h_i+u h_j)/b_p
$$
满足 $\|w\|\le1$ 及 $\max_l |w_l|=o(1)$。固定任意 $\delta>0$。以独立标准正态变量 $g$ 平滑符号，令
$$
F_w(v)=\mathbb E_g\operatorname{sign}
\left(\langle w,v\rangle+\sqrt{1+\delta^2-\|w\|^2}\ g\right).
$$
它为奇函数且绝对值至多 1。一致地有
$$
\left\|\mathbb E_v[v F_w(v)]-\frac{\sqrt{2/\pi}}{\sqrt{1+\delta^2}}w\right\|_2=o_\delta(1). \tag{5}
$$

**式 (5) 的验证。** 写 $f(t)=2\Phi(t/\sqrt{1+\delta^2-\|w\|^2})-1$，$\Phi$ 为标准高斯分布函数。前四阶导数以只依赖 $\delta$ 的常数为界。先对 $v_l$ 平均，目标的第 $l$ 个坐标为
$w_l\mathbb E f'(\sum_{j\ne l}w_jv_j)+O_\delta(|w_l|^3)$。在后一个期望中逐项将符号替换为独立标准高斯。对 $f'$ 在其余项之和处展开至二阶，前两矩相同，累积误差至多 $O_\delta(\sum_j |w_j|^3)=o_\delta(1)$。高斯卷积后的导数均值为 $\sqrt{2/\pi}/\sqrt{1+\delta^2-w_l^2}$。逐坐标误差是 $o_\delta(1)|w_l|$，故得到欧氏范数的误差控制。

由 $\mathbb E_v F_w=0$，用 $|Y_G|\ge F_w(v)Y_G$，再对 $u$ 平均消去交叉项。最后平均 $i,j$，得到
$$
\begin{aligned}
J(G)&\ge
\frac{\sqrt{2/\pi}}{b_p\sqrt{1+\delta^2}}\,
p\,\mathbb E_{i,j}\big[\langle g_i,h_i\rangle+\langle g_j,h_j\rangle\big]
-o_\delta(1)L(G)\\
&=\frac{\langle H,G\rangle}{\sqrt{\pi(1+\delta^2)}}-o_\delta(1)L(G).
\end{aligned}
$$
还原每列中删掉的两个坐标时误差由 $\max_{l,r}|H_{lr}|$ 和 $L(G)$ 控制。由 (1)，在 $\mathcal C$ 上 $L(G)$ 一致有界。取上确界，再取期望，先令 $p\to\infty$、再令 $\delta\downarrow0$，证明 (3)。

## 4　同时处理随机符号与随机边

仅用通常的对称化和收缩不等式可以得到常数级充分界。这里保留每条硬行的一次独立符号，把常数减至 $8\pi$。欲证
$$
\mathbb E Z_N \ \ge\ \frac n{2p}-(\sqrt{2\pi}+o(1))\sqrt n. \tag{6}
$$
对任意一条行，用 (2) 写
$$
Y_G=d_G+\varepsilon x_G,\quad d_G=G_{ii}+G_{jj}+u(G_{ji}+G_{ij}),\quad
x_G=\langle v,g_i+u g_j\rangle .
$$
$\varepsilon$ 为额外独立均匀符号，$v$ 与 $\varepsilon v$ 同分布，故这是同一个抽样模型。下面在单行上省略下标 $G$。

**稀疏部分。** 对均值 $O(p^2)$ 的 Poisson 组，$\mathbb E\sup_{\mathcal C}|\sum d_G|=o(p)$。对角项先减去各坐标的平均出现次数乘以 $G_{ii}$，因 $\operatorname{tr}G=0$ 总和不变。按 §3.1，最大计数偏差不超过 $p^{2/3}$，每个非对角坐标的绝对系数不超过 $p^{1/4}$。因此系数矩阵每列的范数至多 $p^{2/3}+\sqrt p\,p^{1/4}=o(p)$，再用 (1)。例外事件由 Poisson 二阶矩与尾界控制。若每项另乘一个独立均匀符号，结论也成立，此时对角系数直接用符号和的界。组的均值系数只要固定即可。

由 $2(-Y)_+=|Y|-Y$ 与 $\mathbb E|Y|=1/p$，
$$
n/p-2\mathbb E Z_N
=\mathbb E\sup_{G\in\mathcal C}
\big[n\mathbb E|Y_G|-\sum |Y_{r,G}|+\sum Y_{r,G}\big].
$$
去掉末项中的 $\sum d$ 只需加 $o(p)$。用一组独立、均值同为 $n$ 的 Poisson 行替换 $n\mathbb E|Y_G|$，每行对其 $\varepsilon$ 先作平均，得 $\max(|x|,|d|)$。先取上确界再取新样本期望只会增大上界。两组合并后总行数为 $\operatorname{Pois}(2n)$，每行来自哪组的标记为独立公平硬币。将原组的独立符号与组别标记一并保留到上确界内，就得到每行等概率选取下列四个函数之一，
$$
g_1=x-|x+d|,\quad g_2=-x-|x-d|,\quad
g_3=g_4=\max(|x|,|d|).
$$

**四项收缩。** 设任意 $0<\rho<1$，用以下随机线性函数 $L$ 代替这一行。取 $\zeta$ 在 $2,0,0,-2$ 四个位置上等概率取值。以概率 $1-\rho$ 用 $\zeta x/(1-\rho)$，以概率 $\rho$ 用 $\zeta d/\rho$，均与其他随机数独立。对其他行决定的任意连续函数 $f(G)$，有
$$
\frac14\sum_{i=1}^4\sup_G[f(G)+g_i(x_G,d_G)]
\le \mathbb E_L\sup_G[f(G)+L(G)]. \tag{7}
$$

证明时取左侧各项极大点 $G_i$，记 $x_i,d_i$ 为其坐标。将四个 $d_i$ 改为共同的中位数，因每个函数对 $d$ 是 1-Lipschitz，代价至多 $2(\max d_i-\min d_i)$。固定共同 $d$ 时，四项在相同 $x$ 上和为零，且关于 $x$ 的导数正部之和处处至多为 2，有限个折点除外。这可在 $x<-|d|,\ |x|<|d|,\ x>|d|$ 三个区间上直接计算。由 $\min x_i$ 向每个 $x_i$ 积分，得
$$
\sum_i g_i(x_i,d_i)\le
2(\max x_i-\min x_i)+2(\max d_i-\min d_i).
$$
在右侧选 $x$ 的情形，给最大 $x_i$ 分配 $+2$、最小的分配 $-2$，其余分配 0，用各 $G_i$ 处的值给出对应上确界的下界。选 $d$ 的情形改按 $d_i$ 分配。四个 $f(G_i)$ 的合计保持不变，得到 (7)。

逐行用 (7) 替换。独立稀释后，$x$ 部分是均值 $(1-\rho)n$ 的 Poisson 组，乘独立均匀符号及 $2/(1-\rho)$。$d$ 部分在固定 $\rho$ 下只贡献 $o(p)$。把带符号的 $x$ 换为带符号的完整行同样只损失 $o(p)$，因为 $x$ 本来就是 $Y$ 去掉 $d$ 后的对称部分。故由 (3)
$$
n/p-2\,\mathbb E Z_N
\le\frac{2}{1-\rho}(\sqrt{\pi}+o(1))\sqrt{2(1-\rho)n}+o(p).
$$
固定 $k$，先令 $p\to\infty$、再令 $\rho\downarrow0$，得到 (6)。

**这条收缩路线的限制。** 即使 $d=0$，要求一个线性替代 $L=M x$ 对所有 $f$、所有候选坐标都满足 (7)，也必须有 $\mathbb EM^2\ge2$。取单点问题得 $\mathbb EM=0$。取 $x\in\{0,1\}$，$f=tx$，$t\ge0$，得 $\mathbb E(-M-t)_+\ge(2-t)_+/4$。取 $x\in\{0,-1\}$ 及 $f=-tx$ 得 $\mathbb E(M-t)_+\ge(2-t)_+/4$。两边加和积分即得结论。因而在这一逐行替换中，主项的方差系数已经取到极限。它没有给出实际问题的必要常数。

## 5　从期望到失败概率

取 $k>8\pi$，因 $n=kp^2$，式 (6) 使 $\mathbb E Z_N\ge c_k p$，某个 $c_k>0$，对充分大 $p$ 成立。记 $\mu_m=\mathbb E Z_m$ 是恰有 $m$ 条独立硬行时的期望。添加一行后，代入原极小点得
$$
0\le\mu_{m+1}-\mu_m\le1/(2p).
$$
于是 $\mu_m\ge\mathbb E Z_N-(|m-n|+\sqrt n)/(2p)$。取 $|m-n|\le c'_k p^2$ 且 $c'_k$ 充分小，则 $\mu_m\ge c_k p/2$，区间外的 Poisson 概率为 $e^{-\Omega_k(p^2)}$。

固定以上 $m$。逐行揭示抽样，令 $D_r=\mathbb E[Z_m\mid\mathcal F_{r-1}]-\mathbb E[Z_m\mid\mathcal F_r]$。以下两个单侧条件是关键，
$$
D_r\le1/(2p),\qquad
\mathbb E[D_r^2\mid\mathcal F_{r-1}]\le96/p .
$$
确实，将第 $r$ 行独立重抽。在旧样本极小点 $G$ 上评估新样本，极小值的增加不超过 $(-Y_{\rm new,G})_+$，它对新行的条件均值为 $1/(2p)$，给出第一式。第二式用条件方差等于独立两份之差平方期望的一半。共享未来各行后用 Jensen 不等式，交换新旧行使该上界等于差的正部平方期望，再用 (1) 及 $L(G)\le4\sqrt3$。这里极小点可在各个有限离散样本上预选，所以可测。

对充分小的固定 $t>0$，$e^{tD_r}\le1+tD_r+t^2D_r^2$。逐次条件期望给出
$$
\Pr[Z_m=0]\le\exp[-t\mu_m+96mt^2/p]=e^{-\Omega_k(p)}
$$
其中 $t$ 依 $k$ 选取。再合并 Poisson 行数与 §1 的碰撞界，即得任意固定 $k\ge26$ 的结论。以逐查询前缀同时耦合，$k=26$ 的成功也保证所有更大 $k$ 成功。若记 $r_p(k)$ 为硬行投影未在 $W$ 中正包围零点的概率，[补齐论证](sampling.md)同样给出
$$
r_p(k)\le r_p(26)^{\lfloor k/26\rfloor}
\le \exp[-c\,p\,\lfloor k/26\rfloor],\qquad 26\le k\le M
$$
对某个绝对常数 $c>0$ 和充分大的 $p$ 成立。这是两种最优解任一严格误选概率及每项平均误选率的共同上界。

## 6　有限代数核对

[脚本](../checks-indep/q101_width.py)和[输出](../checks-indep/out/q101_width.txt)核对四项收缩的六个线性区域、对偶常数的整数分界、$p=2,3$ 上全部硬行的展开与三位翻转的计数、[两列分离](separate.md)中调和平均的系数及[临界档](critical.md)的误差幂次。运行时在 `review/checks-indep` 执行 `python -IB q101_width.py > out/q101_width.txt`。这些有限核对不涉及渐近概率极限，后者由各页的证明给出。
