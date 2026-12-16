# Q101 与 Q21　有限样本何时改变早期误选

**同一批训练行有两种不同的极限。** 取原试点的 128 份训练集，把两个因子初值一起缩小，观察两种流首次达到同一小进度时的符号。联合流每份至少错 744 项，直接流全对。若固定存档初值而让训练持续下去，$k=16$ 时两条流最终都全对。[首达定理](start.md)与[晚时定理](README.md)取的极限次序不同。下文还说明抽样方差怎样进入两种早期规律的过渡。

## 1　固定原试点数据，改变初始化尺度

使用平均损失。以 $n=256k$ 记行数，$M=F(0)=\sum_{i=1}^n X_i/(2n)$，奇异值 $\lambda=\lambda_1>\lambda_2$，单位奇异向量为 $u,v$，$Mv=\lambda u$。令 $g=1-\lambda_2/\lambda$。每种初值 $\overline W=[\overline U,\overline V]$ 取[存档](../checks-indep/out/q101_inputs.npz)各中心的半径 $10^{-9}$ 邻域。实际初值为 $\sigma\overline W$，直接流从相同乘积出发。这里 $\sigma$ 是额外的整体缩放。

**定理。** 对原 32 个种子、每个 $k=1,2,4,16$ 和四种初值，在首次达到 $\alpha=\operatorname{tr}G/8=\tau$ 时，只要 $\tau\to0$、$\sigma^2/\tau\to0$，充分靠后就有下表的精确计数。每档每种初值单独计，总分母 65,536。一个显式充分条件是
$$
0<\tau\le10^{-15},\qquad
(\sigma^2/\tau)^{g/2}\le10^{-11}. \tag{1}
$$
这个界用于给出可核查的非空区域。它很保守，尤其小谱隙时，不用于预测 $\sigma=1$ 的实际数字。

| $k$ | 32 份中最小相对谱隙的下界 | 联合严格误选总数 | 联合每份范围 | 直接误选总数 |
|---:|---:|---:|---:|---:|
| 1 | 0.00489349 | 25,104 | 756–840 | 0 |
| 2 | 0.00499020 | 25,480 | 756–848 | 0 |
| 4 | 0.00680945 | 25,196 | 744–832 | 0 |
| 16 | 0.00036770 | 25,328 | 748–840 | 0 |

**为何至少 744 项。** 早期主项是正倍数的 $uv^\top$。若所有测试均无平局，对固定查询 $s$，整个输出的符号向量只能在 $\operatorname{sign}v$ 和它的相反数中二选一。因此该查询至少错 $(8-|\sum_j s_j\operatorname{sign}v_j|)/2$ 项。对全部符号求和，恰为 744。该下界只需方向秩一和没有平局。

### 1.1　如何检验谱隙与测试

[逐份证书](../checks-indep/out/q101_start.csv)和[汇总](../checks-indep/out/q101_start.txt)验证
$$
\begin{gathered}
\lambda>0.1,\quad 0.12<\operatorname{tr}M/8<0.14,\quad
u^\top v>0.98,\qquad
\|\overline W\|_F<2,\quad
\|\overline W\binom u v\|>0.34,\\
\min_{s,j}|s^\top u\,v_j|>10^{-6},\qquad
\min_{s,j}s_j(s^\top M)_j>0.048 .
\end{gathered} \tag{2}
$$
为使奇异向量符号也有精确含义，取 $J=\bigl(\begin{smallmatrix}0&M\\M^\top&0\end{smallmatrix}\bigr)$。对于近似堆叠向量 $x$ 计算 Rayleigh 商 $r$ 及 $\epsilon=\|Jx-rx\|/\|x\|$。用[正定验证](gap.md)确认某个 $b<r-\epsilon$ 满足 $bI-J+rxx^\top\succ0$。于是第二大特征值至多为 $b$，而 $\lambda\in[r,r+\epsilon]$。第二个近似向量给出一个完全低于 $b$ 的残差区间，这个区间的下端又下界第二大特征值。由在 $x$ 中分离首特征方向，其余分量的相对长度至多 $\epsilon/(r-b)$。把真首特征向量放大到 $\sqrt2$，选取适当符号，与 $x$ 的距离至多
$$
|\|x\|-\sqrt2|+2\epsilon/(r-b)<10^{-8}.
$$
在每个分量加上这个半径，再以球算术验证 (2)。两列的同时反号不改变任何判据。脚本还逐个判定全部 $(s,j)$ 的乘积符号。

### 1.2　把符号转移到非线性轨迹

给出独立的常数。$\|X_i\|_F\le4$ 且 logistic 权重导数的绝对值至多为 $1/4$，所以 $\|F(G)-M\|_F\le4\|G\|_F$。联合流对线性系统 $W'=WJ$ 的扰动范数至多 $2\|W\|_F^3$。记 $a(t)=\sigma e^{\lambda t}$，在 $a(t)^2\le512\tau$ 上由连续延拓有
$$
\|W(t)\|_F\le3a(t),\qquad
\|W(t)-\sigma\overline W e^{tJ}\|_F\le270a(t)^3 .
$$
事实上在第一界成立时，Duhamel 积分至多为 $54a(t)^3/(2\lambda)$。结合初始范数和 (1) 可严格改进第一界。于是若 $a(t)^2\in[\tau,512\tau]$，记 $P$ 为 $J$ 的首特征投影，
$$
\|W(t)/a(t)-\overline W P\|_F
\le 2(\sigma^2/\tau)^{g/2}+270\cdot512\tau < 2\cdot10^{-10}.
$$
$\overline W P$ 的乘积是 $\|\overline W\binom u v\|^2 uv^\top/4$。按 $a(t)^2$ 归一化后的乘积误差小于 $10^{-9}$，每个双倍测试分差误差小于 $3\cdot10^{-9}$，由 (2) 符号全部固定。归一化迹除以 8 严格大于 $1/400$，故在区间右端实际进度已经越过 $\tau$。在 $a(t)^2<\tau$ 时，$\alpha(t)\le\|W(t)\|_F^2/16<\tau$。这保证首次到达在受控区间内。

直接流满足 $\|F(G)\|_F\le4$ 和 $\|G(0)\|_F\le2\sigma^2$，故 $\|G(t)-tM\|_F\le2\sigma^2+8\sigma^2t+8t^2$。由 (1)–(2)，首次到达在 $[\tau,16\tau]$ 内，且整个区间上每项测试严格为正。证毕。

## 2　抽多少样本才能保留总体的早期规律

下面明确改变抽样规模。固定八位和 $1\le k<225$，对每个查询独立重复 $b$ 轮、每轮无放回地均匀抽 $k$ 个负键。跨轮允许重复。原任务对应 $b=1$。设
$$
N=256 b k\frac{224}{225-k},\qquad
L=\log(\tau/\sigma^2),\quad f=2/15 .
$$
令 $b\to\infty,\ \tau\to0,\ \sigma^2/\tau\to0$。取与样本独立的固定初值方向 $\overline W$，要求 $Z_0=(\overline U+\overline V)/2\ne0$。记 $\mathcal N(H)=8H/\operatorname{tr}H$。在首次达到小进度 $\tau$ 时有以下分布极限。直接流的 $G/\tau$ 总趋于 $I$。

| 相对尺度 | 联合流 $G/\tau$ 的极限 |
|---|---|
| $L/\sqrt N\to0$ | $\mathcal N(Z_0^\top Z_0)$ |
| $L/\sqrt N\to\ell\in(0,\infty)$ | $\mathcal N(e^{\ell D/(2f)}Z_0^\top Z_0 e^{\ell D/(2f)})$ |
| $L/\sqrt N\to\infty$ | $8uu^\top$，$u$ 是 $D$ 的最大特征值单位向量 |

这里 $D$ 是下文确定的非退化对称高斯矩阵。首行在独立各向同性高斯初值下给出[Wishart 误选率](start-risk.md)。末行的秩一极限几乎必然无平局，因而达到至少 744 项严格误选的概率趋于 1。对固定 $k=225$，没有采样波动，只有首行。这个过渡给出影响初期匹配的样本尺度，与静态间隔的 5% 阈值使用不同判据。

**证明。** 均匀掩码的单组均值为 $8/15$。其协方差 $\Sigma$ 在组内对角为 $56/225$，非对角为 $-4/225$，跨组为零，故 $\lambda_{\min}(\Sigma)=44/225$。对固定 $s$，无放回的样本均值协方差是 $\Sigma(225-k)/(224 k)$，由两个不同位置的协方差为 $-\Sigma/224$ 直接得到。$M=(4n)^{-1}\sum_{s,m}s(s\odot m)^\top$。对轮次使用固定维数中心极限定理，$\sqrt N(M-fI)$ 趋于中心高斯矩阵 $Z$，其对称部分 $D=\operatorname{sym}Z$ 在任一对称矩阵 $H$ 上满足
$$
\operatorname{Var}\langle H,D\rangle
=\frac1{16}\mathbb E_s\, z(H,s)^\top\Sigma z(H,s),\qquad
z_j(H,s)=s_j(s^\top H)_j .
$$
由于 $\mathbb E_s\|z(H,s)\|^2=\|H\|_F^2$，方差在对称空间上正定。因而 $D$ 几乎必然有简单谱、首向量不落在任何预定的真子空间内。后一点也可将其分布与有处处正密度、首向量均匀的正交不变高斯系综比较。

对 $M$ 作极分解，正定因子的一阶项是 $\operatorname{sym}(M-fI)$。在前两种情形用[首达定理](start.md)的近标量公式和连续映射即可。第三种情形，$\sqrt N(\lambda_1-\lambda_2)$ 依分布趋于 $D$ 的最大与次大特征值之差，严格为正。首对左右奇异向量极限均为 $u$，取任意共同符号。故 $L(\lambda_1-\lambda_2)\to\infty$ 依概率成立。首模态投影长度的极限为 $\sqrt2\|Z_0u\|$，几乎必然为正。在它有固定正下界、$\lambda_1$ 接近 $f$ 的事件上，§1.2 的连续延拓与谱隙估计对该族一致成立，常数可依赖这个下界。最后让下界降至零，得到末行。$u$ 与任一坐标轴及任一测试符号向量正交的概率均为零，故符号结论成立。

## 3　秩一不能分离训练集，因此还要等待下一方向

**训练延迟定理。** 固定 §1 的任一训练集、初值球和常数 $\eta>0$，令 $T_\eta$ 为所有训练分差首次都不小于 $\eta$ 的时间，未达到时定义为 $+\infty$。仍以平均损失计时。则
$$
T_\eta^{\rm direct}=O(1),\qquad
\liminf_{\sigma\downarrow0}
\frac{T_\eta^{\rm joint}}{\log(1/\sigma)}
\ \ge\ \frac1{\lambda}+2g .
$$
首项是首奇异方向达到常数量级的时间系数。附加项为正，需要产生足够大的其余方向才能分离全部训练行。此下界涉及训练分差，不直接给出测试误选消失的时刻。

### 3.1　排除秩一严格分离

写 $2X=sa^\top$，$a=s\odot m$。如果 $xy^\top$ 可以分离，则每行 $\operatorname{sign}(s^\top x)=\operatorname{sign}(a^\top y)\ne0$。不等式严格，故可微扰使 $x,y$ 的各坐标都非零。先考虑 $k=1$。同时改变 $s,a$ 的符号不改变矩阵。把两种符号都加入后，每个查询 $s$ 恰有两个掩码，允许相同。

固定 $y$ 的坐标符号，同时反转 $x,y$ 不影响结果，故只需枚举 128 种。若某一掩码的 $a\odot\operatorname{sign} y$ 各项非负，则 $s^\top x>0$。现在若 $s^\top x>0$，它在两个掩码下的有向量与 $|y|$ 的内积都为正。凡是另一查询 $t$ 的任一有向量逐坐标不小于前面任一有向量，都得到 $t^\top x>0$。反复使用这个蕴含，若 $s,-s$ 同时被迫为正，则排除该符号选择。

[整数检查](../checks-indep/q101_rank.py)在 $32\times128$ 种情形中排除了 4,091 种。对余下 5 种分别枚举 $x$ 的 256 个符号。此时查询 $\operatorname{sign}x$ 必定为正，且从任何正查询把任意一位改成该位的 $\operatorname{sign}x$，查询分数不会减小。加入这两条蕴含，1,280 种全部矛盾。$k=2,4,16$ 时每组第一行与 $k=1$ 完全一致，因此也不能被秩一矩阵严格分离。

### 3.2　把障碍转成时间下界

用 (2) 定义 $z=\overline W\binom u v$ 与隐藏层正交投影 $\Pi=zz^\top/\|z\|^2$。设 $R=(I-\Pi)W$，则 $R'=R J(F)$，其中 $J(F)$ 的非对角块为 $F,F^\top$。$R(0)$ 在 $J(M)$ 的首特征空间上为零。取 $0<\sigma<1/32$，
$$
t_0=\lambda^{-1}\log(1/(32\sigma)).
$$
在 $t\le t_0$ 时，§1.2 的延拓仍成立，因为 $270a(t)^2\le270/1024<1$。故 $\|F-M\|_{\rm op}\le18a(t)^2$。对 $R$ 作 Duhamel 展开，令 $r(t)=\sup_{v\le t,\,v\ge0} e^{-\lambda_2 v}\|R(v)\|_F$，有
$$
r(t)\le2\sigma+\frac{18a(t)^2}{\lambda+\lambda_2}r(t)
\le2\sigma+0.18 r(t).
$$
这里初始项按 $\lambda_2$ 放大，积分中的传播按 $\lambda$ 放大。于是 $\|R(t)\|_F\le4\sigma e^{\lambda_2t}\le4\sigma^g$。

对任意后续时间，由每行 logistic 权重在 $[0,1]$ 及 Cauchy 不等式，对单位向量 $x,y$ 有
$$
|x^\top F y|\le \tfrac12
\sqrt{\operatorname{avg}(x^\top s)^2\,\operatorname{avg}(a^\top y)^2}
\le\tfrac12 .
$$
第一项均方为 1，第二项不超过 1，因为[同一整数检查](../checks-indep/out/q101_rank.txt)验证 $\operatorname{avg}aa^\top$ 的最大绝对行和至多 $1744/2048$。因此 $\|R(t)\|_F\le4\sigma^g e^{(t-t_0)_+/2}$。

最后，$G=(\Pi U)^\top(\Pi V)+R_U^\top R_V$。第一项秩至多为一，至少一条训练分差非正。第二项 Frobenius 范数至多为 $\|R\|_F^2/2$，每行范数至多为 4。因此
$$
\min_i\langle G(t),X_i\rangle\le32\sigma^{2g} e^{(t-t_0)_+}.
$$
当 $32\sigma^{2g}<\eta$ 时，得到 $T_\eta^{\rm joint}\ge t_0+2g\log(1/\sigma)+\log(\eta/32)$。直接流从零出发在可分数据上所有分差都趋于正无穷，见[流定理](flow.md)。在全部超过 $\eta$ 的某个有限时刻使用解对初值的连续性，即得另一界。

## 4　复核

在 `review/checks-indep`，使用与[轨迹验证](validation.md)相同的 python-flint 环境。

```sh
python -IB q101_start.py > out/q101_start.txt
python -IB q101_rank.py > out/q101_rank.txt
```

[谱隙程序](../checks-indep/q101_start.py)同时写出逐份 CSV。§2 的重复抽样是解析极限，§1 与 §3 只用原 128 份数据。
