# Q101　固定一列的均匀下界

**单列引理。** 设 $d=2p-1$，$\varepsilon_1,\ldots,\varepsilon_N$ 为独立的 $d$ 维均匀符号向量。记 $t_+=\max(t,0)$，$g,g_1,g_2$ 为独立标准正态变量。定义
$$
u(g)=\min(1,\sqrt2\,g_+/B),\qquad
b=\mathbb E u(g)=\mathbb E\min(1,(g_1+g_2)_+/B),\quad
m=\mathbb E[g u(g)],\quad \rho=\mathbb E u(g)^2.
$$
固定 $k>4$，取 $B>0$ 使 $k m>\sqrt{2k\rho}$。存在仅依赖 $k,B$ 的 $\delta,c>0$，当 $p$ 充分大且 $|N/p-k|\le\delta$ 时，以至少 $1-e^{-cp}$ 的概率对所有 $a\in\mathbb R,\ h\in\mathbb R^d$ 同时有
$$
\boxed{\quad
\sum_{r=1}^N(-a-\langle\varepsilon_r,h\rangle)_++bkp\,a
\ \ge\ cp\sqrt{a^2+\|h\|_2^2}.
\quad} \tag{1}
$$
特别地，$N/p\to k$ 时失败概率为 $o(p^{-1})$。若 $N$ 随机，只要求给定 $N$ 后符号仍满足上述独立均匀分布，此时还需加上计数偏离区间的概率。

**常数的选择。** 写 $q=\Pr(0<g<B/\sqrt2)$。高斯分部积分给出 $m=\sqrt2\,q/B$，且 $\rho\le1/B^2$。故对每个 $k>4$，所有充分大的固定 $B$ 都可使用。$B=4$ 时 $q\ge1/2-e^{-4}>0.48$，适用于所有整数 $k\ge5$。联合两列的测试若用 $\min(1,(g_1+g_2)_+/B)$，边际分布相同，每一列的协方差 $\mathbb E[g_i\min(1,(g_1+g_2)_+/B)]$ 为 $q/B$。单列可将测试与唯一的高斯量完全对齐。这解释了为何 (1) 与两列测试可以共用 $b$。单列的充分常数本身不决定整张矩阵的恢复阈值。

对硬行中的一个固定端点 $i$，令 $a=G_{ii}$，$h$ 为 $G_i$ 删去对角后的列向量。给定抽到的边后，独立查询上的 $(s_i s_l)_{l\ne i}$ 正是上述独立符号向量。故 (1) 控制该列在所有相邻边上的分差负部之和。不同列的事件可直接取并集。

## 1　只需对固定坐标集控制期望

取含 $k$ 为内点的紧区间 $[\lambda_-,\lambda_+]\subset(4,\infty)$，使
$$
\gamma=\min_{\lambda\in[\lambda_-,\lambda_+]}
(\lambda m-\sqrt{2\lambda\rho})>0.
$$
先设 $\lambda=N/p$ 在此区间内，将 (1) 中 $bkp$ 换为 $bN$。记 $R$ 的第 $r$ 行为 $-\varepsilon_r^\top$。只考虑 $a^2+\|h\|^2=1$，令
$$
F_R(a,h)=\sum_{r=1}^N((Rh)_r-a)_++bNa
=\max_{u\in[0,1]^N}\big[u^\top Rh+(bN-\mathbf1^\top u)a\big].
$$

**下尾界。** 对单位球内任意非空确定紧集 $\mathcal H$，设 $Z=\min_{\mathcal H} F_R$。对每个固定 $\tau>0$，
$$
\Pr(Z\le\mathbb E Z-\tau p)\le
\exp(-c_{\tau,\lambda_+}p). \tag{2}
$$
逐行揭示 $R$，令 $D_r=\mathbb E[Z\mid\mathcal F_{r-1}]-\mathbb E[Z\mid\mathcal F_r]$。重抽第 $r$ 行，保留所有其他行，记新值为 $Z'$。在旧样本的极小点 $(a,h)$ 处评估新样本，有 $Z'-Z\le((R'h)_r-a)_+$。给定全部旧样本，右侧二阶矩不超过 $a^2+\|h\|^2\le1$，因而 $D_r\le1$。给定前 $r-1$ 行，条件方差等于两次独立取第 $r$ 行后所得条件期望之差的平方均值的一半。共享未来各行再用 Jensen 不等式和新旧交换性，得到
$$
\mathbb E[D_r^2\mid\mathcal F_{r-1}]
\le \tfrac12\mathbb E[(Z'-Z)^2\mid\mathcal F_{r-1}]
=\mathbb E[(Z'-Z)_+^2\mid\mathcal F_{r-1}]\le1 .
$$
由 $e^x\le1+x+x^2$ 对 $x\le1/2$ 成立，取 $0<t\le\min(1/2,\tau/(2\lambda_+))$，逐步条件期望给出尾界 $\exp(-t\tau p+Nt^2)$，即 (2)。

每个 $h$ 取 $S=\{j:|h_j|>p^{-2/5}\}$，则 $|S|\le p^{4/5}$。对固定的这类坐标集，写 $h=(w,y)$，其中 $w=h_S$，$y=h_{S^c}$。固定一个稍后选取的 $\eta\in(0,1/2)$，定义
$$
\mathcal H_S=\{(a,w,y):a^2+\|w\|^2+\|y\|^2=1,\quad \|y\|_\infty\le p^{-2/5},\ \|y\|\ge\eta\}.
$$
§2–4 证明，非空时一致有
$$
\mathbb E\min_{\mathcal H_S}F_R\ge\eta\gamma p-o(p). \tag{3}
$$
于是 (2) 可对至多 $\exp(O(p^{4/5}\log p))$ 个坐标集同时使用。这里先对原始整行的随机性取期望，再估计下尾，避免按坐标大小分出多层。$\|y\|<\eta$ 的情形由 §5 的稀疏估计处理。

## 2　极小极大的逐项高斯替换

先给出一个通用估计。令
$$
V(x)=\min_{i\in I}\max_{j\in J}
\left(c_{ij}+\sum_\ell A_{ij\ell}x_\ell\right),\qquad
M_\ell=\max_{i,j}|A_{ij\ell}|,
$$
其中 $I,J$ 有限。若 $x$ 是独立均匀符号，$z$ 是独立标准高斯，则对任意 $\beta>0$，
$$
|\mathbb E V(x)-\mathbb E V(z)|
\le \frac{2(\log|I|+\log|J|)}{\beta}
   +C\beta^2\sum_\ell M_\ell^3 . \tag{4}
$$
系数和常数项可先条件固定，只需与被替换变量独立。

事实上，对输入阵列 $t_{ij}$ 置
$$
s_i=\beta^{-1}\log\sum_j e^{\beta t_{ij}},\qquad
\mathcal S(t)=-\beta^{-1}\log\sum_i e^{-\beta s_i}.
$$
它与原极小极大值相差至多 $(\log|I|+\log|J|)/\beta$。沿第 $\ell$ 个变量，$s_i'$ 是斜率的加权均值，$s_i''$ 为 $\beta$ 倍的加权方差，$s_i'''$ 为 $\beta^2$ 倍的加权三阶中心矩。因此三者绝对值分别不超过 $M_\ell,\beta M_\ell^2,8\beta^2 M_\ell^3$。按外层权重取均值，三阶导数为
$$
\mathcal S'''=\overline{s'''}-3\beta\operatorname{Cov}(s',s'')
 +\beta^2\overline{(s'-\overline{s'})^3},
$$
故绝对值至多 $22\beta^2 M_\ell^3$。逐项在零点展开到二阶，前两矩相同，符号和标准高斯的三阶绝对矩有常数界。对替换误差求和得 (4)。

按坐标集重排各列，将 $R$ 写成 $[D\ A]$，其中 $D=R_S$。给定 $D$，仅将 $A$ 替换成同尺寸的独立标准高斯阵 $A_G$。在 $\mathcal H_S$ 和 $[0,1]^N$ 上分别取欧氏半径 $p^{-2}$ 的覆盖网，网点取在对应集合内。球体积比较给出两个网的对数规模均为 $O(p\log p)$。将两侧变量换为网点时，目标绝对改变量至多
$$
C p^{-2}\big[(1+\sqrt N)\|[D\ A]\|_F+N+\sqrt N\big],
$$
对两种阵列取期望均为 $o(1)$，因为矩阵的 Frobenius 范数期望为 $O(p)$。每个待替换条目的系数为 $u_r y_l$，故 $M_{rl}\le p^{-2/5}$。式 (4) 取 $\beta=\log^2 p$，总误差至多
$$
O(p/\log p)+O(p^{4/5}\log^4 p)=o(p).
$$
由此 (3) 中的期望可换成 $\mathbb E\min_{\mathcal H_S}F_{[D\ A_G]}$，误差关于 $S$ 一致。

## 3　带确定偏移的高斯比较

以下给出所需的 Gordon 比较及证明。对有限阵列中的中心高斯过程 $X_{ij},Y_{ij}$，若同一个 $i$ 内的协方差完全相同，不同 $i$ 间的协方差满足 $\operatorname{Cov}(X_{ij},X_{lr})\ge\operatorname{Cov}(Y_{ij},Y_{lr})$，则对任意确定阵列 $c$，
$$
\mathbb E\min_i\max_j(X_{ij}+c_{ij})
\ge \mathbb E\min_i\max_j(Y_{ij}+c_{ij}). \tag{5}
$$
取两阵列的独立副本，考虑 $\mathbb E\mathcal S(c+\sqrt t X+\sqrt{1-t}Y)$。对 $0<t<1$ 求导并对底层标准高斯分部积分，所得导数是协方差阵之差与 $\mathbb E\nabla^2\mathcal S$ 的逐项乘积之和的一半。对 $i\ne l$，
$$
\partial_{ij}\partial_{lr}\mathcal S
=\beta\pi_i\pi_l q_{ij}q_{lr}\ge0,
$$
其中 $\pi_i$ 是外层权重，$q_{ij}$ 是第 $i$ 行内的权重。同一行的协方差相等，所以导数非负。令 $\beta\to\infty$ 得 (5)。对下文的紧参数集，取越来越细的覆盖网即可。过程连续，绝对值由有限个高斯变量绝对值的常数倍之和控制，因此期望也收敛。

给定 $D$，行指标取 $(a,w,y)\in\mathcal H_S$，列指标取 $u\in[0,1]^N$。令 $\ell=d-|S|$，取独立标准高斯 $z\in\mathbb R,\ g\in\mathbb R^N,\ g'\in\mathbb R^\ell$，均独立于矩阵。使用
$$
\begin{aligned}
X&=u^\top A_G y+z\|u\|\|y\|,\\
Y&=\|y\|g^\top u+\|u\|{g'}^\top y,\\
c&=u^\top Dw+(bN-\mathbf1^\top u)a .
\end{aligned}
$$
两点 $(u,y),(\tilde u,\tilde y)$ 上的协方差之差为
$$
(\|u\|\|\tilde u\|-\langle u,\tilde u\rangle)
(\|y\|\|\tilde y\|-\langle y,\tilde y\rangle)\ge0.
$$
当行指标相同时第二项为零。(5) 因而适用。去掉 $X$ 中引入的标量项，期望代价至多 $\sqrt N\,\mathbb E|z|$。再对 $D$ 平均，得到
$$
\mathbb E\min_{\mathcal H_S}F_{[D\ A_G]}
\ge\mathbb E\min_{\mathcal H_S}\max_{u\in[0,1]^N}(Y+c)-O(\sqrt p). \tag{6}
$$

## 4　选取高斯测试

在 (6) 右端，对每个行指标都取同一测试 $u_r=u(g_r)$。由 Cauchy 不等式，
$$
Y+c\ge\|y\|\,T-\|D^\top u\|-|bN-\mathbf1^\top u|,
\qquad T=g^\top u-\|u\|\|g'\|.
$$
由于 $D$ 与 $u$ 独立，且 $D$ 各元为独立均匀符号，
$$
\mathbb E\|D^\top u\|\le\sqrt{|S|N\rho}=O(p^{9/10}),\qquad
\mathbb E|bN-\mathbf1^\top u|\le\sqrt N .
$$
这里的估计已经覆盖由数据选择的 $w$ 和 $a$。

令 $T_0=Nm-\sqrt{N\rho\,\ell}$。有 $\mathbb E|T-T_0|=O(\sqrt p)$。事实上 $g^\top u$ 的方差不超过 $N$，而
$$
\mathbb E\big|\|u\|-\sqrt{N\rho}\big|
\le\frac{\sqrt{\operatorname{Var}(\sum_r u_r^2)}}{\sqrt{N\rho}}\le1,
\qquad
\mathbb E\big|\|g'\|-\sqrt\ell\big|\le\sqrt2.
$$
分别由 $0\le u_r\le1$ 与高斯平方和的方差得到，乘积误差利用两组独立性即可。因 $\ell\le2p$，有 $T_0\ge\gamma p$。故对所有行指标同时有 $\|y\|T\ge\eta\gamma p-|T-T_0|$。代入 (6) 并用 §2 的替换误差得到 (3)。

## 5　稀疏情形与结论

对固定的单位向量 $(a,h)$，设 $Y=a+\langle\varepsilon,h\rangle$。有 $\mathbb E Y^2=1$，逐项展开得 $\mathbb E Y^4\le3$，故由 Hölder 不等式 $\mathbb E|Y|\ge1/\sqrt3$。由于 $0<b<1/2$ 以及 $|a|\le\mathbb E|Y|$，
$$
N^{-1}\mathbb E F_R(a,h)
=\tfrac12\mathbb E|Y|+(b-\tfrac12)a
\ge b\,\mathbb E|Y|\ge b/\sqrt3 .
$$
设 $c_0=\lambda_- b/\sqrt3$。在 $|\operatorname{supp}h|\le p^{4/5}$ 的各个单位球面上取半径 $p^{-2}$ 的覆盖网，所有网点的总数至多 $\exp(O(p^{4/5}\log p))$。对每个网点用单点集版本的 (2)，并集界保证除去 $e^{-\Omega(p)}$ 概率外，每个网点均有 $F_R\ge3c_0p/4$。由 $\|R\|_F=\sqrt{Nd}$，$F_R$ 的欧氏 Lipschitz 常数至多 $N+\sqrt N\,\|R\|_F=O(p^{3/2})$。从网点延拓再用正齐次性，得到稀疏向量上
$$
F_R(a,h)\ge(c_0p/2)\sqrt{a^2+\|h\|^2}.
$$

此外，除去 $e^{-\Omega(p)}$ 概率外，$\|R\|_{\rm op}\le C\sqrt p$。取两侧单位球面半径 $1/4$ 的网，基数乘积至多 $9^{N+d}$。固定网点 $v,w$ 时由 $\cosh t\le e^{t^2/2}$ 有 $\Pr(|v^\top Rw|>t)\le2e^{-t^2/2}$。取 $t$ 为足够大常数倍的 $\sqrt p$，并用算子范数至多为网点上最大绝对值的两倍即得。

当 $\|y\|<\eta$ 时，保留 $w$、将 $y$ 置零，目标的改变量不超过 $\sqrt N\,\|R\|_{\rm op}\eta$。于是
$$
F_R(a,h)\ge p\big[(c_0/2)\sqrt{1-\eta^2}-C\sqrt{\lambda_+}\,\eta\big].
$$
取足够小的固定 $\eta>0$ 使方括号至少为 $c_0/4$。对 $\|y\|\ge\eta$，将 (3) 与 (2) 结合再对 $S$ 取并集，得到 $F_R\ge\eta\gamma p/2$。故统一下界为 $c_1p$，其中 $c_1=\min(c_0/4,\eta\gamma/2)>0$，失败概率为 $e^{-\Omega(p)}$。最后缩小 $\delta$，使 $[k-\delta,k+\delta]\subset[\lambda_-,\lambda_+]$ 且 $b\delta<c_1/2$。单位球面上把 $bNa$ 换回 $bkp\,a$ 只损失至多 $b\delta p$，再按正齐次性缩放即得 (1)。
