# Q101　从平均增长率到指定时刻的瞬时增长率

**结论。** 在[选图引理](tame.md)的移动坐标中，若某个正的半代数基点函数的对数至多按 $\gamma s$ 增长，则在法向梯度与法向距离之比有界的时刻，它的对数导数渐近不超过 $\gamma$。这是[无界法向分析](sphere.md)式 (2) 所需的上界。证明只用一张图和一个带二次惩罚的最大值，允许实际法向距离无界，也允许它反复回到零。

## 1　精确陈述

在矩阵因子空间使用欧氏坐标，设
$$
F(W)=-\log\sum_i\omega_i e^{-m_i(W)},\qquad
W'=\nabla F(W)+\mathcal E,\qquad \mathcal E=o(1),\qquad
\log\|W\|=\gamma s+o(s),\quad\gamma>0 .
$$
这里撇号对 $s$ 求导，$m_i$ 是固定的有限个二次式，$\omega_i\ge1$。实际 logistic 流在[主阶结论](entropy.md)下满足这些条件，因为替换权重的误差为 $O(\|W\|e^{-\min m_i})$。设充分晚时有 $C^1$ 坐标
$$
W=P(b)+N(b)u,\qquad \rho=\|u\|,\qquad DP^\top N=0,\qquad N^\top N=I .
$$
$P$ 是有界斜率的 $C^3$ 半代数图，$b\in\mathbb R^k$ 是 $P(b)$ 的坐标投影，$N$ 是 $C^2$ 半代数正交法标架。$b(s)$ 对每个半代数集合的归属最终确定，对每个非空低维闭半代数集 $Z\subset\mathbb R^k$ 都有
$$
d_Z(b)=\operatorname{dist}(b,Z)\to\infty,\qquad \rho=o(d_Z(b)).
$$
因此用 $Z=\{0\}$ 可知 $\|b\|\le\|W\|+\rho=O(\|W\|)$。基点函数均可限制在包含某条尾段的半代数开集上，并去掉低维集合以取得所需的有限阶光滑性。

**速率引理。** 记 $d=\|N^\top\nabla F(W)\|$。若给定 $B>0$，有任意晚的时刻满足
$$
d\le B(1+\rho), \tag{1}
$$
则对每个固定的正半代数基点函数 $\sigma$，存在有限实数 $\lambda_\sigma$，使
$$
\frac{\log\sigma(b(s))}{s}\to\lambda_\sigma,\qquad
\frac{d}{ds}\log\sigma(b(s))\to\lambda_\sigma
\quad\text{沿满足 (1) 的时刻}. \tag{2}
$$
第一项是全时间极限。特别地，若 $0\le\log\sigma(b(s))\le\gamma s+o(s)$，则对任意 $\delta>0$，充分晚时
$$
d\le B\rho\quad\Longrightarrow\quad
-\delta\le(\log\sigma(b(s)))'\le\gamma+\delta .
$$
若 (1) 只在有界时间内成立，最后的蕴含自动成立。[球面上的应用](sphere.md)取 $\sigma$ 为大于法向尺度的图上奇异值，因 $\|P\|\le\|W\|+\rho$，它们满足所需的对数上界。

## 2　只依赖基点的参照值

下文简写 $F(b,u)=F(P(b)+N(b)u)$，$m_i(b,u)$ 同理。此时 $d=\|\nabla_u F\|$。取 $K_0$ 使各 $m_i$ 关于 $u$ 的 Taylor 一阶余项绝对值至多为 $K_0$ 乘位移长度的平方，因 $N$ 等距可统一选取。取 $\beta>2K_0+1$，定义
$$
c(b)=\max_{v}\left(\min_i m_i(b,v)-\beta\|v\|^2\right),\qquad u_0(b)=\arg\max_v\left(\min_i m_i(b,v)-\beta\|v\|^2\right).
$$
被最大化的函数强凹且在无穷远趋于负无穷，故最大点唯一。$c,u_0$ 半代数。记
$$
R=(1+\|u\|^2+\|u_0(b)\|^2)^{1/2},\qquad D=d/R .
$$
由 $\min_i m_i\ge F$，在 $u$ 处比较得到 $c-F\ge-\beta\rho^2$。反向取 $p_i=\omega_i e^{F-m_i}$，用 $p$ 加权比较 $u_0$ 处各项，再在 $u$ 处展开。由 $0\le\sum p_i m_i-F=\sum p_i\log(\omega_i/p_i)\le\log\sum\omega_i$，得到
$$
c-F\le C+d\|u_0-u\|+K_0\|u_0-u\|^2-\beta\|u_0\|^2.
$$
两式合用，吸收 $2K_0\|u_0\|^2$ 和交叉项，给出
$$
\|u_0\|\le C(1+\rho+d),\qquad |F-c|\le C R(R+d). \tag{3}
$$
沿 (1) 中任意晚的时刻，$\|u_0\|=O(1+\rho)$，故 $\|u_0\|/d_Z\to0$。这个比值是半代数基点函数，有全时间广义极限。因此
$$
R=o(d_Z)\quad\text{在整条尾段上，对每个固定的 }Z\text{ 成立}. \tag{4}
$$
这里没有把 (1) 当作逐时条件。

## 3　允许法向坐标无界的导数比较

每个正半代数基点函数 $\theta$ 满足
$$
|\log\theta(b(s))|=O(1+s),\qquad R\|D_b\log\theta\|=o(1). \tag{5}
$$
首式可在 $\theta$ 连续且为正的开集里，取距边界至少 1 且 $\|b\|\le t$ 的紧集，对 $\theta,\theta^{-1}$ 取上确界。非空时上确界为半代数函数，故关于 $t$ 至多多项式增长。沿轨迹最终满足边界条件，且 $\log(1+\|b\|)=O(s)$。第二式由[相对导数估计](flag.md) §2.1 证明中的 $d_Z\|D_b\log\theta\|\le C$ 与 (4) 得到。取对数仅用于估计，实际选择使用的微分 $D\theta/\theta$ 都是半代数的。

存在有限个这样的正函数 $\theta$，使充分晚时对所有基点方向 $v$ 有
$$
|D_b(F-c)[v]|\le C R(R+d)\sum_\theta |D_b\log\theta[v]| . \tag{6}
$$
这里 $D_b$ 保持 $u$ 不变。说明 (6) 的关键是即使 $u$ 无界，选择出的截面也能用自身的长度归一化。

引入单位球面上的 $z$ 及有界标量 $e$，写
$$
f=\sum_i z_i^2m_i(b,u)+e,\qquad d_f=\|\nabla_u f\| .
$$
只在满足 $|e|+\|\nabla_z f\|\le C_0,\ |f-c|\le C_0 R(R+d_f)$ 的半代数纤维上取值，$z$ 梯度沿球面。对足够大且固定的 $C_0$，真实点 $z_i=\sqrt{p_i}$、$e=\sum_i p_i\log(p_i/\omega_i)$ 属于此纤维。因为 $m_i=F+\log(\omega_i/p_i)$，$\sqrt{p_i}\log p_i$ 有界，且有 (3)。在真实点 $f=F$，保持 $z,e$ 不变时 $D_{b,u}f=D_{b,u}F$。

考虑这些线性形式
$$
A(b;u,z,e)=\frac{D_b(f-c)}{R(R+d_f)}.
$$
在任一半代数截面 $(u,z,e)(b)$ 上，对复合函数 $g(b)=f(b,u(b),z(b),e(b))-c(b)$ 用链式法则。$|g|\le C_0 R(R+d_f)$，$\|u\|\le R$，$\|z\|,|e|\le C$。因此 $|A[v]|$ 至多为 $C$ 乘以下列各量绝对值之和，
$$
D\log|g|[v],\qquad D\log|u_j|[v],\qquad
D\log|z_i|[v],\qquad D\log|e|[v].
$$
恒零项省去，其他项可在尾段取为非零。例如对 $u$ 求导带来的分子项至多为 $d_f R\sum_j |D\log|u_j|[v]|$。上述 $R,d_f$ 全在所选截面取值，故即使截面上 $R$ 不满足 (4)，此处的不等式仍成立。

最后只需有限个截面。每个固定的 $b$ 上，$D_b(f-c)$ 关于 $u$ 至多二次，系数对所有 $z,e$ 有界，分母至少为 $1+\|u\|^2$。故各坐标的绝对值上确界有限。按[有界情形式 (6)](flag.md)的消元法，先选一个截面使首坐标达到绝对值上确界的一半以上，减去倍数至多 2 的该形式消去首坐标，再对余下坐标重复。若某个上确界为零，直接跳过。用半代数选择并缩小基点开集，至多 $k$ 个光滑截面就使所有形式在任一 $v$ 上的绝对值被所选形式绝对值之和的常数倍控制。将各截面的上列非零函数取绝对值并合并，代入真实点即得 (6)。

## 4　基点速度与法向速度

令 $A=DP,\ L=(A^\top A)^{-1}\nabla c$。用有限列表 $\Theta$ 收集 (6) 的函数，再补入 $A,N,u_0$ 的全部非恒零分量的绝对值，均在适当开集上取正。写
$$
V=\sum_{\theta\in\Theta}|D\log\theta[b']|,\qquad
S=\sum_{\theta\in\Theta}|D\log\theta[L]|,\qquad
T=\sum_{\theta\in\Theta}\operatorname{sgn}(D\log\theta[L])\log\theta .
$$
本页 $S$ 只表示上式的和。各符号最终固定，$S$ 是半代数基点函数，而 $T=O(1+s)$。沿实际流有
$$
\begin{aligned}
\|u'-\nabla_u F\|&\le C R V+o(1),\qquad |R'/R|\le C(1+D+V),\\
\|b'-L\|&\le C R V+o(1) R(1+D).
\end{aligned}\tag{7}
$$
事实上，$W'=A b'+DN[b']u+Nu'$，左乘 $N^\top$ 得第一项，$u_0$ 的分量在列表中给出第二项。由 (4)–(5) 有 $R\|DN\|=o(1)$。向量 $D_bW[v]=Av+DN[v]u$ 与 $W'$ 作内积，扣除 $\langle Av,A b'\rangle$ 后，含 $DN[b']u$ 的项至多 $CRV\|v\|$。另一个含 $b'$ 的项满足
$$
\langle DN[v]u,A b'\rangle=-\langle Nu,D^2P[b',v]\rangle=O(RV)\|v\| ,
$$
因为 $DP^\top N=0$ 且 $DP$ 的分量已在列表中。含 $Nu'$ 的项至多为 $o(1)\|u'\|\|v\|$。再由 (5)–(6) 得 $\|D_bF-Dc\|=o(1)(R+d)$，用 $A^\top A$ 一致可逆即得末式。

由 (5)、(7)，列表内各个对数导数在 $b'$ 与 $L$ 上的差的绝对值之和为 $o(1)(1+D+V)$。吸收 $V$ 项得到
$$
V\le 2S+o(1)(1+D),\qquad T'\ge S/2-o(1)(1+D). \tag{8}
$$
上述推导在任意固定的有限次列表扩充后仍成立。另一方面，(6) 与 (7) 第一项给出
$$
F'-c'\ge R^2\big[D^2-C(1+D)(1+V)\big]. \tag{9}
$$

## 5　用对数势控制平均速度

用刚才的列表固定 $B_0=1+S$，以后不再改变它。取 $K>2\beta+2$，令
$$
J=c-F+K B_0 R^2,\qquad U=-\log J.
$$
由 §2 有
$$
c_1 B_0 R^2\le J\le C_1(B_0+D)R^2,\qquad |U|=O(1+s).
$$
最后的增长界由 (5)、$R=O(1+\|W\|)$ 及 $d\le C(1+\|W\|)$ 得到。把 $B_0$ 加入列表，扩充后的和记为 $V_1,S_1,T_1$。$B_0$ 是正半代数基点函数，在所需开集上光滑。由 (7)–(9)，
$$
U'\ge \frac{R^2}{J}\left[D^2-C(1+D)(1+V)-C B_0(1+D+V)\right]-C V_1 .
$$
最后一项来自 $|B_0'|/B_0\le V_1$。当 $D\ge C_2 B_0$，先取 $C_2$ 足够大，再取起点足够晚，用原列表的 $V\le 2S+o(1)(1+D)$，中括号至少为 $D^2/2$，乘以 $R^2/J$ 后至少为 $c_2 D$。当 $D<C_2 B_0$，中括号至少为 $-C B_0^2$，乘后至少为 $-C'B_0$。两者合并并调整常数，
$$
U'\ge c_2D-C(1+S_1+V_1).
$$
代入扩充列表的 (8)，取足够大的固定 $C_3$ 再取足够晚的起点，得
$$
(U+C_3 T_1)'\ge c_2D/2-C_4 .
$$
因 $U,T_1$ 至多线性增长，$\int_{s_0}^s D=O(s)$。再积分 (8)，得 $\int_{s_0}^s(S+V)=O(s)$。非负的半代数基点函数 $S$ 有广义极限，所以该极限有限。于是 $V=O(1+D)$。

对任一所述 $\sigma$，用 (5)、(7) 得
$$
\big|(\log\sigma(b(s)))'-D_b\log\sigma[L]\big|=o(1)(1+D).
$$
右侧的时间平均趋于零，在 (1) 的时刻也趋于零。$D_b\log\sigma[L]$ 是半代数基点函数，有广义极限。其平均值有界，因为 $\log\sigma=O(1+s)$。因此极限为某个有限 $\lambda_\sigma$，且平均值也趋于它。这就给出 (2)。
