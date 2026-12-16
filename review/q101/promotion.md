# Q101　临界半样本中小权重行的分差

**选出的解若在某行上留有余量，重抽这一行中的少量符号，有固定概率同时保留最优解和提高该行权重。** 这条比较把分差在小权重行上的代价从一阶降到二阶。以下结论只用于在看见训练行之前就指定的优化规则。若同时对全部可行解取上确界，重抽之后未必能保留相同的选择。

## 1　带独立高斯项的半样本

取[岭正则证明](ridge.md)式 (2) 的硬行模型。每对跨组端点有独立的 $\operatorname{Pois}(8)$ 行。行 $e=(i,j)$ 的符号为 $t_e$、$\epsilon_{e\ell}$（$\ell\ne i,j$）与 $\sigma_e$，全部独立均匀。写
$$
A_e H=\frac1{\sqrt p}\sum_{\ell\ne i,j}\epsilon_{e\ell}
 (H_{\ell i}+t_e H_{\ell j}),\qquad
Y_e(H)=\sqrt p\,\sigma_e A_e H+H_{ii}+H_{jj}+t_e(H_{ij}+H_{ji}).
$$
以下允许预先删掉一个目标及其接触的所有行，保留全部输入。$A$ 不作用于对角坐标，上式和下文中的矩阵乘积均作此理解。令 $g$、$Z$ 分别是行空间和去对角参数空间中的独立标准高斯向量，与所有数据独立。写 $\eta=p^{-a}$，$1/2\le a<1$ 固定。考虑
$$
f(z)=\tfrac12\|A^\top z+\sqrt\eta Z\|^2
+\tfrac12\eta^2\|z\|^2-\eta^{3/2}\langle g,z\rangle,\qquad
v=\arg\min_{\sigma_e z_e\ge0\ (\forall e)} f(z),\qquad S=\{e:v_e\ne0\} .\tag{1}
$$
给定 $A,t,g,Z$ 与端点后，$S$ 是独立保留一半行的随机集合。确实，[象限双射](ridge.md)允许任意线性项，附加的 $g$ 对每个支撑条件确保几乎必然无平局。为避免混淆，以下始终以 $\sigma$ 表示独立抽出的符号，或等价地先生成 $S$ 再决定 $\sigma$。只有给定 $S$ 且**尚未给定** $\sigma$ 时，才对 $g,Z$ 使用原来的高斯分布。

固定支撑和设计，记 $R=\eta(\eta^2 I+A_S A_S^\top)^{-1}$，$P=\eta(\eta^2 I+A_S^\top A_S)^{-1}$。则
$$
v_S=(\eta^2 I+A_S A_S^\top)^{-1}(\eta^{3/2}g_S-\sqrt\eta A_S Z),
\qquad w=\sqrt\eta Z+A_S^\top v_S ,
$$
$$
\operatorname{Cov}(v_S)=R,\qquad\operatorname{Cov}(w)=\eta^2P,\qquad
\operatorname{Cov}(v_S,w)=0 .\tag{2}
$$
直接相乘即可验证。特别地，原始设计与 $Z$ 独立，而 $v_S$ 在此条件分布下的协方差是 $R$，与[原来的 $\eta R^2$](resolvent.md)不同。两者的对角元均有正常数上下界，入射块算子范数均有常数上界。

本文 $\widetilde O$ 只略去固定对数幂。说某性质以任意多项式精度成立，是指可令失败概率至多 $p^{-D}$，其中 $D$ 为任意预先固定的常数。图、符号及高斯界中的常数可依赖 $D$。所有[正则逆矩阵](resolvent.md)的界均有这一精度。该文 §3、§4 已允许在半样本中固定删去一个目标或再删去一行。若先删去一个目标后需再按 §4 删第二个目标，同样证明可用。具体地，§3 的图与部分迹估计只需在至多两个目标缺失时作并集，余下每个目标仍有 $2p-1$ 个输入坐标，两组目标数均为 $p-O(1)$，式 (12) 的迹误差为 $\widetilde O(1/(p\eta))$。§4 使用的入射矩形阵仍有 $4p+\widetilde O(\sqrt p)$ 行。

## 2　重抽一行时对偶坐标如何变化

### 2.1　把这一行的坐标固定

记 $v^{(-e)}$ 是删去行 $e$、保留所有参数坐标后的 (1) 式极小点，$w^{(-e)}=\sqrt\eta Z+A_{-e}^\top v^{(-e)}$。令
$$
\phi_e(x)=\min_{z_e=x,\ \sigma_f z_f\ge0\ (f\ne e)} f(z).
$$
其余坐标的极小点是关于 $x$ 的连续分段仿射函数。给定支撑后用线性方程解出，再用一次不等式决定适用的区间，严格凸性保证接缝处相容。有限个支撑足以覆盖实线。由包络公式或逐段直接微分，$\phi_e$ 连续可微，
$$
\phi_e'(0)=A_e w^{(-e)}-\eta^{3/2}g_e,\qquad
\phi_e''(x)=\eta^2+A_e\widehat P_{S(x)}A_e^\top,\quad
\widehat P_D=\eta^2(\eta^2 I+A_D^\top A_D)^{-1} .\tag{3}
$$
第二式只需在各开段上成立。$S(x)$ 为其余坐标中的非零支撑。对**每个固定** $x$，给定设计矩阵与高斯向量后，其余坐标的问题仍有严格正定的 Hessian 和固定线性项。对 $\sigma_{-e}$ 应用同一双射，得 $S(x)$ 也是去掉 $e$ 后的独立半样本。对固定 $x$ 的无平局由独立的 $g_{-e}$ 保证。不同 $x$ 的集合可以高度相关。

因此以任意多项式精度，在 $|x|\le1$ 上同时有
$$
|\phi'_e(x)-\phi'_e(0)|\le C\eta |x|+p^{-10} .\tag{4}
$$
证明时先固定 $x$。由目标块界，$\widehat P_{S(x)}$ 在所涉两个目标上的压缩范数至多 $C\eta$，用到它半正定且 $\|A_e\|\le2$。故给定点的第二导数除任意多项式小的概率外至多 $C'\eta$。对 $x\in[-1,1]$ 用 Fubini 再用 Markov，可使异常区间总长小于 $p^{-11}$，仍有任意多项式精度。所有开段的二阶导数都至多 $\eta^2+4$，积分给出 (4)。这里没有按实际轨迹经过的所有支撑取并集。

对随机总行数，可逐对使用 Poisson 恒等式 $\mathbb E[N b(N-1)]=8\,\mathbb E b(N)$，$N\sim\operatorname{Pois}(8)$。标记行留在一边，其余行的计数就是原来的独立 Poisson 计数。于是上述各个估计可对每一对的标记行先证，再对所有行求和，损失至多 $8p^2$ 倍失败概率。需要保留标号时按确定的行次序求和，在该对的所有位置取并集亦只多一个多项式因子。

特别地，若 $0<r\le1$、$r\ge p^{-1/2}$ 且 $-\sigma_e\phi'_e(0)\ge c_0\eta r$，则
$$
e\in S,\qquad |v_e|\ge c_1r .\tag{5}
$$
因为沿允许的半轴，到 $c_1r$ 的导数仍严格为负。反过来，$e\in S$ 必有 $-\sigma_e\phi'_e(0)>0$，这一步不需 (4)。

### 2.2　删行后的方向不会只靠个别输入

令 $b_\ell=w^{(-e)}_{\ell i}+t_e w^{(-e)}_{\ell j}$，$\ell\notin\{i,j\}$。以任意多项式精度，对所有行同时有
$$
c p\eta^2\le\sum b_\ell^2\le C p\eta^2,\quad
\max_\ell |b_\ell|\le\widetilde O(\eta),\qquad
|A_e w^{(-e)}|\le\widetilde O(\eta).\tag{6}
$$
对标记行，删行之后的支撑仍是独立半样本。由 (2) 和[正则逆矩阵估计 (1)、(5)](resolvent.md)，给定删后支撑及其设计，$b$ 的协方差算子范数至多 $C\eta^2$。其迹除以 $p\eta^2$ 后为 $T_{ii}+T_{jj}+2t_eT_{ij}+O(1/p)$，有正常数上下界。缺失的两个坐标用块范数控制。由高斯范数集中得到前两式。最后一项用 $\epsilon_{e\ell}$ 与删行解独立及符号和尾界。

### 2.3　重抽输入符号

固定原样本。只将这一行每个 $\epsilon_{e\ell}$ 独立地以概率 $r^2$ 换成新的公平符号，端点、$t_e,\sigma_e,g,Z$ 及其余各行一律不动。新旧样本的边际分布完全相同。设
$$
p^{-2/5}\le r\le c_2/\log^2 p .
$$
在 (6) 上，令 $X=-\sigma_e(A'_e-A_e)w^{(-e)}$。在重抽概率下，
$$
|\mathbb E X|\le r^2\widetilde O(\eta),\quad
\operatorname{Var}X=(2r^2-r^4)p^{-1}\sum b_\ell^2\asymp r^2\eta^2,
\qquad \mathbb E|X-\mathbb EX|^4\le C r^4\eta^4.
$$
第一式中对数幂可取 $1/2$，由 (6) 最后一项的符号尾界。第四矩展开中，单个坐标的四阶贡献之和至多 $C r^2 p^{-2}(\max b_\ell^2)\sum b_\ell^2=O(r^2\eta^4\log p/p)$。因 $p r^2\gg\log p$，该项可吸收。对中心化变量 $X_0$，由 Hölder 有 $\mathbb E|X_0|\ge(\mathbb E X_0^2)^{3/2}/(\mathbb E X_0^4)^{1/2}$，正部期望为其一半。再用 Cauchy 不等式即得
$$
\Pr_{\rm redraw}(X\ge c_3\eta r)\ge c_4>0 .\tag{7}
$$
若原行在支撑上，(7) 中的新 $\phi_e'(0)$ 满足 (5) 的前提。新样本不满足 (4) 的概率在**原样本与重抽的联合分布中**任意多项式小。下节只在联合分布中扣掉它。

## 3　把估计传给原问题的最优点

固定一个紧凸域，变量为 $(H,\lambda)$，其中 $0\le\lambda\le1,\ \|H\|_F\le C_0\sqrt p$。加入全部硬约束 $Y_e(H)\ge\lambda$。在其上按预先指定的顺序最小化有限个连续凸目标，最后一项严格凸，且保证可行。基础域及目标可测地依赖 $Z$、端点与 $t$，不依赖 $\sigma,\epsilon,g$。典型选择是先最大化 $\lambda$，或令 $\lambda=0$ 先最大化 $\langle Z,H\rangle$。下文 $H,\lambda$ 指唯一选定的解。允许其他由固定域线性确定的坐标。定义
$$
b_e(H)=1+\|H_i\|_2+\|H_j\|_2,\qquad
\mathcal Y=\sum_{e\in S}|v_e|Y_e(H),\qquad
\mathcal T=\sum_{e\in S}Y_e(H).
$$
令 $J$ 为某一事件的指示函数，只依赖 $H,\lambda,Z$、端点与 $t$。对任意预定的 $D>0$ 和 §2.3 中的 $r$，
$$
\boxed{\begin{aligned}
\mathbb E[J\mathcal T]
 &\le C r^{-1}\mathbb E[J\mathcal Y]+C r^2 p^2\mathbb E J+p^{-D},\\
\mathbb E\left[J\sum_{e\in S}\frac{Y_e(H)^2}{b_e(H)}\right]
 &\le \log^C p\,\mathbb E[J\mathcal Y]+ C p^{4/5}\mathbb E J+p^{-D}.
\end{aligned}}\tag{8}
$$
不必把 $J$ 取为整个概率空间。例如，第一式可限制在最大间隔超过某个值的事件上。不得令 $J$ 依赖重抽时会变化的支撑或样本。

### 3.1　严格松弛时解不动

若 $Y_e(H)>\lambda$，删去这一行不改变选解。否则向删行后字典序更优的可行点移动充分小的正比例，仍满足该行。由凸性，第一个改进的目标严格改善，更早的目标至多不变，矛盾。若在新输入下该点仍满足这一行，它也仍是新问题的唯一解。通过先固定其他行再看被删行的符号，得到以任意多项式精度
$$
\max_e Y_e(H)/b_e(H)\le C_D\sqrt{\log p}.
$$
取等行因 $\lambda\le1$ 自动成立，严格松弛行用删行解和独立符号和尾界。

对原来给定的 $H$，重抽前后 $Y_e(H)$ 的差的期望为 $-r^2\sqrt p\,\sigma_e A_e H$，其绝对值至多 $r^2(Y_e(H)+2 b_e(H))$。方差至多 $C r^2 b_e(H)^2$。因此取足够大的固定 $K$，在
$$
e\in S,\quad Y_e(H)>2\lambda,\qquad Y_e(H)>K r b_e(H) \tag{9}
$$
时，以至少 $1-c_4/2$ 的条件概率有 $Y'_e(H)\ge 3Y_e(H)/4$。与 (7) 取交，至少有 $c_4/2$ 的概率既保留原选解、原目标值和 $J$，又把新行的有向负导数提高到 $c_3\eta r$ 以上。扣除新样本 (4) 失效的联合概率后，还有 $e\in S'$、$|v'_e|\ge c_1r$。故
$$
\mathbb E\left[J\sum_{e:\ (9)} Y_e(H)\right]
\le \frac C r\,\mathbb E[J\mathcal Y]+p^{-D-1}. \tag{10}
$$
这是逐行重抽再逐行求和。每个重抽样本的边际分布均相同，故新样本的第 $e$ 项之和正好回到原期望。所有异常事件只用 Cauchy 不等式扣除。具体地，$Y_e(H)\le C p$，Poisson 行数的固定阶矩为多项式，(1) 的强凸性或 (2) 也给 $\|v\|$ 各固定阶矩的多项式界，可以把所需失败概率预先取到充分小。

### 3.2　其余行

[小坐标计数](filter.md)给出每个顶点在 $S$ 中至多 $C(pr+\log p)$ 条行满足 $|v_e|\le r$，该估计只需 (2) 中 $R$ 的入射块上界与对角下界。还有 $\sum_{e\in S}|v_e|\ge cp^2$，可由每个顶点上绝对值的高斯集中得到。因此在任意多项式精度的共同事件上，

- $Y_e(H)\le2\lambda$ 的所有行之和至多 $C p^2\lambda\le C\mathcal Y$。
- $|v_e|>r$ 的行之和至多 $\mathcal Y/r$。
- 对余下且 $Y_e(H)\le K r b_e(H)$ 的行求和，用 $\sum_i(1+\|H_i\|)\le Cp$，得到 $C p^2r^2$。

加上 (10) 得 (8) 第一式。第二式先单列 $Y_e(H)\le2\lambda$ 的部分，仍由 $C\mathcal Y$ 控制。对 $r_0=p^{-2/5}$，当 $Y_e(H)/b_e(H)\le 2K r_0$ 时，若 $|v_e|>r_0$ 则直接用 $2K|v_e|Y_e(H)$，其余用计数界，总计增加至多 $Cp^2 r_0^3=Cp^{4/5}$。较大的比值按 $[2K r,4K r]$ 的二进制档累计，每档用 (10) 后乘 $4K r$。超过最后一个允许的 $r$ 的档用 $C_D\sqrt{\log p}$ 上界，再取固定的 $r=c_2/(4\log^2 p)$ 应用 (10)，只损失对数幂。得到 (8) 第二式。

**例如。** 若 $\mathbb E[J\mathcal Y]\le\widetilde O(p^{1.32})\mathbb EJ+p^{-D}$，第一式取 $r=p^{-0.68/3}$，就给 $\mathbb E[J\mathcal T]\le\widetilde O(p^{2-1.36/3})\mathbb EJ+O(p^{0.68/3-D})$。更常用的是把 (8) 代入有 $\mathcal T$ 项的估计并吸收。该比较本身没有控制端点的确定项。
