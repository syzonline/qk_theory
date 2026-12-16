# Q101 与 Q21　从小初值到第一次可比较的进度

**直接流沿零分数处的负梯度启动。联合流先放大这个矩阵的最大奇异子空间。** 若最大奇异值单重、初值在增长方向上有非零投影，首阶打分是秩一矩阵。若负梯度是正标量阵且初始因子之和非零，整个空间同时被放大，保留下来的是 $U_0+V_0$ 的 Gram 阵。两种行为之间有一个由谱差乘以对数训练尺度控制的过渡区。

## 1　固定数据上的首达定理

沿用[定理 A](flow.md)的连续时间双线性 logistic 流，允许固定正权重 $p_i$，
$$
F(G)=\sum_i\frac{p_i X_i}{1+\exp\langle X_i,G\rangle},\qquad
M=F(0)=\tfrac12\sum_i p_iX_i,\qquad
J(M)=\begin{pmatrix}0&M\\M^\top&0\end{pmatrix}.
$$
直接流 $\dot G_D=F(G_D)$，联合流 $G_J=U^\top V$、$\dot W=WJ(F(G_J))$，$W=[U\ V]$。取 $\sigma>0$，$W(0)=\sigma\bar W=\sigma[\bar U\ \bar V]$，$G_D(0)=\sigma^2\bar U^\top\bar V$。直接流也允许其他 $O(\sigma^2)$ 的初始分数。比较各自第一次达到 $\chi(G)=\tau$ 的时刻 $t_D,t_J$。两流使用相同的
$$
\chi(G)=\alpha(G)=\operatorname{tr}G/d\quad\text{或}\quad\chi(G)=\|G\|_F .
$$

设 $M$ 的最大奇异值 $\lambda>0$。取对应的全部左右正交列 $P,Q$，满足 $MQ=\lambda P,\ M^\top P=\lambda Q$。记 $\lambda_2$ 为 $J(M)$ 中严格小于 $\lambda$ 的最大特征值，即下一档奇异值，若所有奇异值都等于 $\lambda$ 则为 $-\lambda$。定义
$$
Z=\frac{\bar U P+\bar V Q}{2},\qquad T=PZ^\top ZQ^\top,\qquad
c_J=\chi(T),\quad c_D=\chi(M),\quad
q=\sigma^2/\tau,\quad \delta=\frac{\lambda-\lambda_2}{2\lambda}.
$$
本页 $T$ 表示启动打分，与[线段分析](face.md)的分组符号阵不同。$T$ 与所选配对基无关。要求 $c_J,c_D>0$。用范数时，除 $M\ne0$ 外只需 $Z\ne0$。

**定理。** 对充分小的 $\tau>0$ 和 $q>0$，两次首达都存在，且
$$
\begin{aligned}
t_J&=\frac{\log(1/(q c_J))}{2\lambda}+O(\tau+q^\delta),
& \frac{G_J(t_J)}{\tau}&=\frac{T}{c_J}+O(\tau+q^\delta),\\
t_D&=\frac{\tau}{c_D}\big[1+O(\tau+q)\big],
& \frac{G_D(t_D)}{\tau}&=\frac{M}{c_D}+O(\tau+q).
\end{aligned} \tag{1}
$$
矩阵误差用 Frobenius 范数。对固定数据，只要 $\|\bar W\|_F$ 有统一上界且 $c_J$ 有正下界，常数可与隐藏宽度无关。不需要守恒差矩阵非退化，也无需最大奇异值单重。单重时 $T=\|Z\|^2 P Q^\top$，故打分方向与初值无关。

### 1.1　证明及首达时刻

由 logistic 权重的导数绝对值至多 $1/4$，
$$
\|F(G)-M\|_F\le K\|G\|_F,\quad
K=\tfrac14\sum_i p_i\|X_i\|_F^2,\qquad
\dot W=WJ(M)+R(W),\quad\|R(W)\|_F\le K\|W\|_F^3/2 .
$$
令 $r(t)=\sigma e^{\lambda t}$。当 $r(t)$ 小于某个固定常数时，
$$
W(t)=\sigma\bar W e^{tJ(M)}+O(r(t)^3). \tag{2}
$$
确实，先在 $\|W(u)\|_F\le 2\|\bar W\|_F r(u)$ 的区间使用常数变易公式。余项由常数乘
$\int_0^t e^{\lambda(t-u)}r(u)^3du\le r(t)^3/(2\lambda)$ 控制。取 $r$ 足够小即可排除首次离开该区间。

最大特征空间的正交基为 $\binom P Q/\sqrt2$，所以
$$
W=r[ZP^\top\ ZQ^\top]+O(r[e^{-(\lambda-\lambda_2)t}+r^2]),\qquad
G_J=r^2\{T+O(e^{-(\lambda-\lambda_2)t}+r^2)\}. \tag{3}
$$
此外 $\dot G_J/r^2$ 也等于 $2\lambda T$ 加同阶误差，直接代回微分方程即得。直接流由 $\|F(G)\|_F\le\|M\|_F+K\|G\|_F$ 先有 $G_D=O(\sigma^2+t)$，再积分得 $G_D=tM+O(\sigma^2+t^2)$。

**首达不要求从零时刻起迹单调。** 在 $r^2\le c\tau$ 时，(2) 给 $|\chi(G_J)|\le Cc\tau$，选小常数 $c$ 即可排除交点。在 $c\tau\le r^2\le C_1\tau$ 上，(3) 中两项误差一致为 $O(q^\delta+\tau)$。取 $C_1 c_J>2$，右端必已越过阈值。因此第一次交点满足 $r^2=\tau(c_J^{-1}+O(q^\delta+\tau))$，取对数及代回给出 (1)。直接流同理用 $c\tau\le t\le C_1\tau$。在这两个短区间内导数的主项还保证进度严格递增，范数情形用 $\frac{d}{dt}\chi(G(t))=\langle G,\dot G\rangle/\|G\|_F$。

### 1.2　$\tau$ 固定时保留什么

当 $\tau\downarrow0,\ q\to0$ 时，(1) 给出精确的归一化极限。固定 $\bar W$ 及足够小的 $\tau$ 再令 $\sigma\to0$，归一化首达打分仍有极限，但相对于 $T/c_J$ 可保留 $O(\tau)$ 的非线性偏差。对整个固定区间 $0<\tau_1\le\tau\le\tau_2$，只要 $\tau_2$ 足够小，这个收敛是一致的。

为验证极限存在，将时间平移为 $s=t-\lambda^{-1}\log(1/\sigma)$。在 $s\le s_0$ 且 $s_0$ 固定充分负时，(2) 给平移后的因子及其导数 $O(e^{\lambda s})$。任一局部一致收敛子列的极限满足
$$
W_*(s)= e^{\lambda s}[ZP^\top\ ZQ^\top]
 +\int_{-\infty}^{s}R(W_*(u))e^{(s-u)J(M)}\,du .
$$
子列由等度连续性取得，积分尾部用 (2) 的三次界。因 $R$ 在半径 $r$ 小球上为 $O(r^2)$-Lipschitz，两个这样的解在 $\sup_{s\le s_0}e^{-\lambda s}\|\cdot\|_F$ 下的差至多为自身乘 $O(e^{2\lambda s_0})$，故极限唯一。由 (3) 的导数界，极限进度在上述读数区间严格递增，平移后的首达时刻及打分随之一致收敛。直接流用从零分数出发的连续依赖性即可。

最大奇异值单重时，任意两个非零 $Z$ 都只相差正倍数和隐藏层正交变换。前者可由平移 $s$ 实现，后者不改变打分。由积分方程的唯一性，整个小进度区间上的极限打分都与初值无关。这一局部结论不能直接外推到[中途读数](checkpoints.md)。

## 2　接近标量梯度时的过渡

让数据和 $\sigma,\tau$ 一起变化，固定 $d$，上面的 $K$ 一致有界，$\tau$ 充分小。写
$$
M=fI+E,\qquad 0<f_{\min}\le f\le f_{\max},\qquad
L=\log(\tau/\sigma^2)\to\infty,\quad L\|E\|_{\rm op}=O(1).
$$
取 $Z_0=(\bar U+\bar V)/2$，假定 $\|\bar W\|_F$ 有界、$\|Z_0\|_F$ 一致远离零。写 $S=\operatorname{sym}E$，
$$
T_L=e^{LS/(2f)} Z_0^\top Z_0 e^{LS/(2f)},\qquad c_L=\chi(T_L).
$$
两种进度都可用，$c_L$ 有一致正下界。此时
$$
\begin{aligned}
t_J&=\frac{L-\log c_L}{2f}+O(\tau+q+\|E\|_{\rm op}),\\
G_J(t_J)/\tau&=T_L/c_L+O(\tau+q+\|E\|_{\rm op}),\\
G_D(t_D)/\tau&=I/\chi(I)+O(\tau+q+\|E\|_{\rm op}).
\end{aligned} \tag{4}
$$
若 $LE\to E_*$、$f\to f_*>0$，$\bar W$ 固定，$\tau\to0$，只需在 $T_L$ 中把 $LS/(2f)$ 换成 $\operatorname{sym}E_* /(2f_*)$ 即得极限。**白化 $Z_0$ 消除了初始 Gram 阵的方向差异。** 在这一过渡区中，即使 $Z_0^\top Z_0=cI$，首项仍正比于 $e^{LS/f}$，当 $S$ 非标量时不同方向的增益不同。

**证明。** 取右极分解 $M=R_0 H$，$H=fI+D\succ0$。先只要求 $E=o(1),\ L\|D\|_{\rm op}=O(1)$。在线性化流中旋转 $U$ 为 $U R_0$ 后，和差两项分别按 $e^{tH},e^{-tH}$ 演化。令 $Z_\pm=(\bar U R_0\pm\bar V)/2$。在 $0\le t\le L/(2f)+C$ 且 $\tau$ 足够小时，(2) 中 $r$ 与 $\rho=\sigma e^{ft}$ 一致可比，故
$$
G_J(t)=\rho^2 R_0 e^{tD} Z_+^\top Z_+ e^{tD}+O(\sigma^2+\rho^4).
$$
这里含 $Z_-$ 的乘积均为 $O(\sigma^2)$，因为 $e^{\pm tD}$ 一致有界。在 $\rho^2\asymp\tau$ 的区间内，$t=L/(2f)+O(1)$，可用 $L/(2f)$ 代替 $t$，归一到 $\rho^2$ 后的误差 $O(\|D\|_{\rm op})$。所以按 §1.1 的首达论证，(4) 中联合流两式先对
$$
\widetilde T_L= R_0 e^{LD/(2f)} Z_+^\top Z_+ e^{LD/(2f)}
$$
及其进度成立，误差 $O(\tau+q+\|D\|_{\rm op})$。$R_0\to I$ 保证其迹仍有正下界。再由 $H^2=M^\top M$ 得 $D=S+O(\|E\|_{\rm op}^2)$、$R_0=I+O(\|E\|_{\rm op})$。在 $L\|E\|_{\rm op}=O(1)$ 下，指数矩阵的差为 $O(L\|E\|_{\rm op}^2)=O(\|E\|_{\rm op})$，即得 (4)。直接流用 (1) 的短时展开。

这个推导也说明了反对称扰动什么时候会改变主项。例如 $E=A/\sqrt L$，$A^\top=-A$ 固定，则 $LD\to-A^2/(2f_*)$，所以极限中 Gram 阵两边的因子变成 $e^{-A^2/(4f_*^2)}$，这里假定 $f\to f_*>0$。对 $1/L$ 量级的扰动，反对称部分不进入 (4) 的首项。

## 3　怎样读出误选

测试分差是线性泛函 $\langle X_{\rm test},G\rangle$。若 (1) 或 (4) 右侧主项的测试分差绝对值超过矩阵余项上界乘 $\|X_{\rm test}\|_F$，就确定了真实首达时的符号。固定有限测试集上，若极限主项无平局，便得到精确的渐近误选集合。平局需单独分析，不能直接按最终严格答对计数。这个定理描述初始放大的发生条件，误选何时消退还要看后续非线性轨迹。

当 $M=fI$ 时，$T=Z_0^\top Z_0$，(1) 的误差为 $O(\tau+\sigma^2/\tau)$。若 $Z_0=0$，该结论失去依据。例如单个标量正测量下 $U_0=-V_0$ 始终保持，打分从负侧趋零，永不到达正进度。一般 $Z=0$ 时可能由较慢模态或非线性耦合决定启动。若 $M=0$，由 $\langle G,F(G)-F(0)\rangle\le0$ 知 $\|G_D\|_F^2$ 和 $\|W\|_F^2$ 均不增，故 $q\to0$ 时两流都到不了目标进度。若 $\chi(T)=0$ 或为负，仅凭该方向无法保证首次达到正迹阈值，可在 $Z\ne0$ 时改用打分范数。若 $\sigma^2/\tau$ 不趋零，初始负模态及较慢模态也可能保留。
