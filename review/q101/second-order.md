# Q107　联合流可见残差的二阶项

**X234，CONFIRMED。** 在[定理 R](face.md)的硬行内点及轨迹内部方向条件下，二阶系数存在，余项为 $O(\alpha^{-3})$。它包含两个 Gram 修正。**D204，REFUTED** 针对 `ba755de:review/q101/q101-theory.md` §5 的原二阶公式。即使 $UU^\top=VV^\top$ 且 $b_\infty=0$，这两个修正的和仍可非零。[八位 $k=11$ 反例](counterexamples.md)将差异化成标量。首项保留，命题 C 的 $4/5$ 不受影响。

## 1　适用条件与系数

沿用[定理 R §3](face.md)的有限正权成对 logistic 联合流，$G=U^\top V$，$F$ 为乘积负梯度。$d$ 为偶数，$T=\operatorname{diag}(I_{d/2},-I_{d/2})$，$W=\{I,T\}^\perp$，$\Pi=\Pi_W$。所有行在 $I+tT$（$|t|\le1$）上间隔至少为 1。迹等于 1 的硬行投影在 $W$ 上包围零。写
$$
\alpha=\operatorname{tr}G/d,\qquad b=\langle T,G\rangle/(d\alpha),\quad
B_b=I+bT,\qquad Y=\Pi G=G-\alpha B_b .
$$
要求 $\alpha\to\infty$、$G/\alpha\to B=I+b_\infty T$、$|b_\infty|<1$。可用[定理 F](face.md)、[配对定理](matching.md)或在满足 [(I)](flow.md) 时用[全局选解](tame.md)与[最大秩定理](max-rank.md)保证。平衡初值均不满足 (I)。

令 $\phi(Y)=\log\sum_{\rm hard}p_i e^{-\langle X_i,Y\rangle}$，$Y_*=\arg\min_W\phi$。写 $S=\operatorname{sym}Y_*$，$A=\operatorname{skew}Y_*$。期望按 $Y_*$ 处倾斜后的硬行概率计算。定义
$$
\begin{aligned}
Z_i&=X_i-I/d,\qquad
\mathcal K=d\,\mathbb E[Z_i\otimes Z_i]=2\mathcal H\quad\text{在 }W\text{ 上},\\
Q(h,h)&=\tfrac d2\mathbb E[Z_i\langle Z_i,h\rangle^2],\qquad
\mathcal S_B H=(BH+HB)/2=P_B H/2,\\
D&=\mathcal S_B^{-1}S,\qquad e_1=\mathcal K^{-1}D .
\end{aligned}
$$
$\mathcal S_B$ 保持 $W$、保持其正交补并正定。$\mathcal K$ 在 $W$ 上正定。$D$ 只依赖硬行与选点。一般不允许交换这两个算子的次序。

**系数的计算。** 写 $\Delta=UU^\top-VV^\top$，$R=\lim U/\sqrt\alpha=\lim V/\sqrt\alpha$，$R^\top R=B$。定义
$$
\begin{aligned}
L_0&=P_B^{-1}(B Y_*^\top+Y_* B+R^\top\Delta R),\\
K_0&=P_B^{-1}(B Y_*+Y_*^\top B-R^\top\Delta R),\\
Z_0&=[\Delta R+R(Y_*^\top-L_0)]B^{-1},\\
C&=\tfrac12(Z_0^\top Z_0-L_0D-DK_0).
\end{aligned}
$$
这里 $L_0,K_0$ 分别是两侧 Gram 的常数项。$Z_0$ 表示两因子之差的系数，与上式中心化训练行 $Z_i$ 无关。平衡时 $\Delta=0$，$Z_0^\top Z_0$ 中 $R$ 只通过 $B$ 出现，可直接取 $R=B^{1/2}$。

**结论。**
$$
\begin{aligned}
b&=b_\infty-\frac{\langle T-b_\infty I,C\rangle}{2d\alpha^2}+O(\alpha^{-3}),\\
Y&=Y_*+e_1/\alpha+e_2/\alpha^2+O(\alpha^{-3}),\\
e_2&=(\mathcal S_B\mathcal K)^{-1}
[e_1+\operatorname{sym}e_1+\mathcal S_B Q(e_1,e_1)+\Pi C].
\end{aligned} \tag{1}
$$
常数可依赖数据、轨迹及选点。用即时 $b$ 代替 $b_\infty$，用 $U/\sqrt\alpha$ 代替 $R$，对 $Y$ 的近似仍有同一余项阶。仅把 $\mathcal K$ 换成 $\mathcal S_B\mathcal K$ 会遗漏 $Q$ 上的算子和 $C$。

## 2　从原始更新到余项

记 $e=Y-Y_*$、$L=U^\top U$、$K=V^\top V$，实际流为 $\dot U=VF^\top$、$\dot V=UF$、$\dot G=LF+FK$。归一化
$$
\Phi=d e^{\alpha-\phi(Y)}F,\quad J=(L\Phi+\Phi K)/(2\alpha),
\quad \rho=\operatorname{tr}J/d.
$$
由[定理 R](face.md)已知 $e=e_1/\alpha+O(\alpha^{-2})$，$b=b_\infty+O(\alpha^{-2})$，$L,K=\alpha B_b+O(1)$，$U-V=O(\alpha^{-1/2})$。硬行以外的贡献与 logistic 尾误差为指数小。对有限和展开，因 $\mathbb E Z_i=0$，
$$
\Phi=I-\mathcal K e+Q(e,e)+O(\alpha^{-3})
=I-D/\alpha+O(\alpha^{-2}).
$$
具体地，$\Phi-I$ 的硬层主项为 $d\mathbb E[Z_i e^{-\langle Z_i,e\rangle}]/\mathbb E[e^{-\langle Z_i,e\rangle}]$，分母从二次项开始偏离 1。

由 $L+K=2\operatorname{sym}G+(U-V)^\top(U-V)$，先有 $J=\mathcal S_{B_b}\Phi+\operatorname{sym}Y/\alpha+O(\alpha^{-2})$，$\rho=1+O(\alpha^{-2})$。于是 $U_\alpha=V\Phi^\top/(2\alpha\rho)=V/(2\alpha)+O(\alpha^{-3/2})$。故 $(U/\sqrt\alpha)_\alpha=O(\alpha^{-2})$，积分得 $U/\sqrt\alpha=R+O(\alpha^{-1})$，$V$ 同理，极限由乘积给出 $R^\top R=B$。

用守恒的 $\Delta$ 展开 $L^2=GG^\top+U^\top\Delta U$。减去 $\alpha^2 B_b^2$ 并除以 $\alpha$，即有
$$
P_{B_b}(L-\alpha B_b)=B Y_*^\top+Y_* B+R^\top\Delta R+O(\alpha^{-1}).
$$
另一侧用 $K^2=G^\top G-V^\top\Delta V$。两算子的逆一致有界，故 $L-\alpha B_b=L_0+O(\alpha^{-1})$，$K-\alpha B_b=K_0+O(\alpha^{-1})$。再代入 $(U-V)G^\top=\Delta U+U(G^\top-L)$，得 $\sqrt\alpha(U-V)=Z_0+O(\alpha^{-1})$。将 $J$ 中 $\Phi$ 拆成 $I$ 和 $\Phi-I$，得到
$$
J=\mathcal S_{B_b}\Phi+\operatorname{sym}Y/\alpha+C/\alpha^2+O(\alpha^{-3}). \tag{2}
$$
$Z_0^\top Z_0/2$ 来自精确 Gram 和，$-(L_0D+DK_0)/2$ 来自常数 Gram 与一阶数据力的乘积。这两项均在 Mac §5 步骤 4 的高阶余项内，不能在匹配二阶时丢弃。

由 $G_\alpha=J/\rho$ 和 $b_\alpha=\langle T-bI,J\rangle/(d\alpha\rho)$，式 (2) 在 $T-bI$ 上的首两项均消失至指数小量，积分即得式 (1) 的 $b$。投影到 $W$ 后 $\Pi J=O(\alpha^{-1})$，所以时钟因子 $1/\rho$ 只影响三阶及以上。$\mathcal S_{B_b}$ 替换为 $\mathcal S_B$ 作用在 $\Phi-I$ 上也只引入三阶误差。故
$$
e_\alpha=-\mathcal S_B\mathcal K e+
S/\alpha+[\operatorname{sym}e_1+\mathcal S_B Q(e_1,e_1)+\Pi C]/\alpha^2
+O(\alpha^{-3}).
$$
把式 (1) 定义的 $e_1/\alpha+e_2/\alpha^2$ 从解中减去，所得余项 $r$ 满足 $r_\alpha=-\mathcal S_B\mathcal K r+O(\alpha^{-3})$。$\mathcal S_B\mathcal K$ 与正定对称算子 $\mathcal K^{1/2}\mathcal S_B\mathcal K^{1/2}$ 相似，指数核卷积给出 $r=O(\alpha^{-3})$。这一步没有对已知的大 $O$ 余项求导。

**平衡且 $b_\infty=0$。** 此时 $L_0=K_0=D=S$，$Z_0=-RA$，式 (1) 化为
$$
\boxed{\ e_2=\mathcal K^{-1}
 [e_1+\operatorname{sym}e_1+Q(e_1,e_1)-\Pi(S^2+A^2/2)] .\ } \tag{3}
$$
在[标量反例](counterexamples.md)中 $Y_*=y_*D_0$，$D_0=\operatorname{diag}(3,-1,-1,-1,3,-1,-1,-1)$，$D_0^2=3I+2D_0$。$A=0$，遗漏项恰为 $-2y_*^2D_0$，严格非零。原报告总体还需使用 $Y_*=\Pi[\lambda E_{15}+\log(1-\gamma^2)E_{55}]$，参见[完整硬层配权](matching.md)。单读 $15,51$ 首项时可忽略对角残差，代入式 (1) 时则需保留。

## 3　平衡流的有限时刻进入判据

这里专用八位掩码、$n$ 条等权行（计重数）、硬行内点和 $\Delta=0$。不预设极限方向。一个可从存档标量读数代入的办法是直接限制硬层势函数。用 $\ell_-,\ell_+$ 表示 $\mathcal K$ 在 $W$ 上的最小和最大特征值。设某时刻 $\alpha=a$，$b=b_0$，$r_0=\|Y-Y_*\|_F$。任选 $r>r_0$、$|b_0|<\beta<1$，定义
$$
\begin{aligned}
u&=8\log[1+\ell_+(e^{2r_0}-1-2r_0)/32],\qquad
l=8\log[1+\ell_-(e^{-2r}-1+2r)/32],\\
M&=\|Y_*\|_F+r,\quad \epsilon=M/a,\quad \delta=a^{-2},\quad
h=[(16+\delta)\epsilon+\sqrt8(1+\beta)\delta]/8 .
\end{aligned}
$$
若 $a\ge4/(1-\beta)$，$u<l$，$h<1$，且
$$
\begin{aligned}
16e^{-a+2M}+32n e^{-(1-\beta)a/2+6M}&<\delta,\\
(1+\beta)h&<(\beta-|b_0|)(1-h),\\
\epsilon+(1+\beta+\epsilon)\delta&<(1-\beta-\epsilon)l/r ,
\end{aligned} \tag{4}
$$
则 $\alpha$ 此后严格递增至无穷，$\|Y-Y_*\|_F<r$，$b$ 收敛且 $|b_\infty|<\beta$，从而可用式 (1)。

**证明。** 令 $\psi=8[\phi(Y)-\phi(Y_*)]$，$v=\nabla_W\psi$。在 $Y_*$ 处的硬行权重下，$\psi=8\log\mathbb E e^{-\langle X_i,e\rangle}$。随机变量 $x=-\langle X_i,e\rangle$ 均值为零，方差为 $\langle e,\mathcal K e\rangle/8$，$|x|\le2\|e\|_F$。由 $(e^x-1-x)/x^2=\int_0^1(1-t)e^{tx}dt$ 单调递增得初始 $\psi\le u$，半径 $r$ 的球面上 $\psi\ge l$。要阻止离开球，只需阻止 $\psi$ 首次增到 $l$。

暂设 $\alpha\ge a,\ |b|\le\beta,\ \|e\|_F\le r$。硬行分差至少 $\alpha-2M$，非硬行至少 $\alpha+(1-\beta)\alpha/2-4M$，后者用 $\|X_i\|_F\le4$。由一条硬行给出 $e^{\phi(Y)}\ge e^{-2M}$。故 $\Phi=I-v+E$，$\|I-v\|_F\le16$，$\|E\|_F\le\alpha^{-2}$。确切地，硬行 logistic 权重相对尾误差不超过 $e^{-\alpha+2M}$，其余行总贡献至多 $32n e^{-(1-\beta)\alpha/2+6M}$。两者乘 $\alpha^2$ 在本区间均不增。

记 $D_L=L/\alpha-B_b,D_K=K/\alpha-B_b$。平衡给 $\|L\|_F^2=\|K\|_F^2=\|G\|_F^2$，且 $L+K\succeq G+G^\top$。展开平方即得
$$
(\|D_L\|_F+\|D_K\|_F)/2
\le\sqrt{(\|D_L\|_F^2+\|D_K\|_F^2)/2}
\le \|Y\|_F/\alpha\le M/\alpha.
$$
令 $J=\mathcal S_{B_b}(I-v)+H$，则 $H=\mathcal S_{B_b} E+(D_L\Phi+\Phi D_K)/2$。对任意 $P$，由 Frobenius 内积不等式，
$$
|\langle P,H\rangle|\le\|P\|_{\rm op}
\left[\sqrt8(1+\beta)\alpha^{-2}+(16+\delta) M/\alpha\right]
\le8\|P\|_{\rm op}ha/\alpha .
$$
取 $I,T-bI$ 分别得 $\rho\ge1-h$ 和 $|b_\alpha|\le(1+\beta)ha/[(1-h)\alpha^2]$。积分及式 (4) 排除 $|b|$ 到达 $\beta$。又
$\|H\|_F\le\epsilon(1+\|v\|_F)+(1+\beta+\epsilon)\delta$。在 $\psi=l$ 时凸性给 $\|v\|_F\ge l/r$，故
$$
\rho\psi_\alpha
\le -(1-\beta-\epsilon)\|v\|_F^2+[\epsilon+(1+\beta+\epsilon)\delta]\|v\|_F<0 .
$$
这排除首次到达。由于 $\dot\alpha=2\alpha e^{-\alpha+\phi(Y)}\rho/8$，有界进度会使其导数有严格正下界。故 $\alpha\to\infty$，$b_\alpha$ 可积，结论成立。

## 4　对照 Mac 的 128 份记录

**先查初值与进入条件。** `ba755de:review/checks-indep/q101/q101_threshold.py` 的 `part_flows` 取 $U_0=V_0=(I_8,0)^\top/\sqrt2$，故 $G_0=I/2$，$\Delta=0$。$k=8$ 的 112、115、117、124、128、130 未进入原残差实验，其中 112、130 见[边界复核](sampling.md)。其余 122 份用原抽样器重建训练行，以保留重数的硬行求解 $Y_*$。在 $W$ 的正交基中记硬行坐标为 $z_i$，求解所得概率、均值与协方差为 $p_i',m,C'$。内半径下界取
$$
\eta=1/\max_i\|(C')^{-1}(z_i-m)\|-\|m\| .
$$
因为非负权重 $p_i'[1+(z_i-m)^\top(C')^{-1}v]$ 表示 $m+v$。以此值代入[定理 F 式 (2)](face.md)，按其记号取最优 $\beta_F=\sqrt{g\max(16,C)}$，在 $\alpha=256$ 无一通过。式 (4) 取 $r=1.5,\beta=0.1$ 的结果如下。判据本身为解析充分条件，存档、积分和谱界代入均为浮点诊断，未包围真实轨迹。未通过不能推出端点选择。

**再比较系数。** 以 $\alpha$ 为时钟独立积分直接流与平衡乘积方程，后者每步由 SVD 计算两个 Gram 平方根，保留全量 logistic 行。相对原脚本的因子积分，在 $8,16,32,64,128,256$ 六个读数上，两种流的 $\|Y-Y_*\|_F$、$\alpha b$、原二项相对误差的最大绝对差小于 $2\times10^{-9}$。$\|Y_*\|_F$、最小曲率和原两系数范数的相对差小于 $3.2\times10^{-12}$。

下表均在 $\alpha=256$，取各档有存档轨迹的全部样本最大值。首项变化为 $\|e_1(b)-e_1(0)\|_F/\|e_1(0)\|_F$。三列二项误差的统一分母也为 $\|e_1(0)\|_F$，分子为 $\|\alpha(Y-Y_*)-e_1-e_2/\alpha\|_F$。原式取 $b=0$ 且省去 $C$，中间一列代入即时 $b$ 仍省去 $C$，末列代入即时 $b$ 和完整式 (1)。

| $k$ | 式 (4) 通过数 | 最大 $\lvert b\rvert$ | 首项变化 | 原式 | 仅改选点 | 完整式 |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 0/26 | 0.01893 | 0.00915 | 14.7753 | 14.7472 | 14.7793 |
| 12 | 22/32 | 0.03553 | 0.01315 | 0.04089 | 0.03886 | 0.03693 |
| 16 | 32/32 | 0.01909 | 0.01138 | 0.01360 | 0.01386 | 0.00882 |
| 32 | 32/32 | 0.01300 | 0.00960 | 0.00944 | 0.00275 | 0.00120 |

$k=8$ 时 $\log\ell_-$ 与 $\log\|Y_*\|_F$ 的样本相关为 $-0.986$，直接流残差误差中位数 0.03894。种子 105 有 $\ell_-\approx0.000599$、$\|Y_*\|_F\approx60.64$、直接流误差 34.03。此档 7 份完整二项相对误差大于 1。在固定进度下修正式也可能更差，这些数据无法判断临界极限。$k=12$ 种子 121 的首项变化达到 1.315%，说明忽略选点会掩盖二阶效应。这里比较的是有限进度误差，否证原公式依赖式 (3) 和解析反例。

**复现。** 需有 Mac 提交对象 `ba755de`。在 `review/checks-indep` 运行
~~~sh
OPENBLAS_NUM_THREADS=1 python -IB q107_second.py > out/q107_second.csv
python -IB q107_second_entry.py > out/q107_second_entry.csv
~~~
[轨迹脚本](../checks-indep/q107_second.py)与[逐份结果](../checks-indep/out/q107_second.csv)保留空行字段表示原实验跳过。[进入判据](../checks-indep/q107_second_entry.py)与[逐项余量](../checks-indep/out/q107_second_entry.csv)读取原存档，最后六列全正才通过。非平衡初值对照见[跨分支复核](cross-review.md)。
