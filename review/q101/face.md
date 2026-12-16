# Q101　恢复整条最优线段时，流选在何处

**线段的端点在一半测试上平局。** 当数据恢复核范数最优线段时，静态证书无法单独推出训练最终严格答对。这里给出有限时刻可检验的条件，保证归一化因子不再走到端点。在原试点 $k=16$，这个条件只用到硬约束凸包、一次训练损失和两个最小奇异值。§3 进一步把命题 C 的次主阶机制推广到这样的有限样本。满足 (I) 时，[定理 H](max-rank.md)已保证选中内点。本页的判据也可用于不满足 (I) 的轨迹。另见[端点必要条件](endpoint.md)和[单组起点的误选](rank-endpoint.md)。

## 1　沿轨迹给出剩余弧长上界

令 $d$ 为偶数，$T=\operatorname{diag}(I_{d/2},-I_{d/2})$，$\mathcal W=\{I,T\}^\perp$，$\Pi$ 是正交投影。要求每个训练行 $X_i$ 满足

$$
\langle I+bT,X_i\rangle\ge1\qquad(-1\le b\le1).
$$

取 $\operatorname{tr}X_i=1$ 的行为硬行，即集合 $\mathcal I$。它们自动满足 $\langle T,X_i\rangle=0$。设某个 $\eta>0$ 使

$$
\min_{i\in\mathcal I}\langle X_i,Y\rangle\le-\eta\|Y\|_F
\qquad(Y\in\mathcal W). \tag{1}
$$

这等价于硬行投影凸包含以原点为心的半径 $\eta$ 闭球。[抽样定理 1](sampling.md)说明此时两种总体解集都已恢复。式 (1) 强于该定理的充要条件，特别是边界恢复样本不一定满足它。

允许每条样本带固定正权重 $p_i$，将权重整体重标到 $\min_i p_i=1$，这只改变时间单位。下文 $L=\sum p_i\log(1+e^{-m_i})$、$F=\sum p_i w_iX_i$、$w_i=(1+e^{m_i})^{-1}$。等权时沿用[定理 A](flow.md)的联合流，$G=U^\top V$，$S=(\|U\|_F^2+\|V\|_F^2)/2$，$L$ 为总 logistic 损失，$f=-\log(e^L-1)$。设某时刻 $t_0$ 满足 $f>0$。定义

$$
Z=[u\ v]=[U\ V]/\sqrt S,\quad Y=u^\top v,\quad
\theta=f/S,\quad g=1/d-\theta,\quad C=\sqrt{\eta^{-2}+d}.
$$

下标 0 指该时刻。约定 $\sigma_{\min}(u)=\min_{\|z\|_2=1}\|uz\|_2$，行数少于列数时为零。此页 $Y$ 只在 §1–2 表示按 $S$ 归一化的乘积。

**定理 F（有限时刻判据）。** 若存在 $\beta>0$ 使
$$
2d g_0\le\beta^2,\qquad
\min(\sigma_{\min}(u_0),\sigma_{\min}(v_0))>
\beta+\sqrt{2g_0/\theta_0}+C g_0/\beta, \tag{2}
$$
则以后两侧最小奇异值始终大于 $\beta$。从 $t_0$ 起，$Z$ 的总弧长至多
$$
\sqrt{2g_0/\theta_0}+C g_0/\beta .
$$
存在 $b_\infty$ 使
$$
\frac{G}{\min_i\langle G,X_i\rangle}\longrightarrow I+b_\infty T,\qquad
|b_\infty|\le 1-d\beta^2<1 .
$$
因此八位测试的每一项最终严格为正。该判据不要求初值拼接满列秩，也不需要在最优解集中预选一个点。

**证明。** 写 $D=1-e^{-L}$，$F$ 为总损失的乘积负梯度，$\rho=\langle Y,F/D\rangle$，$K=F/(D\rho)$。在正间隔阶段，$\rho\ge\theta>0$，因为 $m_i\ge f$ 且 $D=1-\prod_i(1-w_i)^{p_i}\le\sum_i p_iw_i$，后式由 Bernoulli 不等式得到。取 $x=\log\sqrt S$。由 $\dot x=D\rho>0$ 和下式 (3) 可知 $x$ 趋于无穷。否则有界参数使 $D$ 有正下界，而 $\rho\ge\theta\ge\theta_0>0$。以下撇号对 $x$ 求导。用 $\dot x=D\rho$ 及 $\langle Z,Z'\rangle=0$ 得
$$
u'=vK^\top-u,\quad v'=uK-v,\quad a=\|Z'\|_F,\qquad
-g'=\rho a^2+2(\rho-\theta). \tag{3}
$$
定义 $H=(I+\langle T,Y\rangle T)/d$。因 $\|Y\|_*\le1$，$H$ 位于缩小 $d$ 倍的可行线段上。硬行给出
$$
\theta\le\min_{i\in\mathcal I}\langle X_i,Y\rangle
\le\operatorname{tr}Y/d-\eta\|\Pi Y\|_F\le1/d.
$$
故 $g\ge0$，$1-\operatorname{tr}Y\le dg$，$\|H-Y\|_F^2=(1-\operatorname{tr}Y)^2/d+\|\Pi Y\|_F^2\le C^2g^2$。有限时刻 $f<\min_i m_i$，所以 $g>0$。

在两侧最小奇异值均至少为 $\beta$ 的区间，取 $Y$ 的任意正交极因子 $Q$，令 $E=K-Q,\ R=u-vQ^\top,\ h=\|R\|_F^2=2(1-\|Y\|_*)\le2dg_0$。由 $QY^\top Q=Y$，
$$
\begin{aligned}
a^2&=2h+\|uE\|_F^2+\|vE^\top\|_F^2
       +2\langle R^\top RQ,E\rangle\\
&\ge 2h+2\beta^2\|E\|_F^2-2h\|E\|_F
 \ge h+\beta^2\|E\|_F^2 .
\end{aligned} \tag{4}
$$
最后一步用 $h\le\beta^2$。另一方面 $\langle H,F/D\rangle\ge 1/d$，而 $\langle H-Y,Q\rangle\le1-\|Y\|_*=h/2$。因而
$$
g\le\rho-\theta+\rho\langle H-Y,K\rangle
   \le -g'/2+\rho a Cg/\beta . \tag{5}
$$
若 $a\ge\sqrt{2g/\theta_0}$，由 (3) 有 $a\le-g'/\sqrt{2g\theta_0}$。若 $a$ 更小，(5) 乘 $a/g$ 并用 (3)，两种情形都得到
$$
a\le(-g')\left(\frac1{\sqrt{2g\theta_0}}+\frac C\beta\right).
$$
积分即得弧长上界。最小奇异值变化不超过所走弧长，故 (2) 排除首次离开该区间。于是 $Z$ 收敛。取 $x_n\to\infty$ 使 $-g'(x_n)\to0$，由 (3) 知 $a\to0$、$\rho-\theta\to0$ 沿此列成立，代入 (5) 得 $g\to0$。于是 $\|u-v\|_F^2=2(1-\operatorname{tr}Y)\to0$。极限 $Y_\infty=u_\infty^\top u_\infty\succeq\beta^2 I$ 且 $H-Y\to0$，从而 $Y_\infty=(I+b_\infty T)/d$。最小训练分差除以 $S$ 趋于 $1/d$，结论成立。

## 2　原始 32 份样本如何代入

$d=8$，取 $\eta=0.06,\ \beta=7/50$。[整数内半径证书](inradius.md)给出 32 份训练集逐一成立的 (1)，实际最小下界为 $0.0620$。此时 $C<17$。若在某个有限时刻
$$
S/f\le8.02,\quad f>0,\qquad
\min\{\sigma_{\min}(U),\sigma_{\min}(V)\}/\sqrt S\ge 1/4, \tag{6}
$$
则 $g_0\le1/3208$，$2dg_0<\beta^2$，(2) 右边小于 $0.14+0.071+0.038<0.25$。故 $|b_\infty|\le0.8432$。按最小训练分差归一化，单比特测试的极限分差至少为 $0.0784$。

还有一个**从证书时刻起就成立**的结论。对每个坐标 $j$，
$$
Y_{jj}=\tfrac12(\|u_j\|^2+\|v_j\|^2-\|u_j-v_j\|^2)
\ge \beta^2-8g_0,\qquad
\sum_{i\ne j}|Y_{ij}|\le\sqrt7\,g_0/\eta .
$$
两式相减再除以 2，得从该时刻起每个单比特原始分差均大于 $0.0016 S$。这不定位更早的最后一次误选。

[轨迹包围方法](validation.md)给出 $S/f$ 上界和参数误差 $E$。对近似因子 $\widetilde U$ 令 $A=\widetilde U^\top\widetilde U,\ c=\operatorname{tr}A/8$。则 $\sigma_{\min}(U)\ge\sqrt{c-\|A-cI\|_{\rm op}}-E$，只在根号内为正时使用。$V$ 同理。除以 $\sqrt S$ 上界、向下取到小数点后 12 位即可核验 (6)。[判定程序](../checks-indep/q101_face.py)还在该时刻记录组间偏差与残差距离，供[样本次主阶判据](sampled-c.md)进一步约束极限点。未找到满足 (6) 的时刻不意味着流会走向端点。

## 3　从样本残差到命题 C

恢复主阶解集后，有限数据的影响仍可留在有界的残差和衰减项中。下文回到[局部定理 §3](local.md)的记号，$Y$ 改指**未归一化**的可辨识残差
$$
\alpha=\operatorname{tr}G/d,\quad b=\langle T,G\rangle/(d\alpha),\quad
B_b=I+bT,\qquad Y=\Pi G=G-\alpha B_b .
$$

每条训练行允许固定正权重 $p_i$。定义
$$
\phi(Y)=\log\sum_{i\in\mathcal I}p_i e^{-\langle X_i,Y\rangle},\quad
Y_*=\arg\min_{Y\in\mathcal W}\phi(Y),\quad
\mathcal H=\tfrac d2\nabla^2_{\mathcal W}\phi(Y_*).
$$
记 $M(Y)$ 为相应概率下硬行的均值。它满足 $\operatorname{tr}M=1$、$\langle T,M\rangle=0$ 和 $-\nabla_{\mathcal W}\phi=M-I/d$。条件 (1) 使 $\phi\ge\eta\|Y\|_F+\min_{\mathcal I}\log p_i$，且 Hessian 为严格正定的协方差算子。故 $Y_*$ 存在、唯一且 $M(Y_*)=I/d$。

**定理 R（任意正权重与硬行内点）。** 假设 (1)，且训练行及分组满足 §1 的条件。

- 直接流从任意初值出发，$\alpha\to\infty$、$G/\alpha\to I$，某个 $\nu>0$ 使 $Y=Y_*+O(e^{-\nu\alpha})$，$\langle T,G\rangle$ 趋于常数，误差亦为指数阶。
- 联合流若 $\alpha\to\infty$ 且 $G/\alpha\to B=I+b_\infty T$ 且 $|b_\infty|<1$，令 $P_B A=BA+AB$，则
  $$
  b=b_\infty+O(\alpha^{-2}),\qquad
  \boxed{\quad Y=Y_*+\alpha^{-1}\mathcal H^{-1}P_B^{-1}
         \operatorname{sym}Y_*+O(\alpha^{-2}).\quad} \tag{7}
  $$

上述主阶条件对原 32 份 $k=16$ 的等权直接流由[定理 A](flow.md)与内半径给出。联合流可由 (2) 验证。对一般正权重，联合流仍假设对应的主阶条件，未把等权的数值证书用于另一条轨迹。

**证明。** 对直接流，$\|F\|_F\ge\langle I,F\rangle/\sqrt d\ge D/\sqrt d$。由 $-\dot L=\|F\|_F^2$ 得 $L\to0$，且 $\dot f=\|F\|_F^2/D\ge\|\dot G\|_F/\sqrt d$。故 $\|G\|_F\le\sqrt d f+O(1)$。当 $f>0$ 时，$G/f$ 是单位间隔可行解，任一聚点的 Frobenius 范数至多为 $\sqrt d$。(1) 使 $I$ 成为唯一最小 Frobenius 范数解，故 $G/f\to I$，同时 $\alpha\sim f\to\infty$。这个证明不依赖参数对齐。

两种情形都有 $Y=o(\alpha)$。非硬行是关于 $b$ 的仿射函数，在 $[-1,1]$ 上不小于 1，且在 0 处大于 1，故在任意严格内点处都大于 1。因行数有限，非硬行和 logistic 尾部误差在负梯度中均指数小，即存在 $\kappa>0$ 使
$$
F=e^{-\alpha+\phi(Y)}\big[M(Y)+O(e^{-\kappa\alpha})\big].
$$
直接流除以 $\dot\alpha$ 可得 $Y_\alpha=-d\nabla\phi(Y)+O(e^{-\kappa\alpha})$，$T$ 坐标的导数为指数阶。

对联合流，写 $L_U=U^\top U,\ K_V=V^\top V,\ \Delta=UU^\top-VV^\top$。由守恒量与
$$
L_U^2=GG^\top+U^\top\Delta U,\qquad K_V^2=G^\top G-V^\top\Delta V
$$
先由算子范数二次不等式得 $L_U,K_V=O(\alpha)$，再由正定平方根的连续性得二者除以 $\alpha$ 均趋于 $B$。设 $J=\dot G/(\alpha e^{-\alpha+\phi(Y)})$，则
$$
J=P_{B_b}M(Y)+o(1),\qquad
\operatorname{tr}J=2+o(1),\qquad
Y_\alpha=-\tfrac d2 P_{B_b}\nabla\phi(Y)+o(1).
$$
特别地，$\alpha$ 最终严格递增。这里使用 $P_{B_b}$ 保持 $\mathcal W$。

两式都形如 $Y_\alpha=-A_\alpha\nabla\phi+r_\alpha$，其中 $A_\alpha$ 一致正定有界，$r_\alpha=o(1)$。在任意固定正子水平差 $\phi-\phi(Y_*)\ge\delta>0$ 上，$\|\nabla\phi\|$ 有正下界。紧集内由唯一驻点给出，紧集外由凸性及上述线性增长给出。故充分晚时在该区域 $\phi_\alpha\le-c_\delta<0$。轨迹必进入且留在更低的子水平内，$Y\to Y_*$。

直接流在 $Y_*$ 邻域用强凸性和指数小扰动即得某个指数速率。进一步令
$\kappa_0=\min(\{1\}\cup\{\operatorname{tr}X_i-1:i\notin\mathcal I\})$，$h_0=2\lambda_{\min}(\mathcal H)$。
此时 $Y,\langle T,G\rangle$ 均有界，故直接流的外部扰动可取 $O(e^{-\kappa_0\alpha})$。$r=\|Y-Y_*\|_F$ 满足
$D^+r\le(-h_0+C'r)r+C'e^{-\kappa_0\alpha}$。初步指数界给出 $\int r\,d\alpha<\infty$，用积分因子得 $r=O(e^{-\min(h_0,\kappa_0)\alpha})$，两指数相等时右侧再乘 $\alpha$。命题 C 中 $h_0=3/8,\ \kappa_0=1/2$，恢复 C7 的指数上界。

联合流此时 $Y=O(1)$，上述平方恒等式给出 $L_U,K_V=\alpha B_b+O(1)$。例如
$L_U(L_U-\alpha B_b)+(L_U-\alpha B_b)\alpha B_b=L_U^2-\alpha^2 B_b^2=O(\alpha)$，
两侧乘子的最小特征值均为 $\Omega(\alpha)$。故 $r_\alpha=O(1/\alpha)$。对 $\sqrt{\phi(Y)-\phi(Y_*)}$ 取右导数，局部强凸性给出上界 $-c\sqrt{\phi(Y)-\phi(Y_*)}+C'/\alpha$，与指数核卷积得 $Y-Y_*=O(1/\alpha)$。

最后 $(U-V)G^\top=\Delta U+U(G^\top-L_U)$ 给出 $U-V=O(\alpha^{-1/2})$。将 $M=I/d+O(1/\alpha)$ 代入 $J$，利用 $L_U+K_V=G+G^\top+(U-V)^\top(U-V)$，得
$$
J=P_{B_b}M+\frac{2\operatorname{sym}Y}{d\alpha}+O(\alpha^{-2}),\quad
\operatorname{tr}J=2+O(\alpha^{-2}),\quad
\langle T,J\rangle=2b+O(\alpha^{-2}).
$$
于是 $b_\alpha=O(\alpha^{-3})$。投影并用 $M-I/d=-(2/d)\mathcal H(Y-Y_*)+O(\alpha^{-2})$，得
$$
(Y-Y_*)_\alpha=-P_B\mathcal H(Y-Y_*)+\operatorname{sym}Y_*/\alpha+O(\alpha^{-2}).
$$
$P_B\mathcal H$ 与对称正定算子相似，减去 (7) 的首个修正项后卷积即得余项。

**对原命题的含义。** 代入原报告的完整硬层与配权，$\mathcal H$ 正是原来的数据曲率，$\operatorname{sym}Y_*$ 的跨组系数为 $\lambda/2$。$P_B$ 在该方向乘 2，$\mathcal H$ 乘 $5/16$，所以正反两项修正都是 $4\lambda/(5\alpha)$。一般抽样下 $\mathcal H$ 可以混合对称和反对称项，(7) 不保证两个坐标系数相等。若 (1) 失败，主阶解也可能改变，应回到[静态证书](certificates.md)和[全局选解问题](flow.md)。[配对定理](matching.md)给出多条匹配的选点保证和正反系数异号的完整总体例子。[端点分析](endpoint.md)处理 (I) 下另一个方向的必要条件。
