# Q101　半样本的端点总量校正

**控制每行所需的校正量时，直接用 §5 的正弦权重。** 它给出所需端点总量的近似匹配，允许在各项中删去自身的随机涨落。§1–4 独立给出可逆性，适用于任意右端，但逐行上界较弱。

沿用[半样本引理](resolvent.md)的 $A,E_i,J_i,R(z),P(z)$ 和图模型。以下 $B$ 专指无符号关联矩阵，第 $e=(i,j)$ 行是 $b_e^\top=(e_i+e_j)^\top$。设
$$
 \eta=p^{-0.68},\qquad \beta=p^{-0.36},\qquad
 R=R(\beta),\qquad K=R(\eta).
$$
条件于矩阵后，取 $v\sim N(0,K)$，$\sigma_e=\operatorname{sgn}(v_e)$，$D_x=\operatorname{diag}(x)$。这包括下述独立标准高斯 $Z,g$ 所给的情形，
$$
 v=(AA^\top+\eta^2 I)^{-1}
          (-\sqrt\eta\, A Z+\eta^{3/2}g).
$$
也允许取 $K=\eta R(\eta)^2$，对应去掉 $Z$ 的版本。所有 $\widetilde O$ 只省略对数幂和常数。对任意固定 $D>0$，下述同时事件的概率至少 $1-O_D(p^{-D})$，常数可依赖 $D$。

**引理。** 对每个 $x$ 满足两组分量和相等，
$$
 \boxed{\quad x^\top M x\ge c p\|x\|^2,\qquad
 M=B^\top D_\sigma R D_\sigma B .\quad} \tag{1}
$$
另外
$$
 \|R D_\sigma B\|_{2\to\infty}\le\widetilde O(\beta^{-1/2}).
 \tag{2}
$$
特别地，令 $V$ 表示两组各自分量和为零的子空间，$\Pi_V$ 为正交投影。给定任意 $d\in V$、$\|d\|_\infty\le\widetilde O(\sqrt p)$，在 $V$ 上解
$$
 \Pi_V M h=d/\sqrt p.
$$
则 $\|h\|\le\widetilde O(p^{-1/2})$，且 $u=R D_\sigma B h$ 满足
$$
 \|u\|_\infty\le\widetilde O(p^{-0.32}),\qquad
 \|A^\top u\|\le\widetilde O(\sqrt\beta).
 \tag{3}
$$
后一式用 $u^\top R^{-1}u= h^\top M h=\langle h,d\rangle/\sqrt p\le\widetilde O(1)$。这些结论允许 $d$ 依赖全部随机数。若方程右端直接取 $d$，(3) 中两项分别增到 $\widetilde O(p^{0.18})$ 和 $\widetilde O(\sqrt{p\beta})$。

## 1　矩阵条件和入射行以外的估计

记 $Q(z)=A(z^2I+A^\top A)^{-1}$。以下是所需的确定性条件，$\circ$ 表示逐项乘法，
$$
 \begin{gathered}
 c\le K_{ee},R_{ee}\le C,\quad
 \|K\|_{\rm op}\le\eta^{-1},\quad \|R\|_{\rm op}\le\beta^{-1},
 \quad \max_i\big(\|K_{E_i,E_i}\|_{\rm op}+\|R_{E_i,E_i}\|_{\rm op}\big)\le C,\\
 \|K\circ (B B^\top)\|_{\rm op}\le C,\qquad
 \|B\|_{\rm op}\le C\sqrt p,\qquad
 \|Bx\|\ge c\sqrt p\|x\|\quad (\text{两组分量和相等}),\\
 \max_{e\ne f}|K_{ef}|\le\widetilde O((p\eta)^{-1/2}),\qquad
 \max_{j,e\notin E_j}\sum_{f\in E_j}|R_{ef}|^2\le\widetilde O(1/(p\beta)).
 \end{gathered} \tag{4}
$$
第一行来自[正则逆矩阵估计 (1)–(5)](resolvent.md)。这些估计可取任意多项式尾概率。证明中图、单行与算子范数的并集界均为此强度，末节高斯尾界只需按 $D$ 放大常数。第二行第一式把 $K\circ(BB^\top)$ 写成各 $E_i$ 主块补零后的和，每行只涉及两个主块。其余由图事件 (G) 得出。具体地，写 $N=(n_{ij})$ 为跨组重数矩阵，则 $NN^\top$ 的非对角为 $16p+\widetilde O(\sqrt p)$，对角为 $O(p)$。故 $N$ 的左侧限制于零和向量时算子范数为 $o(p)$，行列和为 $4p+\widetilde O(\sqrt p)$。展开 $\|Bx\|^2$，两个组内常数部分的交叉项非负，余下交叉项为 $o(p)\|x\|^2$。

### 1.1　非对角与远端行块

对 $e\ne f$，按行分块求逆，
$$
 R(z)_{ef}=-R(z)_{ee}\, A_e (Q^{(e)}(z)_f)^\top .
$$
上标表示删除指定行。$Q^{(e)} (Q^{(e)})^\top\preceq R^{(e)}/z$。由[半样本证明 §3](resolvent.md)允许再删一行，右端第 $f$ 个对角至多 $C/z$。条件于其他行，$A_e$ 的符号独立，协方差算子范数至多 $2/p$，故 $R(z)_{ef}=\widetilde O((pz)^{-1/2})$。对 $z\in[\eta/2,2\eta]$ 先在网点应用，再用导数界延拓。$K=R(\eta)$ 时已足够，另一种 $K$ 沿用该文 §5.1 的多项式求导即可。

为证明 (4) 最后一式，固定 $e\notin E_j$，写 $z=\beta$。对任意目标 $i\ne j$，先证明
$$
 \|J_i(Q^{(e)}_{E_j})^\top\|_F^2\le\widetilde O(1/\beta).
 \tag{5}
$$
从已去掉 $e$ 的矩阵再删 $E_j$，保留全部目标，记此时的目标侧矩阵为 $P_-$。分块求逆得
$$
 (Q^{(e)}_{E_j})^\top=P_- A_{E_j}^\top R^{(e)}_{E_j,E_j}.
$$
最右项的算子范数有常数上界。左乘 $J_i$ 后，共享目标 $j$ 部分消失，因为 $P_-$ 在目标 $j$ 与其余目标之间完全解耦。给定删后的矩阵，另外一端的各行都是独立符号和，故以任意高的多项式概率，
$$
 \|J_i P_- A_{E_j}^\top\|_F^2
 \le \frac{\widetilde O(1)}p\sum_{f\in E_j}\|J_i P_-J_{k(f)}\|_F^2
 \le\frac{\widetilde O(1)}p\operatorname{tr}(J_i P_-^2 J_i)
 \le \widetilde O(1/\beta).
$$
$k(f)$ 是另一端。第一步逐坐标用符号尾界，第二步用最大重数，最后用 $P_-^2\preceq P_-/\beta$ 和剩余目标的部分迹界。证明了 (5) 后，再在删 $e$ 的矩阵上条件化，逐项估计 $A_e (Q^{(e)}_f)^\top$，平方求和只需 (5) 对 $e$ 的两个端点的估计。如此得到 (4)。两次条件化各自先在所用的删行矩阵上工作，最后才与其余事件相交。

## 2　高斯平滑下的矩阵矩估计

从此固定满足 (4) 的矩阵。为控制符号不连续处，写 $k_e^\top$ 为 $K^{1/2}$ 的第 $e$ 行，令
$$
 m_e(t,x)=2\Phi\!\left(\frac{k_e^\top x}{\sqrt{(1-t)K_{ee}}}\right)-1,
 \qquad 0\le t<1 .
$$
$\Phi$ 是标准正态分布函数。各 $m_e$ 满足反向热方程 $\mathcal L m_e=0$，其中 $\mathcal L=\partial_t+\Delta_x/2$。记
$$
 d_e(t,x)=\frac{2\Phi'((k_e^\top x)/\sqrt{(1-t)K_{ee}})}{\sqrt{(1-t)K_{ee}}},\quad
 \nabla_x m_e=d_e k_e,\qquad
 \max_e|d_e|\le C(1-t)^{-1/2}.
$$
下文评估随机矩阵时总取 $x=\sqrt t\,G$，$G$ 为标准高斯向量。置 $T_*=1-p^{-30}$。对所有 $0\le t\le T_*$，$\int_0^t (1-s)^{-1}ds=O(\log p)$。末尾将按所需尾概率调整截断幂次。

**矩估计。** 对实对称的光滑 $n\times n$ 矩阵函数 $F(t,x)$，令
$$
 V_F=\sum_l (\partial_{x_l}F)^2,\qquad
 H(t)=\mathbb E\operatorname{tr}(F(t,\sqrt t G)_+)^q,
$$
其中 $q\ge4$ 为偶数，矩阵正部按谱定义。若 $\mathcal L F\preceq 0$，则
$$
 H(t)^{2/q}\le H(s)^{2/q}
  + C q n^{2/q}\int_s^t
    \Big\|\|V_F(r,\sqrt r G)\|_{\rm op}\Big\|_{L^{q/2}} dr .\tag{6}
$$
若 $\mathcal L F=0$，也可把正部改成绝对值。对矩形阵用对称扩张，此时只需控制 $\sum_l(\partial_l F)(\partial_l F)^\top$ 及转置方向的和。

为见 (6)，对 $f(y)=(y_+)^q$ 或 $|y|^q$，在 $F$ 的特征基中有
$$
 \nabla^2 \operatorname{tr} f(F)[L,L]
 =\sum_{i,j}\frac{f'(\lambda_i)-f'(\lambda_j)}{\lambda_i-\lambda_j}
    |L_{ij}|^2 ,
$$
重根处按极限。不同特征值时可对特征方程逐次求导，重根时也可先对 $f''$ 作紧区间上的一致多项式逼近，再积分两次。差商至多 $q(q-1)$ 乘对应两个正部的 $q-2$ 次幂之和，绝对值情形同理。对高斯积分求导，有 $H'=\mathbb E\mathcal L\operatorname{tr} f(F)$。一阶项 $\operatorname{tr}(f'(F)\mathcal L F)$ 非正或为零。二阶项求和后用 Hölder 得
$$
 H'\le C q(q-1) H^{1-2/q} n^{2/q}
                 \Big\|\|V_F\|_{\rm op}\Big\|_{L^{q/2}} .
$$
积分即得，零点处先加任意小的正数。所用函数在每个 $t\le T_*<1$ 的闭区间内满足求导所需的可积性。

下面取 $q=2\lceil\log p\rceil$。所有矩阵维数为 $p$ 的固定次幂量级，$n^{2/q}=O(1)$。记矩阵的算子范数的 $L^q$ 范数为 $\|\cdot\|_{q,\mathrm{op}}$。

## 3　两层方差阵

记
$$
 N=R D_m B,\qquad M(t,x)=B^\top D_m R D_m B,\qquad
 T_{e,:}=k_e^\top\otimes N_{e,:},\qquad T T^\top=K\circ (NN^\top).
$$
$m=m(t,x)$ 在这里是平滑符号向量。给定 $t,x$，以下用点号表示沿独立标准高斯 $G'$ 的方向导数。因此 $\dot m$ 的协方差为 $D_d K D_d$，而 $\mathbb E'$ 只平均 $G'$。所有估计对 $t\le T_*$ 成立。

### 3.1　单行与张量矩阵

由 (4)，
$$
 \mathbb E'\dot N\dot N^\top
  =R D_d\big(K\circ (BB^\top)\big)D_d R
  \preceq C(1-t)^{-1}R^2.\tag{7}
$$
因此每行 $\dot N_{e,:}$ 的均方范数至多 $C(1-t)^{-1}/\beta$。对 $N_{e,:}$ 的对称扩张用 (6)，初值为零，得到
$$
 \max_e\|N_{e,:}\|_{q,\mathrm{op}}\le\widetilde O(\beta^{-1/2}).
 \tag{8}
$$

对 $T$ 的第一侧方差用 (7)，
$$
 \mathbb E'\dot T\dot T^\top\preceq
   C(1-t)^{-1}\, K\circ R^2 .
$$
与半正定矩阵逐项乘积保序，可从 Gram 矩阵的张量积直接看出。以下 $R^2$ 为普通矩阵平方。对绝对行和用 Cauchy 不等式，
$$
 \|K\circ R^2\|_{\rm op}
 \le \max_e \sqrt{(K^2)_{ee}(R^4)_{ee}}
 \le C (\eta\beta^3)^{-1/2}=C p^{0.88}.\tag{9}
$$

另一侧方差是 $\sum_e k_e k_e^\top\otimes W_e$，其中 $W_e=\mathbb E'\dot N_{e,:}^\top\dot N_{e,:}$。对单位向量 $y$，$y^\top W_e y$ 是
$$
  \left\|K^{1/2}\operatorname{diag}((R_{ef}d_f)_f) B y\right\|^2.
$$
把 $y$ 分成 $e$ 两端和其余顶点的分量。前者用对应两个入射行块，分别由 $K,R$ 的块范数界控制，合计至多 $C/(1-t)$。对其余分量用 $\|K\|_{\rm op}\le1/\eta$ 及
$$
 \sum_f R_{ef}^2 (b_f^\top y_{\rm rest})^2
  \le2\sum_{j\notin e}y_j^2\sum_{f\in E_j}R_{ef}^2
  \le\widetilde O(1/(p\beta)).
$$
故 $\|W_e\|_{\rm op}\le (1-t)^{-1}\widetilde O(1+1/(p\beta\eta))$，进而
$$
 \left\|\mathbb E'\dot T^\top\dot T\right\|_{\rm op}
  \le \|K\|_{\rm op}\max_e\|W_e\|_{\rm op}
  \le (1-t)^{-1}\widetilde O(p^{0.72}).
$$
$\mathcal L T=0$。代入 (6) 得
$$
 \|T\|_{q,\mathrm{op}}\le \widetilde O(p^{0.44}). \tag{10}
$$

### 3.2　符号二次型

写 $\dot M=Y+Y^\top$，$Y=B^\top D_{\dot m} N$。由 $\|N\|_{\rm op}\le C\sqrt p/\beta$，
$$
 \begin{aligned}
 \mathbb E' Y^\top Y
   &=N^\top D_d(K\circ BB^\top)D_d N
         \preceq C (1-t)^{-1}p\beta^{-2} I,\\
 \mathbb E' Y Y^\top
   &=B^\top D_d(TT^\top)D_d B
         \preceq C (1-t)^{-1}p\|T\|_{\rm op}^2 I .
 \end{aligned}
$$
从 $\dot M^2\preceq2(Y^\top Y+YY^\top)$ 和 (10) 得
$$
 \Big\|\|V_M\|_{\rm op}\Big\|_{L^{q/2}}
 \le (1-t)^{-1}\widetilde O(p^{1.88}).\tag{11}
$$
此处保留 $TT^\top$ 内两个矩阵的逐项乘积很重要。直接用 $\|K\|_{\rm op}/\beta=p^{1.04}$ 代替 (9) 会失去严格小于 $p$ 的偏差界。

## 4　从平滑符号到实际符号

### 4.1　先在固定时间证明正下界

取 $t_0=1/2$。记 $C$ 为 $K$ 的相关系数矩阵。令两个标准高斯向量有共同部分 $\sqrt{t_0} G$，其余分别用独立的 $\sqrt{1-t_0}G_1,\sqrt{1-t_0}G_2$。对共同部分条件化，得到
$$
 \mathbb E[m(t_0,\sqrt{t_0}G)m(t_0,\sqrt{t_0}G)^\top]
          =\frac2\pi\arcsin(t_0 C) .
$$
右边逐项作用，公式由二维标准高斯在两法向夹角内的概率直接得到。反正弦幂级数的各奇次项系数都为正。由 (4)，$C$ 的非对角元为 $\widetilde O(p^{-0.16})$，故其逐项 17 次幂的非对角绝对行和至多 $\widetilde O(p^{2-17\cdot0.16})=o(1)$。保留这一个半正定项即得 $\mathbb E[mm^\top]\succeq c I$。再与 $R$ 逐项相乘，得到
$$
 \mathbb E M(t_0,\sqrt{t_0}G)
 \succeq c B^\top\operatorname{diag}((R_{ee})_e)B
 \succeq c' p\,\Pi. \tag{12}
$$
$\Pi$ 是到两组分量和相等的空间的投影，$B$ 消掉其正交补。

同一时刻的偏差满足
$$
 \|M(t_0,\sqrt{t_0}G)-\mathbb E M(t_0,\sqrt{t_0}G)\|_{q,\mathrm{op}}
       \le\widetilde O(p^{0.94}).
$$
确实，先用独立副本替代均值，通过 Jensen 只需控制两个函数值之差。让 $G$ 沿 $G\cos\theta+G'\sin\theta$ 旋转到副本，$0\le\theta\le\pi/2$。每个角度的导数方向是与当前位置独立的标准高斯。给定位置，用[矩阵高斯矩估计的证明](resolvent.md)式 (6) 得方向导数的条件 $L^q$ 范数至多 $C\sqrt q\|V_M\|_{\rm op}^{1/2}$。对位置取 $L^q$，用 (11) 并积分即得。

### 4.2　仅控制下偏差

直接微分，
$$
 \mathcal L M=B^\top\big(R\circ(D_d K D_d)\big)B\succeq0 .
$$
因此对 $F=c'p\Pi-M$ 可用 (6) 的正部版本。从 (12) 及中心化偏差界出发，初始 $H(t_0)^{1/q}\le\widetilde O(p^{0.94})$。代入 (11)，只需积分 $\int_{t_0}^{T_*}(1-t)^{-1}dt=O(\log p)$，得到
$$
 \left\|\big(c'p\Pi-M(T_*,\sqrt{T_*}G)\big)_+\right\|_{q,\mathrm{op}}
     \le\widetilde O(p^{0.94}).
$$

令 $v=K^{1/2}G$，把 $T_*$ 改为 $1-p^{-L}$，其中固定 $L>4(D+10)$。之前所有含截止时间的界只改变常数。由单坐标高斯密度和并集界，$\min_e|v_e|\ge p^{-L/4}$ 除概率 $O(p^{2-L/4})$ 外成立。于是 $m(T_*,\sqrt{T_*}G)$ 与 $\sigma$ 逐项相差至多 $C\exp(-cp^{L/2})$。所有算子范数为多项式量级，替换误差可忽略。在上述 $L^q$ 偏差界及 (8) 中把常数按 $D$ 放大，用 Markov 不等式，并对 (8) 的全部行取并集。由 $0.94<1$ 得 (1)、(2)，从而也有 (3)。这里仅证明了 (1) 的下界，没有要求符号二次型在算子范数上接近某个标量阵。

## 5　逐行留出后的正弦校正

本节给出另一种校正，只用[半样本引理](resolvent.md)，不依赖 §1–4 的符号二次型下界。它允许对每个顶点的总量作 $O(\sqrt p)$ 尺度的校正，同时把第 $f$ 行自身的涨落从该行的系数中去掉。下面所有概率界均可取 $1-O_D(p^{-D})$，其中 $D$ 是任意预先指定的常数。结论允许先删去一个目标及其入射行、保留全部输入，而且可以对全部此类选择同时使用。

### 5.1　结论和归一化

取 $\eta=p^{-0.68},\ \beta=p^{-0.36},\ L=p^{0.002}$。也可取 $L=(\log p)^3$，因为 §5.2 中 $L^2$ 仍远大于 $\log^2 p$。$B$ 的第 $f$ 行是两个端点的指示向量 $b_f^\top$，$\Pi$ 表示在两个组中分别扣掉组均值的正交投影，组大小按实际剩余目标计算。给定矩阵后，设
$$
 R=R(\beta),\quad K=R(\eta),\quad v\sim N(0,K),\quad
 \sigma_f=\operatorname{sgn}(v_f),\quad
 \mu_f=\mathbb E|v_f|=\sqrt{2K_{ff}/\pi},\quad
 \chi_f=|v_f|-\mu_f.
$$
本节的条件期望只对高斯变量取值。用 $m$ 表示行数，写 $\bar r_s=\operatorname{tr}R(s)/m$，并令
$$
 \tau=\bar r_\beta\,\mathbb E_{V\sim N(0,\bar r_\eta)}
                  [\operatorname{sgn}(V)\sin(LV)],\quad
 d=\Pi B^\top |v|,\quad
 h=\frac{d}{4p\tau},\quad h^{(-f)}=\frac{d-\Pi b_f\chi_f}{4p\tau}.
$$
这里 $|v|$ 逐坐标取绝对值，$\tau\asymp 1/L$。取
$$
 z_f=\sin(Lv_f)\, b_f^\top h^{(-f)},\qquad u=R z.
$$
则
$$
 \boxed{\quad
 \|\Pi B^\top D_\sigma u-d\|_2
     \le\widetilde O\big(L\sqrt{p/\beta}+L^2\sqrt p\big)
     \le p^{0.69}.
 \quad} \tag{13}
$$
**第二组参数。** 仅对本节的正弦校正，亦可取 $\eta=p^{-3/4}$、$\beta=p^{-1/2}$、$L=(\log p)^3$。则 (13) 的第一项上界不变，即
$$
 \|\Pi B^\top D_\sigma u-d\|_2\le\widetilde O(L\sqrt{p/\beta}+L^2\sqrt p)
      =\widetilde O(p^{3/4}). \tag{13a}
$$
只需把下面的非对角上界从 $\widetilde O(p^{-0.16})$ 换成 $\widetilde O(p^{-1/8})$。乘上 $O(\log p)$ 的标号数仍趋零。§5.2 的 $\exp(-c L^2)$ 仍可压过全部单项式的系数和。§5.3–5.4 一直保留 $L,\beta$，所以两组参数共用以下证明。

如将 $d$ 换成 $-d$，相应地把 $z,u$ 一同取反。这里得到的是总量的近似匹配，误差尺度按未除以 $\sqrt p$ 的 $d$ 给出。

**矩阵条件。** 用[半样本式 (1)、(3)、(5)](resolvent.md)及其图事件 (G)。特别地，$R,K$ 的入射主块算子范数有常数上界，逐行对角与各自共同均值之差均为 $\widetilde O(p^{-1/2})$。$\max_{e\ne f}|K_{ef}|\le\widetilde O(p^{-0.16})$ 可由行分块求逆直接得出。事实上删 $e$ 后记 $Q_-=A_-(\eta^2I+A_-^\top A_-)^{-1}$。有
$$
 K_{ef}=-K_{ee} A_e (Q_-)_f^\top,\qquad
 \|(Q_-)_f\|^2\le R^{(e)}(\eta)_{ff}/\eta\le C/\eta .
$$
给定删行矩阵后对 $A_e$ 用符号和尾界即可，删一目标再删一行的对角界见该文 §3。下文也用
$$
 \|\Pi (B^\top B-4pI)\Pi\|_{\rm op}\le\widetilde O(\sqrt p).
 \tag{14}
$$
对角部分用度数。跨组重数矩阵减掉常数 4 后，算子范数为 $\widetilde O(\sqrt p)$。具体地，先将独立 Poisson 计数截断到 $\log^2p$，截断误差及均值变化比任意负幂都小。中心化时用独立副本作差并用 Jensen，差阵可逐项乘独立符号而不改变分布，给定差阵后用[矩阵符号和估计 (6)](resolvent.md)，两方差阵范数均至多 $Cp\log^4 p$。取阶数 $2\lceil\log p\rceil$ 的矩，即得所称概率。删掉一行或一列对应的跨组子矩阵也有同样的界。

### 5.2　不同标签上的正弦可按独立量计算有限阶矩

用 $a_f=\sin(Lv_f)$。在任意给定的行划分 $T,T^c$ 上，考察总次数至多 $C\log p$ 的多项式，自变量为 $f\in T$ 上的 $a_f$ 和 $e\in T^c$ 上的 $\sigma_e,\chi_e$。若单项式系数的绝对值和至多 $\exp(O(\log^2p))$，则取期望时可以将 $T$ 上的 $a_f$ 换成独立的 $\sin U_f$，$U_f$ 独立均匀于 $[0,2\pi]$ 且与 $v$ 独立。期望的绝对误差至多 $\exp(-c L^2)$。

**证明。** 每个单项式只涉及 $O(\log p)$ 个不同坐标，其协方差子矩阵的最小特征值至少为常数，因 $K_{ff}\ge c$ 且非对角逐项为 $\widetilde O(p^{-0.16})$。给定**单项式所涉及**的 $T^c$ 部分后，其余这些坐标的条件协方差仍有相同下界，由 Schur 补的变分公式即得。把正弦展开成指数函数的线性组合，系数绝对值和至多 1。零频项与独立替换后的期望完全相同。其余项的频率向量为 $L$ 乘非零整数向量，故条件高斯特征函数模至多 $e^{-c L^2}$。其余因子用高斯矩及 Hölder 不等式，损失至多 $\exp(O(\log p\log\log p))$。对单项式求和后缩小 $c$ 即得。此处没有将全部 $T^c$ 上的高斯数条件固定。

以下用这个结论估计至多 $p^C$ 项组成的固定次数多项式的 $q=2\lceil\log p\rceil$ 阶矩，基准系数均有多项式上界。其 $q$ 次幂自动满足系数和要求。对均匀随机划分也可先固定划分算矩再平均。

### 5.3　同一条边的贡献

对 $s$ 在紧正区间内，令 $F(s)=\mathbb E_{V\sim N(0,s)}[\operatorname{sgn}(V)\sin(LV)]$。在
$$
 F(s)=\sqrt{2/(\pi s)}\int_0^\infty e^{-t^2/(2s)}\sin(Lt)\,dt
$$
分部积分两次，得 $F(s)=\sqrt{2/(\pi s)}(L^{-1}+O(L^{-2}))$。对密度求导也给出 $|F'(s)|\le C$。故 $\tau\asymp1/L$ 且 $R_{ff} F(K_{ff})=\tau+\widetilde O(p^{-1/2})$。

令
$$
 U=B^\top\operatorname{diag}\big((R_{ff}\sigma_f a_f)_f\big)B.
$$
由 (14) 有 $\|\Pi\mathbb E U\Pi-4p\tau\Pi\|_{\rm op}\le\widetilde O(\sqrt p)$。并且
$$
 \|U-\mathbb E U\|_{\rm op}\le\widetilde O(L\sqrt p).
$$
确实，$x\mapsto\operatorname{sgn}(x)\sin(Lx)$ 是 $L$-Lipschitz 函数。设 $v=K^{1/2}G$，先将函数光滑化保留 Lipschitz 常数。沿独立标准高斯方向对 $G$ 求导，导数矩阵的条件二阶矩为
$$
 B^\top D_c\big(K\circ(BB^\top)\big)D_c B ,
 \qquad \max_f |c_f|\le C L .
$$
$K\circ(BB^\top)$ 是所有入射主块补零后的和，各坐标重叠两次，范数至多常数。上式范数至多 $CpL^2$。用独立高斯副本 $G'$ 和 Jensen，把中心化差换成 $G,G'$ 两点的差。沿 $G\cos t+G'\sin t$ 在 $[0,\pi/2]$ 积分，每个导数方向与当前位置独立，用[矩阵高斯矩估计 (6) 的证明](resolvent.md)及 Minkowski，得到 $q$ 阶算子范数矩的 $q$ 次根至多 $C\sqrt{qp}L$。光滑化取极限，用 Markov 即得。

由入射块的高斯集中、共同均值和图度数，$\|d\|_\infty\le\widetilde O(\sqrt p)$，从而 $\|h\|_2\le\widetilde O(L)$。与上述算子界相乘得 $\|\Pi U h-d\|\le\widetilde O(L^2\sqrt p)$。把第 $f$ 条边的 $h$ 换成 $h^{(-f)}$，由于 $|\chi_f|\le\widetilde O(1)$，每个顶点至多再损失 $\widetilde O(L)$，总范数仍符合 (13)。

### 5.4　不同边的贡献

令 $d^0=\Pi B^\top\mu$，$c_{fg}=b_f^\top\Pi b_g$。固定顶点 $i$。未投影的第 $i$ 项乘 $4p\tau$ 后为
$$
 S_i=\sum_{e\in E_i}\sum_{f\ne e}
       \sigma_e R_{ef}a_f\left(b_f^\top d^0+\sum_{g\ne f} c_{fg}\chi_g\right).
$$
独立公平二分成 $T,T^c$，只保留 $f\in T$ 且 $e\in T^c$ 的项。在此条件下记
$$
 \begin{aligned}
 S^0&=\sum_{e\in E_i\setminus T,\ f\in T}
              \sigma_e R_{ef}a_f\,b_f^\top d^0,\\
 S^1&=\sum_{e\in E_i\setminus T,\ f\in T}
              \sigma_e R_{ef}a_f\sum_{g\notin T}c_{fg}\chi_g,\\
 S^2&=\sum_{e\in E_i\setminus T,\ f\in T}
              \sigma_e R_{ef}a_f\, c_{fe}\chi_e .
 \end{aligned}
$$
则 $S_i=\mathbb E_T(4S^0+8S^1-4S^2)$。第二项里三个行号各异时保留概率为 $1/8$，$g=e$ 时为 $1/4$，故必须扣回最后一项。$g=f$ 已由逐行留出消去。

在固定划分上用 §5.2，把 $a_f$ 换成独立正弦，然后在 $T^c$ 上条件化。记 $y$ 为 $\sigma$ 在 $E_i\setminus T$ 上的限制，其余坐标置零。因为 $y$ 只支撑在一个入射块，
$$
 \|R y\|^2\le\beta^{-1}y^\top R y\le Cp/\beta .
$$
同时 $\|d^0\|_\infty\le\widetilde O(\sqrt p)$。这是由 $\mu_f$ 到共同值的逐项偏差、投影和度数得到的。对 $d^1=\Pi\sum_{g\notin T} b_g\chi_g$，每个顶点的未投影和是中心化的高斯 Lipschitz 函数，常数至多 $C\sqrt p$，由入射主块界可知。对顶点取并集再积分，$\|\|d^1\|_\infty\|_{L^q}\le\widetilde O(\sqrt p)$，对任一固定划分成立。故独立正弦和的次高斯矩界给出
$$
 \|S^0\|_{L^q}+\|S^1\|_{L^q}
     \le\widetilde O(p/\sqrt\beta).
$$

为算 $S^2$，令 $w_e=y_e\chi_e$，$w^{(j)}$ 表示其在 $E_j$ 上的限制并补零。由于
$c_{fe}=|f\cap e|-1/p_A-1/p_B$，其中 $p_A,p_B$ 为两组当前目标数，正弦系数平方和至多
$$
 C\sum_j\|R w^{(j)}\|^2+C p^{-2}\|R w\|^2
 \le C'\beta^{-1}\|w\|^2 .
$$
第一步每个 $f$ 只需相加它的两个端点，第二步各向量都支撑在一个入射块，且 $\sum_j\|w^{(j)}\|^2=2\|w\|^2$。又 $\|\|w\|\|_{L^q}\le\widetilde O(\sqrt p)$。所以 $\|S^2\|_{L^q}\le\widetilde O(\sqrt{p/\beta})$。

这些矩界通过 §5.2 回到原来变量时只多了可忽略的误差。Jensen 对划分平均，再用 Markov 及顶点并集界，得 $\max_i|S_i|\le\widetilde O(p/\sqrt\beta)$。除以 $4p\tau$，取欧氏范数，再作正交投影，损失至多 $\widetilde O(L\sqrt{p/\beta})$。加上 §5.3 即得 (13)。
