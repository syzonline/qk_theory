# Q101　从有限轨迹证书推出无限时间选解

**证明思路。** [定理 A](flow.md)给出随训练单调的平滑间隔 $f/S$。如果在某个有限时刻证明 $S/f$ 小于[所有低秩可行解的核范数下界](gap.md)，就能排除相应的低秩极限。余下的秩由定理 A 保证全局核范数最优。这只需包围一段有限时间的真实流。候选轨迹来自浮点积分，误差由连续方程的残差和球算术单独核验。

例如，原试点种子 100、$k=1$，到下文的 $q=8$ 时，参数误差的 Frobenius 上界为 0.000003715444，$S/f\le6.211491236490$，所有秩至多 6 的可行矩阵的核范数均至少为 6.212287442835。拼接初值满列秩，故极限全局最优。[统计表](../checks-indep/out/q101_pilot.csv)与[低秩间隔表](../checks-indep/out/q101_gap.csv)给出同一训练集上的静态结果。

## 1　输入和结论的量词

训练行、256 个查询与原 [Q22 生成器](../checks-indep/pilot/q22_gd.py)相同。使用 $k=1,2,4,16$ 的 32 份原种子，分别重建随机初始化、白化 $U_0+V_0$、宽度 16 和 32 的对称初始化。每个查询有 $k$ 条训练比较，每条比较只有两个候选键，目标是等权二元 logistic 平均损失。结论针对连续梯度流。$k=16$ 的线段含最优的低秩端点，改用[定理 F](face.md)检查奇异值和剩余弧长。

[固定输入](../checks-indep/out/q101_inputs.npz)中的 $C_k$ 为 $2X$ 的有符号整数数组，各初始化是原代码投影到 8 位后的二进制浮点矩阵 $W=[U\ V]$。第一个轴按种子 100 到 131 排列。把文件中的浮点位型解释成精确的二进有理数，证书覆盖以此为中心、Frobenius 半径 $10^{-9}$ 的整个初值球。该文件把命题的输入固定下来。原始高斯数到 QR、SVD 再到 $W$ 的浮点计算本身不是待证明的微分方程步骤。

令 $J(M)=\left(\begin{smallmatrix}0&M\\M^\top&0\end{smallmatrix}\right)$，$m_i(W)=\frac12\langle W,WJ(X_i)\rangle$，$S=\|W\|_F^2/2$。注意 $\|J(X_i)\|_{\rm op}=\|X_i\|_{\rm op}\le4$，$\operatorname{tr}X_i\ge1$。引入严格递增的时钟

$$
q=\log(1+\log(1+t)),\quad b=e^q,\quad
u_i(W,q)=\frac{b e^{b-1}}{n(1+e^{m_i(W)})},\qquad
M(W,q)=\sum_i u_i X_i.
$$

于是 $\partial_q W=WJ(M)$。这里 $n=256k$，$t$ 为平均损失的训练时间。此页 $M$ 包含时钟因子，与定理 A 的归一化梯度有关但数值不同。计算 $f=-\log(e^L-1)$ 时仍须用**总损失** $L$。

## 2　一个与刚性无关的误差不等式

在一段区间上取任意可微近似 $\widetilde W$。记 $D=W-\widetilde W$，$\delta=\|D\|_F$，波浪线表示在近似轨迹上求值。设

$$
B\ge\sup\|\widetilde M\|_{\rm op},\qquad
R\ge\sup\|\widetilde W'-\widetilde WJ(\widetilde M)\|_F .
$$

对 $\delta\le0.01$，有

$$
\boxed{\quad D^+\delta\le1.002\,B\,\delta+R .\quad} \tag{1}
$$

直接取整个向量场的双边 Lipschitz 常数会把快速收缩误判为误差放大。式 (1) 只需要一个方向上的增长界。

**证明。** 对任一量记 $\Delta$ 为真实值减去近似值，$e_i=\frac12\langle D,DJ(X_i)\rangle$。二次型的精确展开给出

$$
\frac12(\delta^2)'\le B\delta^2+R\delta+
\sum_i \Delta u_i(\Delta m_i+e_i),\qquad |e_i|\le2\delta^2 .
$$

$\log u_i$ 对 $m_i$ 单调递减，导数绝对值至多 1。设 $l_i=|\log(u_i/\widetilde u_i)|$，则每个加数至多 $|\Delta u_i|(2\delta^2-l_i)$。仅 $l_i<2\delta^2$ 的项可能为正。这时 $|\Delta u_i|\le \widetilde u_i e^{2\delta^2} l_i$，又 $l_i(2\delta^2-l_i)\le\delta^4$。利用
$\sum_i\widetilde u_i\le\operatorname{tr}\widetilde M\le8B$，除以 $\delta$ 得到
$$
\delta'\le (1+8e^{2\delta^2}\delta^2)B\delta+R .
$$
$\delta=0$ 直接取右上导数即可。证毕。

设每段长度 $h$，上段终点与本段起点的跳跃上界 $j$。以前段末误差上界 $E$ 为输入，本段所有时刻使用统一上界
$$
E_{\rm next}=(E+j+hR)\exp(1.002h B).
$$
若 $E_{\rm next}<0.01$，首次越出该邻域会与上述 Grönwall 界矛盾，故整段成立。无须假设不同段的近似多项式彼此连续。

默认网格为 $h=1/16$。在 $k=16$ 上也可将相邻两段重插值为一条 $h=1/8$ 的候选，再独立包围。局部残差过大时，程序可将当前一段八等分，在第一次拟合的左端点附近重算更细的多项式。每段仍用传入的真实误差界和新跳跃，递归深度有限。步长和中心始终是能精确表示的二进有理数。任何一段不能验证时，该路径不能出具证明。

## 3　如何核验整段残差

[候选轨迹程序](../checks-indep/q101_path.py)用 Radau 求解，再在每个区间的 10 个 Chebyshev–Lobatto 节点取值，转成 9 次幂多项式。后面的验算只把结果当作任意二进有理系数，不依赖求解器的误差估计、阶数或插值质量。[核验程序](../checks-indep/q101_enclose.py)使用 python-flint 的 Arb 球算术、90 位精度，幂级数保留次数 $0,\ldots,18$。下文的范数与尾项均用外包区间。

令 $x\in[-1,1]$，$q=q_c+ax$，$a=h/2$。中心、半步和导数换算因子都是二进有理数。$\widetilde G$、$\widetilde m_i$ 的次数至多 18，可直接卷积得到。$b$ 的 18 次 Taylor 多项式 $b_p$ 误差至多 $\epsilon_b=e^{q_c+a}a^{19}/19!$。记多项式系数绝对值和为 $|p|_1$，$v(p)=|p-p(0)|_1$。

**指数函数。** 对实多项式 $p$，取 $E$ 为 $e^p$ 到 18 次的形式幂级数截断。$E'-p'E$ 在 0 到 17 次的系数严格为零。对一阶微分方程用常数变易法得

$$
\sup_{|x|\le1}|e^{p(x)}-E(x)|
\le e^{v(p)}\sum_{j\ge18}\frac{|[x^j](p'E)|}{j+1}.
$$

若 $s$ 在 0 与 $x$ 之间，$|x^j-s^j|\le1$，所以 $|p(x)-p(s)|\le v(p)$，得到上式的指数因子。形式系数由 Arb 包围，低阶抵消是被包围的精确多项式的恒等式。

**每行的权重。** 程序求出 $n\,u_i=b e^{b-1-\widetilde m_i}/(1+e^{-\widetilde m_i})$ 的 18 次多项式 $P_i$ 及绝对误差 $\epsilon_i$。

1. 取 $p=b_p-1-\widetilde m_i$，$H=p(0)+v(p)+\epsilon_b$。若 $H<-50$，以零多项式代替整项，误差保留 $(|b_p|_1+\epsilon_b)e^H$。
2. 其余情形，用上式近似 $e^p$。另加 $\epsilon_b e^H$ 覆盖指数中的 $b$ 误差，再用乘积法则包围真实分子与多项式 $N=b_p E$ 的偏差 $\epsilon_N$。
3. 令 $D_p$ 近似真实分母 $D_0=1+e^{-\widetilde m_i}$，误差 $\epsilon_D$。若 $-\widetilde m_i$ 的上界小于 $-50$，可取 $D_p=1$ 并保留指数上界为 $\epsilon_D$。令 $P_i$ 为形式商 $N/D_p$ 的 18 次截断。因 $D_0\ge1$，有
   $$
   \epsilon_i=\epsilon_N+\epsilon_D |P_i|_1+
   \sum_{j>18}|[x^j](N-D_pP_i)|
   $$
   作为充分误差界。代码按相同公式单独处理了 $D_p=1$ 的情形。

**矩阵运算。** $\widetilde M$ 的多项式近似 $M_p=\sum_iP_i X_i/n$ 的算子范数误差至多 $\epsilon_M=4\sum_i\epsilon_i/n$。常数项 $M_0$ 以 $\operatorname{tr}((M_0^\top M_0)^{16})^{1/32}$ 上界算子范数，其他项取 Frobenius 范数和，另加 $\epsilon_M$ 得 $B$。计算 $\widetilde W'-\widetilde WJ(M_p)$ 的精确多项式，次数至多 27，转为 Chebyshev 系数后取 Frobenius 范数和。因 $|T_j(x)|\le1$，再加 $\epsilon_M\sup\|\widetilde W\|_F$ 的上界即为 $R$。幂转 Chebyshev 只用次数至多 27 的二项式系数与 2 的整数次幂，全部能由 binary64 精确表示。

## 4　初值、终点与停止判据

- 拼接满列秩用左逆验证。若 $D_0=(W_0^\top W_0)^{-1}W_0^\top$ 满足 $10^{-9}\|D_0\|_F<1$，整个扰动球内的拼接矩阵都满列秩，采用秩 6 下界。其余情形采用秩 7 下界。
- 对称初值可用八行轨迹减少计算量。取 $r=\|U_0\|_F/\sqrt8$ 的任意正浮点近似和 $U_0=Q|U_0|$，$Q^\top Q=I$。从 $(rI,rI)$ 得到的候选轨迹左乘 $Q$ 不改变打分和残差范数。初始误差另加
  $$
  2\|U_0^\top U_0-r^2I\|_F/r+\|U_0-V_0\|_F,
  $$
  因为 $|\sigma-r|\le|\sigma^2-r^2|/r$。故宽度 16 或 32 的真实微小不对称也在包围内。
- 在某段终点，令 $D_m=4E(\|\widetilde W\|_F+E/2)$。原始训练分差相对候选值的绝对误差不超过 $D_m$。于是
  $$
  L\le\bar L=\sum_i\exp(D_m-\widetilde m_i),\quad
  f\ge-\log\bar L-\bar L,\quad
  S\le(\|\widetilde W\|_F+E)^2/2.
  $$
  第二式来自 $e^L-1\le Le^L$。最后一段也可改用
  $$
  D_m=4E\left(\sqrt{\|\widetilde U\|_{\rm op}^2+\|\widetilde V\|_{\rm op}^2}+E/2\right).
  $$
  这是对线性项用 $\|\widetilde U X_i\|_F\le4\|\widetilde U\|_{\rm op}$ 及 $V$ 侧同类界，二次项仍为 $2E^2$。算子范数用上节的 Schatten 32 范数上界。
- 要求 $f$ 的下界为正。$k=1,2,4$ 时检验 $S/f$ 上界严格小于相应的[低秩下界](gap.md)，末段可使用[低秩证书 §6](gap.md) 的增强表。$k=16$ 时另验[定理 F 的式 (6)](face.md)。上界向上、下界向下取到 12 位小数，最后用有理数比较。

在 $k=16$ 时，[样本次主阶判据](sampled-c.md)还需要读出 $\alpha,b$ 和可见残差距离。上式的 $D_m/4$ 界定乘积的 Frobenius 误差。投影到可见空间不增大误差，两个归一化迹坐标的误差至多为 $D_m/(4\sqrt8)$。计算 $b$ 时把两个迹坐标的区间相除。初始不平衡的误差至多为 $(2\|W_0\|_F+10^{-9})10^{-9}$。

这给出有限时间的充分条件。$q$ 表示**证书获得时刻**，不定位误选首次出现的时刻，也不推断离散训练所需步数。

## 5　复现

在 `review/checks-indep` 下先按[静态证书](risk.md)与[低秩证书](gap.md)生成候选、低秩下界和两个平局证书。下文假设静态候选目录为 `/tmp/q101/warm`。轨迹提议用 Python 3.10、NumPy 1.21.5、SciPy 1.8.0，包围用 Python 3.12、NumPy 2.3.5、SciPy 1.17.0、python-flint 0.9.0。可换用其他候选生成环境，舍入差异会改变证书得到的时刻和裕量。复核时比较证书中的严格不等式和最终符号判定。

```sh
/usr/bin/python3 -IB q101_inradius.py > out/q101_inradius.csv
for mode in pilot symmetric symmetric32 whiten
do
  /usr/bin/python3 -IB q101_path.py /tmp/q101/path --variant "$mode" --jobs 3
  python -IB q101_enclose.py /tmp/q101/path --variant "$mode" --jobs 3 > "out/q101_enclose_$mode.csv"
  python -IB q101_checkpoint.py /tmp/q101/path --warm /tmp/q101/warm --variant "$mode" --ks 1 --jobs 3 > "out/q101_checkpoint_$mode.csv"
  /usr/bin/python3 -IB q101_path.py /tmp/q101/path --variant "$mode" --ks 16 --stop 9 --tol 1e-10 --jobs 3
  python -IB q101_face.py /tmp/q101/path --variant "$mode" --ks 16 --jobs 3 > "out/q101_face_$mode.csv"
done
python -IB q101_direct.py > out/q101_direct.csv
python -IB q101_proxy.py /tmp/q101/warm > out/q101_proxy.csv
python -IB q101_bias.py > out/q101_bias.csv
python -IB q101_transfer.py > out/q101_transfer.txt
python -IB q101_aggregate.py > out/q101_flow_summary.txt
```

初值与训练行可用 `q101_path.export_inputs` 重建。验证器直接使用仓库中的固定输入，并将训练行与静态脚本的生成器逐项比较。可用 `--seeds 100 --ks 1` 等选择单份数据。验证结果中 `tube` 表示给定的近似未能保持误差条件，`gap` 或 `inconclusive` 表示有限时间上界未越过阈值。此时可以提高候选精度、延长终点或改善独立的低秩下界，不能直接判成流选错解。
