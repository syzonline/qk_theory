# QK 学习动力学研究进展

更新于 2026-12-17 · [跨分支复核](review/q101/cross-review.md) · [项目背景](review/01-background.md) · [声明登记表](review/02-claims-register.md) · [开放问题](review/05-open-questions.md) · [分支记录与编号对照](review/agents/yinnet-codex.md)

**总目标**　在相同数据和初始打分下，比较联合训练 Q、K 与直接训练打分矩阵 G。解释两者为何学到不同的属性交互、差异持续多久，以及何时会改变未见比较的检索决策。

**核心结论**　对有限可分比较，直接流的归一化打分趋于 Frobenius 最大间隔解，满足初值条件 (I) 的联合流趋于核范数最优集中秩最大的解。两条联合轨迹即使[每一时刻的训练分差都相同](review/q101/flat.md)，在同一批未见比较上也可分别错 0 项和 128 项。

## 研究分支速览

研究依据为本地 `agent/yinnet-codex@c1410b6` 和 `origin/agent/mac-claude@ba755de`，共同基线为 `28de269`。[逐条复核](review/q101/cross-review.md)对照 Mac X101–X107 与本分支结论。[主报告](review/q101/README.md)和[复现记录](review/q101/record.md)给出证明与实验入口。

```text
QK 参数化如何改变未见属性的匹配？
├─ Q21  初始化与早期干扰
│  ├─ 均匀总体下已证小初值首达律、七块线性响应和局部稀释公式
│  └─ Q204  待估计首次全对与永久全对的时间差
├─ Q1 / Q4 / Q6  多组反向耦合
│  └─ 已求出指定配权下的配对系数，一般配权下各边符号仍待判定
├─ Q22 / Q101  极限选解与泛化
│  ├─ 已证联合流在 (I) 下选到全局核范数最优集中的最大秩解
│  ├─ 固定八位，5% 风险阈值为直接 4 键、联合 6 键、共同恢复 9 键
│  ├─ 组宽增长，高概率最终全对需 8 键，共同恢复需 9 键
│  └─ Q203 / Q205 / Q206  待解初值尺度、平局胜负和八键恢复概率极限
├─ Q106  锥投影与误选长尾
│  └─ 352 份中有 138 份硬行投影违反其他约束，典型位移和长尾概率待求
├─ Q107  二阶残差与显式正则化路径
│  ├─ 硬行内点且联合流选到线段内部时，修正二阶式已证。旧式有 k=11 反例
│  ├─ 原总体两个跨组坐标的路径差均给出 4λ/(5α) 首项
│  ├─ 全可见空间等式已有选点判据，八位和四位反例排除无条件推广
│  └─ 122 条平衡初值轨迹中，86 条数值通过入口判据，严格认证待完成
└─ Q105  文献定位
   └─ 已复核相近定理的假设与勘误，Q107 的文献优先权未定
```

**如何读阈值**　$k$ 是每个查询均匀无放回抽取的负键数。下表的直接流允许任意有限初值，联合流须满足[条件 (I)](review/q101/tame.md)。八位时，该条件要求 $U_0U_0^\top-V_0V_0^\top$ 有 8 个正或 8 个负特征值。头宽 16 的独立高斯初值几乎必然满足，$U_0=V_0$ 时不满足。

| 抽样与判据 | 最小固定 $k$ | 证据 |
|---|---|---|
| 八位，每份训练集至少一项晚期严格误选的概率从本档起均不超过 5% | 直接 4，联合 6 | [配对与初值条件](review/q101/paired.md) |
| 八位，两种总体最优解集未同时恢复的概率从本档起均不超过 5% | 9 | [恢复证书](review/q101/sampling.md) |
| 保留全部查询，先取晚期再令每组位数趋于无穷，所有单比特测试严格全对的概率趋一 | 两种流均为 8 | [全对定理](review/q101/close.md) |
| 保留全部查询，每组位数趋于无穷，同时恢复两种总体最优解集的概率趋一 | 9 | [充分条件](review/q101/groups.md) · [八键边界](review/q101/boundary.md) |

八位任务中，$k=1$ 至 $8$ 每档的整份误选风险和平均每项误选率均为联合流更高。以训练集为统计单位，这两组比较与八位三个阈值的[同时置信度至少为 96.88%](review/q101/mean.md)。Mac 每档另有 200 份样本，硬行凸包内点率在第 7、8 档分别为 92/200、169/200。对 50% 作线性插值得 [7.104](review/checks-indep/out/q106_archive.txt)，这批数据单独统计。

## 问题推进图

箭头表示研究问题的展开顺序。节点开头的短名对应下方证据表中的同名行。

- **✓ 已证明**　有明确假设下的数学论证。
- **✓ 已复现**　指定实验或对照已完成，结论限于所测条件。
- **◐ 部分**　已有推导或数值支持，仍有关键问题未解。
- **✗ 已否定**　反例推翻了节点所述命题，成立的较弱结论另列。

```mermaid
flowchart TD
    ROOT["ROOT · ◐ 部分<br/>QK 参数化如何改变属性匹配与泛化？"]
    FLOW["FLOW · ✓ 已证明<br/>联合流与直接流的更新方程不同"]
    ROOT --> FLOW

    INIT["INIT · ◐ 部分<br/>Q21 初始化如何影响早期匹配？"]
    GRAM["GRAM · ✓ 已证明<br/>小初值首达方向与头宽风险"]
    EARLY["EARLY · ✓ 已复现<br/>X5、X7 早期误选与初值干预"]
    CLEAR["CLEAR · ◐ 部分<br/>Q204 首次全对到永久全对的间隔"]
    DILUTE["DILUTE · ✓ 已证明<br/>均匀总体七块与局部稀释"]
    FLOW --> INIT --> GRAM --> EARLY --> CLEAR
    GRAM --> DILUTE --> CLEAR

    PATH["PATH · ◐ 部分<br/>训练途中为何产生反向项？"]
    RESID["RESID · ✓ 已证明<br/>命题 C 残差对称化与衰减"]
    SCOPE["SCOPE · ◐ 部分<br/>X1–X3 组宽与分布的影响"]
    MATCH["MATCH · ✓ 已证明<br/>多组配对系数与异号构造"]
    BLOCKS["BLOCKS · ✓ 已证明<br/>多组的增长幂次与共享边公式"]
    GENERAL["GENERAL · ◐ 部分<br/>Q1 一般配权与首项抵消"]
    SECOND["SECOND · ✓ 已证明<br/>Q107 内部方向的二阶修正与余项"]
    OLDSECOND["OLDSECOND · ✗ 已否定<br/>平衡中点的旧二阶式"]
    ENTRY["ENTRY · ◐ 部分<br/>平衡初值轨迹能否严格认证？"]
    REG["REG · ✓ 已证明<br/>Q107-P 原总体跨组坐标的路径差"]
    IDENTITY["IDENTITY · ✓ 已证明<br/>Q107-W 全可见空间等式的充要条件"]
    UNIVERSAL["UNIVERSAL · ✗ 已否定<br/>Q107-S 硬行内点足以保证等式"]
    NPOINT["NPOINT · ◐ 部分<br/>核范数路径如何选点？"]
    FLOW --> PATH --> RESID --> SCOPE --> MATCH --> BLOCKS --> GENERAL
    SCOPE --> SECOND --> OLDSECOND
    SECOND --> ENTRY
    DILUTE --> RESID --> REG --> IDENTITY
    SCOPE --> IDENTITY
    IDENTITY --> UNIVERSAL
    IDENTITY --> NPOINT

    SELECT["SELECT · ◐ 部分<br/>Q22 极限解能否解释泛化差异？"]
    ERRORS["ERRORS · ✓ 已复现<br/>X8 有限样本下的误选差异"]
    MARGIN["MARGIN · ✓ 已证明<br/>原试点 128 份样本的静态解与符号"]
    ALIGN["ALIGN · ✓ 已证明<br/>512 条联合轨迹的最终符号"]
    LOCAL["LOCAL · ✓ 已证明<br/>正标量阵处的局部二阶等价"]
    PROXY["PROXY · ✗ 已否定<br/>代理解与核范数解的预测总相同"]
    FLAT["FLAT · ✓ 已证明<br/>相同训练分差下的误选可达判据"]
    RATE["RATE · ✓ 已证明<br/>满秩正乘子下的慢指数"]
    RISK["RISK · ✓ 已复现<br/>八位静态风险阈值 4、6、9"]
    WIDTH["WIDTH · ✓ 已证明<br/>组宽增长时恢复阈值 9"]
    BOUND["BOUND · ✓ 已证明<br/>硬行分差与删列后的高斯宽度"]
    EIGHT["EIGHT · ✓ 已证明<br/>组宽增长时全对阈值为八键"]
    WINDOW["WINDOW · ◐ 部分<br/>Q206 八键恢复概率极限与偏移阶"]
    ZERO["ZERO · ✓ 已证明<br/>零打分大初值的选解能力"]
    ENDPOINT["ENDPOINT · ✓ 已证明<br/>同为全局方向，晚期可错四分之一"]
    SCALE["SCALE · ◐ 部分<br/>Q203 秩受限初值需要多大尺度？"]
    OPT["OPT · ✓ 已证明<br/>可分比较在条件 I 下的全局最优"]
    DUAL["DUAL · ✓ 已证明<br/>奇异值幂次与完整对偶收敛"]
    TIE["TIE · ✓ 已证明<br/>方向唯一、晚期胜负相反的构造"]
    PICK["PICK · ◐ 部分<br/>Q205 能否由因子初值确定平局胜负？"]
    RANK["RANK · ✓ 已证明<br/>最优集中的最大秩选解"]
    STEP["STEP · ✓ 已证明<br/>固定步长条件及试点验证"]
    GLOBAL["GLOBAL · ✓ 已复现<br/>Q201 八位实际流风险阈值 4、6"]
    PAIR["PAIR · ✓ 已复现<br/>固定八位第 1–8 档的风险与均值"]
    PRIOR["PRIOR · ✓ 已复现<br/>Q105 近邻定理条件与贡献核对"]
    FLOW --> SELECT --> ERRORS --> MARGIN --> ALIGN
    SELECT --> LOCAL --> RESID
    LOCAL --> PROXY
    LOCAL --> FLAT
    RANK --> FLAT
    ALIGN --> RATE
    CONE["CONE · ✓ 已证明<br/>Q101 内点、共同恢复与共同最优"]
    PROJECT["PROJECT · ✓ 已证明<br/>硬行投影及全约束修正"]
    FEASIBLE["FEASIBLE · ✗ 已否定<br/>从第六档起投影必定可行"]
    DISP["DISP · ◐ 部分<br/>Q106 典型位移与误选长尾"]
    MARGIN --> CONE --> RISK --> WIDTH --> BOUND --> EIGHT --> WINDOW
    CONE --> PROJECT --> DISP
    PROJECT --> FEASIBLE
    CONE --> SCOPE
    ALIGN --> ZERO --> ENDPOINT --> SCALE
    SELECT --> OPT --> DUAL --> RANK --> GLOBAL --> PAIR
    DUAL --> TIE --> PICK
    RANK --> EIGHT
    OPT --> STEP
    RANK --> BLOCKS
    RISK --> GLOBAL
    ZERO --> GLOBAL
    SELECT --> PRIOR
    FLAT --> PRIOR
    PAIR --> PRIOR
    EIGHT --> PRIOR
    IDENTITY --> PRIOR
```

## 节点与证据

C1–C15、X1–X8 等沿用共享登记表。X201–237、D201–204 和 Q201–206 见[本分支待登记条目](review/agents/yinnet-codex.md)。带下标的 $C_0,C_1,C_2$ 仅表示 CONE 行的三个几何事件。八位任务的进度为 $\alpha=\operatorname{tr}(G)/8$。单比特测试的正负分差小于零记为误选，等于零单列为平局。

| 节点 | 已知结论或待回答的问题 | 依据与记录 |
|---|---|---|
| ROOT | 分别检验打分矩阵的变化、原始分差的变化和误选。可解码性本身不能保证匹配独立。 | [背景 §2](review/01-background.md) · [报告第 2 页](QK-Reverse-Coupling-ZH.pdf#page=2) · [核验 §3.5–3.6](review/04-verification.md) |
| FLOW | 固定正交编码器，令 $G=U^\top V$、$F=-\nabla_G L$。联合流为 $\dot G=U^\top U F+FV^\top V$，直接流为 $\dot G=F$。 | [报告第 3 页式 (1)](QK-Reverse-Coupling-ZH.pdf#page=3) · [独立实现](review/checks-indep/indep_flows.py) |

### 初始化与早期干扰

| 节点 | 已知结论或待回答的问题 | 依据与记录 |
|---|---|---|
| INIT | 随机初值和总体损失已能产生早期误选。固定样本与先取总体再缩小初值的结果可以不同。 | [X5–X7](review/02-claims-register.md) · [探针](review/checks-indep/out/adam_probe.jsonl) · [尺度过渡](review/q101/start-data.md) |
| GRAM | X6、X210。$\sigma^2\ll\tau\ll1$ 首达时，标量负梯度放大初始和的 Gram 阵，单重首奇异值则选秩一。总体高斯宽度 16 单项误选率趋于 7.5034%。 | [证明](review/q101/start.md) · [头宽](review/q101/start-risk.md) · [脚本](review/checks-indep/q101_start.py) · [存档缩放](review/checks-indep/out/q101_start.txt) |
| EARLY | X5、X7。白化初值之和显著减少早期误选。原试点 Adam 第 400 步仍有 278 次误选，改用总体损失后为 0，早期放大不足以解释后期读数。 | [试点来源](review/checks-indep/pilot/PROVENANCE.md) · [脚本](review/checks-indep/pilot/q9_pilot_check.py) · [复现](review/checks-indep/out/q9_repro.jsonl) · [干预](review/checks-indep/out/q9_interv.jsonl) |
| DILUTE | X237。均匀总体、标量轨道附近的正进度紧区间内，平衡联合流只稀释反对称相对偏差。跨组对称和反对称的晚期曲率分别为 $5/8,3/8$。 | [七块及余项](review/q101/q21-proposal.md) · [分层核验](review/checks-indep/out/q101_cross_q21.txt) |
| CLEAR | Q21、Q204。完整均匀总体、固定正初值尺度、头宽至少 15 的独立高斯起点下，八位联合流几乎必然最终全对。直接流有先全对又出错的实例。仍需控制小初值下再次出错的概率及永久全对时刻的分位数。 | [消退判据](review/q101/q21-proposal.md) · [直接流](review/q101/direct.md) · [读数](review/checks-indep/out/q101_direct.csv) |

### 训练轨迹与反向耦合

| 节点 | 已知结论或待回答的问题 | 依据与记录 |
|---|---|---|
| PATH | C8–C9。原分布从零打分出发，两种流都有早期反向项。需区分配权造成的出现次序与参数化造成的晚期差异。 | [报告第 11 页](QK-Reverse-Coupling-ZH.pdf#page=11) · [早期轨迹](review/checks-indep/out/early.jsonl) · [改变容易层的对照](QK_REVIEW.md#改变容易层就能改变出现顺序) |
| RESID | C4–C7、C10、C14。在命题 C 的分布与初值下，联合流的正向偏差和反向项均为 $4\lambda/(5\alpha)+O(\alpha^{-2})$，直接流两项均为 $O(e^{-3\alpha/8})$。两者最终都答对全部单比特比较。 | [假设](QK-Reverse-Coupling-ZH.pdf#page=4) · [联合流证明](QK-Reverse-Coupling-ZH.pdf#page=9) · [直接流证明](QK-Reverse-Coupling-ZH.pdf#page=10) · [读出](QK-Reverse-Coupling-ZH.pdf#page=14) · [独立复核](review/checks-indep/out/table1.jsonl) |
| SCOPE | X1–X3、X207。硬行凸包内点且选到线段内部时，任意正权重的修正由曲率、极限选点与对称部分决定。原第 16 档每种初值有 12/32 份正反异号。 | [定理 R](review/q101/face.md) · [逐份系数](review/q101/sampled-c.md) · [证书](review/checks-indep/out/q101_transfer.csv) · [不等组](review/checks-indep/out/unequal_long.jsonl) |
| MATCH | X208。等组指定配权的多条不共用属性匹配，系数为 $p\lambda/(p+1)$。共用属性的四边例子在完整总体上也有异号修正。 | [配对定理](review/q101/matching.md) · [脚本](review/checks-indep/q101_matching.py) · [输出](review/checks-indep/out/q101_matching.txt) |
| BLOCKS | X216、X222、D201。硬行投影包围零时，每组增长幂次由最小训练贡献除以组宽决定。完整硬层联合指数倾斜下，正边从窄组到宽组，反向首项符号由 $p^2-q$ 决定。 | [多组定理](review/q101/blocks.md) · [临界项](review/q101/unequal-cross.md) · [旧读数换算](review/q101/unequal.md) · [计算](review/checks-indep/out/q101_blocks.txt) |
| SECOND | X234。在定理 R 的硬行内点和联合流趋于线段内部的条件下，可见残差展开至二阶，余项为 $O(\alpha^{-3})$。二阶项保留选点、初始守恒差和两侧 Gram 修正。 | [推导与余项](review/q101/second-order.md) · [三类初值](review/checks-indep/out/q107_initial.csv) |
| OLDSECOND | D204。平衡且选到中点时，旧二阶式在曲率求逆前漏掉 $-\Pi_W(S^2+A^2/2)$，其中 $S,A$ 为极限可见残差的对称及反对称部分。$k=11$ 标量例的系数为 2.59279，旧式为 2.83301。命题 C 的首项不变。 | [解析反例 §1](review/q101/counterexamples.md) · [高精度积分](review/checks-indep/out/q107_examples.txt) |
| ENTRY | Q107。Mac 的 128 条平衡初值记录中，6 条原已跳过。重算其余 122 条，在 $\alpha=256$ 时，$k=8,12,16,32$ 分别有 0/26、22/32、32/32、32/32 条数值通过式 (4)。严格认证仍需包围有限轨迹、残差极小点和谱界。 | [入口判据](review/q101/second-order.md) · [逐份余量](review/checks-indep/out/q107_second_entry.csv) · [误差](review/checks-indep/out/q107_second.csv) |
| REG | Q107-P、X235。命题 C 原总体、同一迹进度下，在 $(1,5),(5,1)$ 两坐标，核范数和 Frobenius 路径的 $1/\alpha$ 系数分别为 $(-4/3,4/3)\lambda$ 和 $(-32/15,8/15)\lambda$。逐项相减均得 $4\lambda/5$，与联合流减直接流一致。 | [全局路径](review/q101/regularization-path.md) · [约化 KKT](review/checks-indep/out/q107_paths.csv) |
| IDENTITY | Q107-W、X236。在定理 R 的数据条件下，设联合流、核范数路径均选到线段内部。全可见空间的首项系数差相等，当且仅当以下两条同时成立。联合流偏离中点时 $S$ 仅有跨组分量，核范数路径偏离中点时 $A$ 仅有跨组分量。 | [充要条件 §3](review/q101/regularization-path.md) · [选点核验](review/checks-indep/out/q107_selection.txt) |
| UNIVERSAL | Q107-S。硬行内点仍允许两类反例。八位等权 $k=28$ 使联合流偏离中点。四位配权例使核范数路径选到 $b_N=1/3$。两例均破坏全可见空间等式。 | [八位反例](review/q101/counterexamples.md) · [积分](review/checks-indep/out/q107_examples.txt) · [四位构造 §3.1](review/q101/regularization-path.md) · [路径计算](review/checks-indep/out/q107_selection.txt) |
| NPOINT | Q107。设 $a_1,a_2$ 是 $A$ 两个组内块的 Frobenius 范数。两者均正时 $b_N=(a_1-a_2)/(a_1+a_2)$，仅一者正时无内部选点。两者都为零且无特殊对称性时，待求极因子沿组间方向的下一阶投影。 | [选点式 (3)](review/q101/regularization-path.md) · [待解情形](review/q101/cross-review.md) |
| GENERAL | Q1、Q4、Q6。超出上述配权时，能否仅由匹配图、权重及初值确定选点、首项抵消及各边符号？ | [原问题](review/05-open-questions.md) · [共享边](review/q101/matching.md) · [一般残差](review/q101/face.md) |

### 极限解选择与泛化

| 节点 | 已知结论或待回答的问题 | 依据与记录 |
|---|---|---|
| SELECT | Q22、Q101。试点 $\gamma=0$，两种流都会在未见比较上出错。若极限有平局，还须推实际残差。 | [Q22 原问题](review/05-open-questions.md) · [主结论](review/q101/README.md) · [取舍](review/q101/record.md) |
| ERRORS | X8。头宽 16，每个查询一个负样本，32 个种子共 65,536 次测试。$\alpha=8$ 时联合流误选 318 次，直接流 12 次。改为四个负样本时两者均为 0。仅覆盖所测进度。 | [训练脚本](review/checks-indep/pilot/q22_gd.py) · [逐种子梯度流](review/checks-indep/out/q22_flow_H16.jsonl) · [离散 GD 核对](review/checks-indep/out/q22_gd_literal.jsonl) |
| MARGIN | X203。静态间隔解在原试点四档的严格误选为核范数 1404、368、8、0，Frobenius 328、28、0、0。前两档各有 2 项核范数平局。 | [证明](review/q101/certificates.md) · [脚本](review/checks-indep/q101_certify.py) · [逐份数据](review/checks-indep/out/q101_pilot.csv) |
| ALIGN | X202–204。四类存档初值的实际连续流均选到全局解，四项平局的实际符号为正。有限进度和最终错的位置会改变。 | [流定理 A](review/q101/flow.md) · [轨迹包围](review/q101/validation.md) · [汇总](review/checks-indep/out/q101_flow_summary.txt) · [首达重叠](review/q101/checkpoints.md) |
| LOCAL | X201。平方核范数适当归一化后与去掉对称无迹惩罚的目标在正标量阵处二阶一致。有限非对称扰动下，极因子可有二阶对称无迹项。 | [局部定理与反例](review/q101/local.md) · [独立复核](review/checks-indep/out/q101_cross_local.txt) |
| PROXY | D202。原试点 $k=1$ 的 32 份数据中，$w=0$ 代理解误选 1,536 项，核范数解误选 1,404 项。两者对 500 项测试的误选判断不同。 | [代理最优点](review/q101/proxy.md) · [逐份记录](review/checks-indep/out/q101_proxy.csv) |
| FLAT | X231。平均硬行等于 $I/d$ 时，存在误选可达的充要条件和线性规划检验。全部 256 个查询、同一零打分、联合流训练分差全程相同，未见测试可错 0 或 128 项。 | [定理与构造](review/q101/flat.md) · [核对](review/checks-indep/out/q101_flat.txt) |
| RATE | X209、Q102。在指定收敛域内几乎处处，保持活跃约束的最小反对称能量比例给出方向指数。96 份原样本为 0.03696–0.29874。 | [定理 S](review/q101/rates.md) · [任意慢指数](review/q101/slow.md) · [逐份区间](review/checks-indep/out/q101_rates.csv) |
| CONE | X233、D203。硬行凸包内点 $C_2$ 推出两解集共同恢复 $C_1$，再推出 $I$ 共同最优 $C_0$。两个逆命题均有反例。Mac 的 $k=8$ 样本中 28/32 份恢复，仅 26/32 份满足内点条件，差别在种子 112、130。均匀硬层深度为 $1/8$。 | [证明及边界例](review/q101/sampling.md) · [证书输出](review/checks-indep/out/q106_archive.txt) |
| PROJECT | X232。只用硬行时，Frobenius 解为 $I$ 在硬行锥 $K$ 上的投影 $P_K(I)$。当且仅当投影也满足其余训练约束时，它仍是全约束解。 | [B1](review/q101/sampling.md) · [修正上下界](review/q101/displacement.md) · [复核输出](review/checks-indep/out/q106_archive.txt) |
| FEASIBLE | D203。352 份中有 138 份投影不可行。$k=7$、种子 108 的投影最小训练分差约为 0.99168，低于要求的 1。 | [失效样本](review/q101/displacement.md) · [逐份记录](review/checks-indep/out/q106_archive.csv) |
| DISP | Q106。$k=8$ 的 4 份锥外样本中，核范数解距 $I$ 和距总体最优线段的中位数分别为 0.536、0.126。已有位移下界与逐列误选判据，仍需用选点和最小列分差的联合分布估计典型位移与误选长尾。 | [位移与列判据](review/q101/displacement.md) · [距离统计](review/checks-indep/out/q106_archive.txt) · [统计单位](review/q101/cross-review.md) |
| RISK | X205。按整份数据 5% 风险且以后各档均达标，静态误选阈值 4 与 6，同时恢复两解集为 9，联合置信度至少 95.5%。 | [定义与区间](review/q101/risk.md) · [统计](review/checks-indep/out/q101_statistics.txt) · [解析界](review/q101/sampling.md) · [最坏样本](review/q101/dense.md) |
| WIDTH | X206。每组 $p$ 位，保留全部查询，恢复概率趋一的最小固定整数为 9。至多 7 键时两类目标均以高概率出现严格误选。 | [充分](review/q101/groups.md) · [必要](review/q101/width-lower.md) · [边界](review/q101/boundary.md) · [误选](review/q101/width-errors.md) · [计算](review/checks-indep/out/q101_width.txt) |
| BOUND | X227–229。第 8 档的硬行最大分差为 $\widetilde O(p^{-3/4})$ 上界。小权重行用重抽，端点偏移用投影与正弦校正。 | [半样本](review/q101/ridge.md) · [正则逆](review/q101/resolvent.md) · [删列](review/q101/cavity.md) · [重抽](review/q101/promotion.md) · [间隔与宽度](review/q101/projected.md) · [计算](review/checks-indep/out/q101_projected.txt) |
| EIGHT | Q202、X229。第 8 档全部最优解以高概率没有严格误选。加入任意合法非硬行保持最优集。实际联合流满足 (I) 时排除平局端点，最坏查询相对偏移上界为 $\widetilde O(p^{-1/8})$。 | [全部查询证明](review/q101/close.md) · [列长与非硬掩码复核](review/checks-indep/out/q101_cavity.txt) |
| WINDOW | Q206。八键恢复概率的上极限严格小于 1。其精确极限和最大分差的最优幂次仍未知。 | [八键恢复边界](review/q101/boundary.md) · [最小分差](review/q101/projected.md) |
| ZERO | X211。可构造大初值精确选中任一相对内部解。按训练量选取足够多次高斯启动，严格误选阈值 6。 | [定理 Z](review/q101/zero.md) · [代数](review/checks-indep/out/q101_zero.txt) · [留出](review/checks-indep/out/q101_nearby.txt) |
| ENDPOINT | X212–213。相同零打分与总能量，秩受限初值可在 32 份第 16 档数据每份持续错 512 项，各向同性初值全部正确。组宽增大时差异仍在。 | [端点定理](review/q101/rank-endpoint.md) · [64 份证书](review/checks-indep/out/q101_rank_endpoint.csv) · [定理 W](review/q101/wide-flow.md) · [反集中](review/checks-indep/out/q101_persistence.txt) |
| SCALE | Q203。组宽增长时，单组秩受限初值的四分之一误选结论用了随组宽增长的充分尺度。待确定普通初值尺度下该结论是否保持。 | [尺度假设](review/q101/wide-flow.md) · [其他初值](review/q101/selection.md) |
| OPT | X202、X217。有限可分测量，初始守恒差的正或负惯性达到一侧列数时，联合流达到全局核范数解。允许矩形和分组 softmax。 | [定理 G](review/q101/tame.md) · [初值边界](review/q101/flow.md) · [计算](review/checks-indep/out/q101_tame.txt) |
| DUAL | X214、X218、X224。奇异值增长率给出全局最优对偶矩阵。归一化乘积负梯度和逐行权重均收敛。 | [增长率](review/q101/dual-rate.md) · [逐时证明](review/q101/pointwise.md) · [完整极限](review/q101/dual-limit.md) · [代数](review/checks-indep/out/q101_tame.txt) |
| TIE | X225。12 条秩一训练行和唯一最优打分方向，固定零初始打分、能量和守恒差仍可有两种对偶矩阵和相反的晚期测试符号。 | [构造 §6](review/q101/lex.md) · [计算](review/checks-indep/out/q101_lex.txt) |
| PICK | Q205。对偶极限存在。尚需由具体初值预测哪个对偶解及其余极限平局的实际符号。 | [极限式](review/q101/dual-limit.md) · [选解支撑](review/q101/selection.md) |
| RANK | X219。(I) 下选到最优集中秩最大的点，排除已恢复线段的两个端点。其他任务中最大秩可落在相对边界。 | [定理 H](review/q101/max-rank.md) · [八位应用](review/q101/full.md) · [反例](review/q101/selection.md) · [核验](review/checks-indep/out/q101_blocks.txt) |
| STEP | X220。固定步长充分条件、损失与物理时间首项。原 $k=1$ 的联合步长 1 和 0.5、直接步长 2 和 1 均有最终符号结论。 | [固定步长](review/q101/gd.md) · [插值](review/q101/interpolation.md) · [时钟](review/q101/clock.md) · [有限步证书](review/checks-indep/out/q101_gd.csv) |
| GLOBAL | Q201、X215、X221。原始抽样、单次高斯宽度 16，实际 5% 风险阈值直接 4、联合 6。对每个满足 (I) 的初值都适用。 | [统计与量词](review/q101/paired.md) · [留出结果](review/checks-indep/out/q101_nearby.txt) · [配对](review/checks-indep/out/q101_paired.txt) · [独立轨迹法](review/q101/single.md) |
| PAIR | X221、X226、X230。固定八位第 1–8 档，单份数据的误选风险与每项平均误选率均为联合更高。第 8 档留出分歧数为 91 对 0，按新抽直接侧上界每百万项至少多错 0.2562 项。 | [配对分析](review/q101/paired.md) · [独立留出](review/q101/holdout.md) · [区间](review/checks-indep/out/q101_holdout.txt) · [后续定号](review/checks-indep/out/q101_holdout_refine.txt) · [均值与证明](review/q101/mean.md) · [分层结果](review/checks-indep/out/q101_mean.txt) |
| PRIOR | Q105、X223。近邻已有两类间隔问题、特殊分解流、正负迁移及路径距离定理。Q107 的文献优先权未定。贡献集中在选解到严格符号的证明、抽样阈值、慢指数与正反修正的边界。 | [逐定理对照](review/q105/literature.md) · [全局证明](review/q105/tame.md) · [OV 应用](review/q105/huang.md) · [零打分](review/q105/zero.md) · [速率](review/q105/rates.md) · [组宽](review/q105/width.md) · [启动](review/q105/start.md) |

## 维护方式

1. 保持大写节点名稳定。新增节点时在图中写一条定义、连接所属主线，并在对应表中补一行。节点名只用于图表对应，不分配新的声明编号。
2. 状态只写在图中。更新时同步修改证据行和页首日期。已完成节点链接到证明或实验脚本与输出，开放节点链接到问题记录并写明判据。若猜想被反例否定，用 **✗ 已否定** 并保留反例。
3. 子问题完成不自动改变父节点状态。新增结论先写入[分支记录](review/agents/yinnet-codex.md)，合并时按 [AGENTS.md](AGENTS.md) 更新共享登记表。
