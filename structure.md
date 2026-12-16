# QK 学习动力学研究进展

更新于 2026-12-16 · [项目背景](review/01-background.md) · [声明登记表](review/02-claims-register.md) · [开放问题](review/05-open-questions.md) · [分支记录与编号对照](review/agents/yinnet-codex.md)

**总目标**　在相同数据和初始打分下，比较联合训练 Q、K 与直接训练打分矩阵 G。解释两者为何学到不同的属性交互、差异持续多久，以及何时会改变未见比较的检索决策。

**当前判断**　命题 C 已解释特定总体分布下反向分量的衰减。Q22 在没有单向目标的有限样本试点中发现了误选差异。下一步优先判断这些误选能否由两种训练选取的最大间隔解解释。

## 问题推进图

箭头表示研究问题的展开顺序。三列可以独立推进。节点开头的短名对应下方证据表中的同名行。

- **✓ 已证明**　有明确假设下的数学论证。
- **✓ 已复现**　指定实验或对照已完成，结论限于所测条件。
- **◐ 部分**　已有推导或数值支持，仍有关键问题未解。
- **○ 待验证**　已有可检验的问题，尚无决定性证据。

```mermaid
flowchart TD
    ROOT["ROOT · ◐ 部分<br/>QK 参数化如何改变属性匹配与泛化？"]
    FLOW["FLOW · ✓ 已证明<br/>联合流与直接流的更新方程不同"]
    ROOT --> FLOW

    INIT["INIT · ◐ 部分<br/>初始化如何影响早期匹配？"]
    GRAM["GRAM · ◐ 部分<br/>X6 初始 Gram 结构被放大"]
    EARLY["EARLY · ✓ 已复现<br/>X5、X7 早期误选与初值干预"]
    CLEAR["CLEAR · ○ 待验证<br/>Q21 何时消除早期干扰？"]
    FLOW --> INIT --> GRAM --> EARLY --> CLEAR

    PATH["PATH · ◐ 部分<br/>训练途中为何产生反向项？"]
    RESID["RESID · ✓ 已证明<br/>命题 C 残差对称化与衰减"]
    SCOPE["SCOPE · ◐ 部分<br/>X1–X3 组宽与分布的影响"]
    GENERAL["GENERAL · ○ 待验证<br/>Q1 多个匹配目标的一般规律"]
    FLOW --> PATH --> RESID --> SCOPE --> GENERAL

    SELECT["SELECT · ◐ 部分<br/>Q22 极限解能否解释泛化差异？"]
    ERRORS["ERRORS · ✓ 已复现<br/>X8 有限样本下的误选差异"]
    MARGIN["MARGIN · ○ 待验证<br/>两种最大间隔解会错在哪些样本上？"]
    ALIGN["ALIGN · ○ 待验证<br/>实际训练是否选中这些解？"]
    FLOW --> SELECT --> ERRORS --> MARGIN --> ALIGN
```

## 节点与证据

表内编号沿用共享登记表。进度 $\alpha=\operatorname{tr}(G)/8$ 适用于八比特任务。实验中“误选”指单比特测试的正负分差小于零。

| 节点 | 已知结论或待回答的问题 | 依据与记录 |
|---|---|---|
| ROOT | 分别检验打分矩阵的变化、原始分差的变化和误选。可解码性本身不能保证匹配独立。 | [背景 §2](review/01-background.md) · [报告第 2 页](QK-Reverse-Coupling-ZH.pdf#page=2) · [核验 §3.5–3.6](review/04-verification.md) |
| FLOW | 固定正交编码器，令 $G=U^\top V$、$F=-\nabla_G L$。联合流为 $\dot G=U^\top U F+FV^\top V$，直接流为 $\dot G=F$。 | [报告第 3 页式 (1)](QK-Reverse-Coupling-ZH.pdf#page=3) · [独立实现](review/checks-indep/indep_flows.py) |

### 初始化与早期干扰

| 节点 | 已知结论或待回答的问题 | 依据与记录 |
|---|---|---|
| INIT | 随机初值下，即使使用总体损失也能看到早期误选。其数量随头宽、初始化和训练进度如何变化仍待刻画。 | [X5–X7](review/02-claims-register.md) · [探针结果](review/checks-indep/out/adam_probe.jsonl) |
| GRAM | X6。在零打分附近，近似标量的梯度可放大 $(U_0+V_0)^\top(U_0+V_0)$ 的非对角结构。近似有效区间尚未量化。 | [推导 §3.4](review/04-verification.md) · [脚本](review/checks-indep/wishart_check.py) · [输出](review/checks-indep/out/wishart_check.txt) |
| EARLY | X5、X7。白化初值之和显著减少早期误选。原试点 Adam 第 400 步仍有 278 次误选，改用总体损失后为 0，早期放大不足以解释后期读数。 | [试点来源](review/checks-indep/pilot/PROVENANCE.md) · [脚本](review/checks-indep/pilot/q9_pilot_check.py) · [复现](review/checks-indep/out/q9_repro.jsonl) · [干预](review/checks-indep/out/q9_interv.jsonl) |
| CLEAR | Q21。给出头宽和初值尺度对早期误选率、消退进度的定量预测，并区分有限样本留下的误差。 | [问题 Q21](review/05-open-questions.md) · 已有对照 [H=16](review/checks-indep/out/q22_diag_H16k1.jsonl)、[H=32](review/checks-indep/out/q22_diag_H32k1.jsonl) |

### 训练轨迹与反向耦合

| 节点 | 已知结论或待回答的问题 | 依据与记录 |
|---|---|---|
| PATH | C8–C9。原分布从零打分出发，两种流都有早期反向项。需区分配权造成的出现次序与参数化造成的晚期差异。 | [报告第 11 页](QK-Reverse-Coupling-ZH.pdf#page=11) · [早期轨迹](review/checks-indep/out/early.jsonl) · [改变容易层的对照](QK_REVIEW.md#改变容易层就能改变出现顺序) |
| RESID | C4–C7、C10、C14。在命题 C 的分布与初值下，联合流的正向偏差和反向项均为 $4\lambda/(5\alpha)+O(\alpha^{-2})$，直接流两项均为 $O(e^{-3\alpha/8})$。两者最终都答对全部单比特比较。 | [假设](QK-Reverse-Coupling-ZH.pdf#page=4) · [联合流证明](QK-Reverse-Coupling-ZH.pdf#page=9) · [直接流证明](QK-Reverse-Coupling-ZH.pdf#page=10) · [读出](QK-Reverse-Coupling-ZH.pdf#page=14) · [独立复核](review/checks-indep/out/table1.jsonl) |
| SCOPE | X1–X3。只改变最难层权重的实验在等组 $n=2,\ldots,6$ 时支持系数 $n/(n+1)$。不等组出现正反偏差分离，一般极限未知。 | [核验 §3.2](review/04-verification.md) · [等组](review/checks-indep/out/general_n.jsonl) · [不等组](review/checks-indep/out/unequal_long.jsonl) · [随机初值](review/checks-indep/out/perturb_long.jsonl) |
| GENERAL | Q1、Q4、Q6。刻画哪些数据曲率与匹配结构允许推广对称修正，哪些会导致相互抵消或组间失衡。多个有向目标仍需论证。 | [一般化问题](review/05-open-questions.md) · [原机制第 9 页式 (10)](QK-Reverse-Coupling-ZH.pdf#page=9) |

### 极限解选择与泛化

| 节点 | 已知结论或待回答的问题 | 依据与记录 |
|---|---|---|
| SELECT | Q22。试点 $\gamma=0$，没有命题 C 的非零单向目标。需要区分有限进度的误选与极限方向造成的误选。 | [Q22 原问题](review/05-open-questions.md) · [试点与梯度流对照 §3.5–3.6](review/04-verification.md) |
| ERRORS | X8。头宽 16，每个查询一个负样本，32 个种子共 65,536 次测试。$\alpha=8$ 时联合流误选 318 次，直接流 12 次。改为四个负样本时两者均为 0。仅覆盖所测进度。 | [训练脚本](review/checks-indep/pilot/q22_gd.py) · [逐种子梯度流](review/checks-indep/out/q22_flow_H16.jsonl) · [离散 GD 核对](review/checks-indep/out/q22_gd_literal.jsonl) |
| MARGIN | Q22 静态检验。对每个种子的同一组训练约束，分别求最小 Frobenius 范数和最小核范数的单位间隔解，比较逐样本测试分差、误选和平局。核范数解若不唯一，需区分不同最优解的预测。 | [Q22 待办](review/05-open-questions.md) · [样本构造](review/checks-indep/pilot/q22_gd.py) · [第 14 页仅证明总体问题](QK-Reverse-Coupling-ZH.pdf#page=14) |
| ALIGN | Q22 动态检验。延长训练，按最小训练分差归一化后比较实际轨迹与最优解集，并核对误选样本是否重合。仅误选总数相近或满足因子化 KKT 条件，均不足以确认猜想。 | [现有轨迹的读出范围](review/checks-indep/pilot/q22_gd.py) · [初值对照](review/checks-indep/out/q22_diag_H16k1.jsonl) · [问题 Q22](review/05-open-questions.md) |

## 维护方式

1. 保持大写节点名稳定。新增节点时在图中写一条定义、连接所属主线，并在对应表中补一行。节点名只用于图表对应，不分配新的声明编号。
2. 状态只写在图中。更新时同步修改证据行和页首日期。已完成节点链接到证明或实验脚本与输出，开放节点链接到问题记录并写明判据。若猜想被反例否定，用 **✗ 已否定** 并保留反例。
3. 子问题完成不自动改变父节点状态。新增结论先写入[分支记录](review/agents/yinnet-codex.md)，合并时按 [AGENTS.md](AGENTS.md) 更新共享登记表。
