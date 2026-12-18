# yinnet-codex 分支记录

## 2026-12-18　R5 查询与掩码的联合分布

以 `49fda4c` 的 [R4 总述](../../proposal.md)为起点，对照 [QK-Joint-Law-Checks 原件](../../QK-Joint-Law-Checks/README.md)。来源只含构造、脚本和表。下列解析结论由[本分支复核](../joint-law/README.md)给出。A 至 F 是数据构造名，D₀ 是四边匹配的第二种分配，E、F 对应四环脚本局部名称 A、B。构造 C 与报告命题 C、几何事件 $C_0,C_1,C_2$ 分列。保留 Q204、Q205、Q109–Q112 编号。

| 编号 | 结论及范围 | 可复核依据 |
|---|---|---|
| X242 | **复现** 三个原程序及三张表。双因子独立积分复核 B 前十个检查点、E 的变号及 $L=5$ 的混合修复时间。 | [复跑](../checks-indep/joint_replay.py) · [输出](../checks-indep/out/joint_replay.txt) · [双因子](../checks-indep/joint_flow.py) · [读数](../checks-indep/out/joint_flow.txt) |
| X243 | **已证** A、B 每掩码 16 个查询。A 达 $C_2$，B 在 $C_0$ 外。B 的两个范数解各自唯一且逐行分差均为 1，各错 256 项，严格错误只重合 128 项。 | [静态证书](../joint-law/primary.md) · [整数脚本](../checks-indep/joint_law.py) · [秩与分差](../checks-indep/out/joint_law.txt) |
| X244 | **已证** B 零打分、相等正标量 Gram 初值下，实际对偶证书的次阶矩阵块选 $r=1/6$，首幂 $\sqrt{5/6}$，256 个方向平局各半正负，晚期直接错 256 项，联合错 384 项。Q205 的可解特例。 | [平局证明](../joint-law/primary.md) · [逐行对偶](../q101/dual-limit.md) · [谱与符号](../checks-indep/out/joint_law.txt) |
| X245 | **已证** B 仅准对称变化并固定逐行分差时，核范数最优点不新增误选。真正最优位移的对称与反对称部分各自都会改变训练分差。收窄 Q110 的机制解释。 | [受限解](../joint-law/primary.md) · [符号检验](../checks-indep/out/joint_law.txt) |
| X246 | **已证** 均值为 $I/d$ 的纯硬行分布中，掩码概率与掩码条件下至多四阶符号矩决定是否存在 (I) 初值导致持续误选。三阶不足。 | [四阶判据](../joint-law/README.md) · [X231](../q101/flat.md) · [条件矩](../checks-indep/out/joint_law.txt) |
| X247 | **已证** E、F 查询、负键、掩码边缘与条件一至三阶矩相同。指定初值下 E 只纠正一次，F 持续错 512 项，均无跨组打分。 | [四环](../joint-law/README.md) · [变号](../joint-law/repair.md) · [核对](../checks-indep/out/joint_flow.txt) |
| X248 | **已证** 两组各 $4n$ 位，独立均匀选环对再按 E 或 F 选位，所有跨组硬掩码等概率。复制初值后修复时间乘 $n$，晚期误选率分别为 0 与 $1/4$。 | [分块证明](../joint-law/README.md) · [八位块核验](../checks-indep/out/joint_law.txt) |
| X249 | **已证** C、D₀ 的相同四边匹配，C 的权重为零时指定轨迹持续错 256 项，任意正权时仅一次变号、永久全对。 | [匹配与降维](../joint-law/repair.md) · [枚举](../checks-indep/out/joint_law.txt) |
| X250 | **已证** 上述平均 logistic 流的永久修复时刻满足 $t_c\sim(6/7)(3/2)^{11/3}\varepsilon^{-11/3}/\log(1/\varepsilon)$。Q204 的结构化案例，未推及均匀小高斯。 | [时间渐近](../joint-law/repair.md) · [数值表](../../QK-Joint-Law-Checks/matching.csv) · [独立读数](../checks-indep/out/joint_flow.txt) |

## 2026-12-17　理论总述与结论分支树

[理论总述](../../proposal.md)依据 [R4 进展图](../../structure.md)串联训练支持、最大间隔选解与未见决策，区分早期干扰、持续误选和命题 C 的反向残差。文中并列八位抽样、组宽增长与最坏样本的门槛，列出 Q109 的两种 0 对 128 反例和 R5 的七个待验证目标。沿用已有证据编号。

## 2026-12-17　Q109 交叉复核与研究结构同步

本地起点与 `origin/agent/yinnet-codex` 均为 `152a585`。只读对照 `origin/agent/mac-claude@af24f96` 的 X108–X110 和 Q109–Q112，保留 Mac 编号。详见[对照与证明](../q109/cross-review.md)。以下条目供合并时登记。

| 编号 | 结论及范围 | 可复核依据 |
|---|---|---|
| X238 | **复现** X108–X110。统一分母后 12 份二阶误差与本地记录之差小于 $4.4\times10^{-11}$。352 份训练行均有模 107 满秩证书。$k=1$ 的 1,146 项核范数独有误选中，加对称部分复现 866 项，另错 354 项。 | [脚本](../checks-indep/q109_archive.py) · [结果](../checks-indep/out/q109_archive.txt) · [平局](../q101/gap.md) |
| X239 | **已证** 八位分层无放回抽样中，训练行秩亏概率对每档均小于 $5.58\times10^{-32}$。每份合法训练集都满秩的最小 $k$ 为 114。 | [§3](../q109/cross-review.md) · [有限域计数](../checks-indep/q109_support.py) · [结果](../checks-indep/out/q109_support.txt) |
| X240 | **已证** $C_0\setminus C_1$ 有正概率恰在 $1\le k\le222$。**统计** 512 份嵌套试验零次命中，单侧 95% 上界 0.584%，与此前的风险排序分开报告。 | [§4](../q109/cross-review.md) · [原证书](../checks-indep/out/q101_sampling.csv) · [计数](../checks-indep/out/q109_support.txt) |
| X241 | **已证** $C_0\setminus C_1$ 和 $\neg C_0$ 都有合法的满秩训练集，满足 (I) 的两种零打分起点可分别错 0 与 128 项。另有 $\neg C_0$ 的秩亏例使训练分差全程相同。 | [§5](../q109/cross-review.md) · [整数核验](../checks-indep/q109_support.py) · [结果](../checks-indep/out/q109_support.txt) |
| D205 | Q109 §1.3 的存档推论可由 X238 及平局证书补全。“差集为空”和“锥外必有唯一解”推广到整个抽样分布均被反例否定。Q205 仍涵盖满足 (I) 的多解情形。 | [证据与反例](../q109/cross-review.md) |

**结构维护**　从 Mac 同步[工具](structure_tool.py)和[指南](counts-guild.md)。本分支只维护根目录的[研究进展图](../../structure.md)。从仓库根目录运行 `python3 -I review/agents/structure_tool.py show main` 查看。编辑后运行 `sync` 和 `check`。R3 回答按 `a105436` 的证据回填，R4 纳入本次复核。R5 仍按三个支柱、七个目标跟踪。

## 2026-12-17　Q101、Q105 跨分支复核

在 `agent/yinnet-codex@a105436` 上对照 `agent/mac-claude@ba755de`，共同基线 `28de269`。[声明裁决、阈值口径和初值对照](../q101/cross-review.md) · [证明依赖与复现](../q101/record.md)。X101–107、Q106–107 沿用 Mac 归属。下表供合并时登记，X201–231 保持原编号。

| 编号 | 待登记内容与状态 | 证明与核验 |
|---|---|---|
| X232 | CONFIRMED。硬行的 Frobenius 解为 $Q=P_K(I)$。若 $Q$ 到 $I$ 的最早可行比例为 $\tau$，全部约束引起的修正至多 $\tau d_K$，任一核范数解距总体线段至少 $(1-\tau^2)d_K/2$ | [B1](../q101/sampling.md) · [位移及逐列计数](../q101/displacement.md) · [352 份](../checks-indep/out/q106_archive.csv) |
| X233 | CONFIRMED。全空间内点、共同恢复、共同最优点依次蕴含，逆向分别有种子 112、130 及八行例子。均匀八位硬层的闭半空间深度恰为 $1/8$ | [几何与证书](../q101/sampling.md) · [脚本](../checks-indep/q106_archive.py) · [结果](../checks-indep/out/q106_archive.txt) |
| X234 | CONFIRMED。定理 R 的硬行内点和实际联合流内部方向下，可见残差有至二阶的展开，余项 $O(\alpha^{-3})$，保留选点与守恒差。具体平衡存档的入口只作数值诊断 | [推导](../q101/second-order.md) · [轨迹](../checks-indep/out/q107_second.csv) · [入口](../checks-indep/out/q107_second_entry.csv) · [初值](../checks-indep/out/q107_initial.csv) |
| X235 | CONFIRMED。原分布同迹进度的正反修正，Frobenius 路径为 $(-32/15,8/15)\lambda$，核范数路径为 $(-4/3,4/3)\lambda$，差与两流的 $1/\alpha$ 系数差相同 | [路径全局性及组间坐标](../q101/regularization-path.md) · [约化 KKT](../checks-indep/out/q107_paths.csv) |
| X236 | CONFIRMED 条件式，REFUTED 一般 C′。两者均选到内部时，全 $W$ 等式要求联合流偏离中点时对称残差仅跨组，核范数路径偏离中点时反对称残差仅跨组，二者合起来充要。组内反对称残差均非零时可确定核范数路径的选点 | [判据](../q101/regularization-path.md) · [八位与四位反例](../q101/counterexamples.md) · [积分](../checks-indep/out/q107_examples.txt) · [路径选点](../checks-indep/out/q107_selection.txt) |
| X237 | CONFIRMED。均匀总体七块线性响应，正进度紧区间内直接流和严格平衡联合流的相对稀释算子分别为恒等和反对称投影 | [证明 §5](../q101/q21-proposal.md) · [七块及 13 组对照](../checks-indep/out/q101_cross_q21.txt) |

### 分歧与编号对照

| 编号 | 来源与修正 |
|---|---|
| D202 | X106 对应 X201、X231。变分夹逼成立。有限非对称扰动下的完全平坦、代理最优点等价均 REFUTED。见[极因子二阶例](../q101/local.md)和[352 份复核](../checks-indep/out/q101_cross_local.txt) |
| D203 | X105 对应 X205–206、X229–230、X232–233。把入锥等同恢复、将第六档后投影视为总可行均 REFUTED。138 份投影不可行。Mac 跨档并非全嵌套，7.104 是 200 份严格内点的插值，三个 5% 风险阈值为 4、6、9。见[口径](../q101/cross-review.md) |
| D204 | X107 对应 X207、X234–236。Mac 所写总体残差缺投影后的对角项。平衡中点的旧二阶式缺 $-\Pi_W(S^2+A^2/2)$，REFUTED。$k=11$ 标量系数为 2.59279，旧式为 2.83301。见[反例](../q101/counterexamples.md)。不影响 C6 |
| X101–104 | X101 由 X203–204 的实际轨迹与反序例界定范围。X102 对应 X210。X103、X104 的七块及局部稀释对应 X237，永久消退保留 Q204。Mac 早期“总体线段 C5”应作 C13，旧上下文编号另见下表 |

### 合并建议

- Q106 的典型位移与长尾分布、Q21 的全轨迹小初值极限、一般平衡起点的进入判定均 INCONCLUSIVE。Q107 保留两组内反对称项同时消失且缺少配对结构时的路径选点问题。下一步见[裁决 §4](../q101/cross-review.md)。
- `CLAUDE.md` 和 `review/03-assessment.md` 中的 X8 限定到观察进度。两流在极限都可能误选。文献部分依[Q105 §10](../q105/literature.md)更正 Gunasekar 的全局性说法、OV 与 QK 的模型区分、已有负迁移与路径距离先例。Q107 不主张文献优先权。
- 日志候选为“复核 Mac X101–107，补充锥投影和三类恢复条件，证明联合流二阶残差、显式路径差的适用范围和七块响应，给出等权反例，更新 Q105 文献边界”。

## 2026-12-16

在[研究进展图](../../structure.md)保留三条问题线，按[Q101 主报告](../q101/README.md)、[Q105 文献定位](../q105/literature.md)和[多进程探索记录](../q101/record.md)更新证据。原问题与 X101 来自 `agent/mac-claude@53132e3` 的 `review/agents/mac-claude.md` §1、§3、§5。可用 `git show 53132e3:review/agents/mac-claude.md` 读取。以下为本分支待合并条目，状态按证明和证据类型分别标注。

### 编号对照

[早期上下文](../../QK_CONTEXT.md)与[分支审阅](../../QK_REVIEW.md)使用旧编号。研究进展图统一使用[共享登记表](../02-claims-register.md)编号。

| 旧编号 | 共享编号 | 内容 |
|---|---|---|
| C1 | C6、C10 | 联合流的晚期系数与初值邻域 |
| C2 | C7 | 直接流的衰减上界 |
| C3 | C8、C9 | 早期展开与变号 |
| C4 | C1、C14 | 全程可解码的充分条件与后期单比特正确性 |
| C5 | C13 | 总体分布下的最大间隔解集 |

### 对共享条目的更新建议

- 保留 C6、C7、C13 在原分布下的陈述。X207、X208 给出命题 C 系数的推广与失效条件。Q20 的局部几何由 X201 回答。
- 保留 X8 的有限进度计数。撤去“误选是因子化特有的”和“到四个负键就全消失”的极限解读。X203 显示两者都会错，且早晚出错的测试项可不同。X101 所见“更多、更早”只宜描述特定对照。
- Q22 的静态比较及四种存档轨迹的最终符号已解。Q101(a) 由 X201、X231 回答，(b) 由 X203、X205–206、X217–221、X226–230 回答，(c) 由 X207–208、X216、X222 回答。X211–213 给出初值与平局的边界。X224、X225 进一步刻画逐行极限和对偶解的选择。Q105 见[文献表](../q105/literature.md)和 X223。
- X6、Q21 的首达近似与头宽律见 X210。永久消退另留[可直接分发的提案](../q101/q21-proposal.md)。Q102 的方向指数见 X209，指定初值的可观测时刻仍待求。

### 待登记的扩展

| 编号 | 内容和范围 | 状态与证明 | 可复核记录 |
|---|---|---|---|
| X201 | $J_N=\Vert G\Vert _*^2/(2d)$ 与去掉对称无迹惩罚的 $J_0$ 在正标量阵处二阶一致，在对称半正定锥上精确一致。邻域中一般最优点相同的加强版有反例 | [定理和反例](../q101/local.md) · [插值](../q101/proxy.md) | [代数](../checks-indep/out/q101_local.txt) · [96 份数据](../checks-indep/out/q101_proxy.csv) |
| X202 | 有限可分连续流。守恒差有 $d$ 个正或 $d$ 个负特征值时分离并收敛到因子间隔驻点，附加余秩、乘子或切空间条件得到全局核范数方向。包括满足该初值条件的全部三维秩一测量 | [定理 A](../q101/flow.md) · [B](../q101/residual.md) · [再消元](../q101/third.md) | [外部切换的局限](../checks-indep/out/q101_switching.txt) · [真实轨迹](../checks-indep/out/q101_witness.txt) |
| X203 | 原 32 份样本，$k=1,2,4,16$，四类因子初值逐类最终错 1404、368、8、0 项，直接流 328、28、0、0 项。四个方向平局实际为正 | [计算机辅助证明](../q101/validation.md) · [低秩排除](../q101/gap.md) · [线段](../q101/face.md) | [512 条轨迹汇总](../checks-indep/out/q101_flow_summary.txt) · [平局](../checks-indep/out/q101_ties.csv) |
| X204 | 同一初始打分的实际轨迹可以颠倒首次误选次序或错误数排序。$k=1$ 原联合轨迹进度 5 时 312 个误选中 114 个最终仍错 | [反例](../q101/witness.md) · [逆向比较](../q101/local.md) · [首达证明](../q101/checkpoints.md) | [反例输出](../checks-indep/out/q101_reverse.txt) · [检查点](../checks-indep/out/q101_checkpoint_pilot.csv) |
| X205 | 八位独立抽样。所有后续档整份数据至少一项严格误选的概率不超过 5%，静态 Frobenius 与核范数阈值分别 4 与 6，同时恢复两种总体解集为 9 | [统计结论，联合置信度至少 95.5%](../q101/risk.md) · [无模拟充分界 38](../q101/sampling.md) · [最坏样本](../q101/dense.md) | [统计](../checks-indep/out/q101_statistics.txt) · [解析界](../checks-indep/out/q101_sampling.txt) |
| X206 | 每组 $p$ 位、全部 $4^p$ 个查询、固定整数 $k$。恢复两解集的概率趋一阈值恰为 9。$k\le7$ 以高概率有严格错误，平均率至多 $O(1/p)$。$k=8$ 随机查询任一位错的概率趋零 | [充分](../q101/groups.md) · [必要](../q101/width-lower.md) · [临界](../q101/boundary.md) · [误选](../q101/eight.md) | [维数](../checks-indep/out/q101_width.txt) · [边界](../checks-indep/out/q101_boundary.txt) · [指数](../checks-indep/out/q101_eight.txt) |
| X207 | 硬行凸包内点和内部选解下，联合可见残差的下一阶由硬行曲率、选点和对称化共同决定。命题 C 得 $4\lambda/5$，每种存档初值 $k=16$ 有 12/32 份正反修正异号 | [定理 R](../q101/face.md) · [符号证书](../q101/sampled-c.md) | [系数](../checks-indep/out/q101_transfer.txt) · [逐初值](../checks-indep/out/q101_transfer.csv) |
| X208 | 等组完整硬层上的配对对称性保证内部选解。指定配权的不共用属性匹配给 $p\lambda/(p+1)$。共享属性可在保留低阶矩的总体上异号 | [配对定理与四边反例](../q101/matching.md) | [精确计算](../checks-indep/out/q101_matching.txt) |
| X209 | 正乘子、满秩、已选解且 $0<\kappa<1$ 时，受限反对称能量比例给出几乎处处的精确衰减指数。96 份数据在 $(0.03696,0.29874)$，直接方向均为 $\Theta(1/\alpha)$ | [定理 S](../q101/rates.md) · [任意慢指数](../q101/slow.md) | [逐份指数](../checks-indep/out/q101_rates.csv) · [二维](../checks-indep/out/q101_slow.txt) |
| X210 | 小初值首达由最大奇异子空间决定。总体高斯头宽 16 单项误选率趋于 7.5034%，固定原抽样再缩小初值每份联合流首达错 744–848 项 | [首达定理](../q101/start.md) · [宽度](../q101/start-risk.md) · [抽样与延迟](../q101/start-data.md) | [头宽](../checks-indep/out/q101_start_risk.txt) · [样本](../checks-indep/out/q101_start.txt) · [秩一障碍](../checks-indep/out/q101_rank.txt) |
| X211 | 零打分大初值可逼近核范数最优集任一点并精确选中任一相对内部点。指定选解初值或充分多高斯启动再选取，未扰动联合流 5% 阈值 6，直接流 4。另有微扰模型结论 | [定理 Z](../q101/zero.md) · [独立统计，99.5%](../q101/nearby.md) | [代数](../checks-indep/out/q101_zero.txt) · [留出](../checks-indep/out/q101_nearby.txt) |
| X212 | 零打分等能量，秩四单组大初值与各向同性大初值均选中全局方向。原 $k=16$ 每份错 512 与 0。前者严格误选阈值 225，末档另有 1024 项平局 | [端点定理与 225 的解析证明](../q101/rank-endpoint.md) · [满足 (I) 的边界](../q101/endpoint.md) | [64 个端点](../checks-indep/out/q101_rank_endpoint.csv) · [解析界](../checks-indep/out/q101_persistence.txt) · [另取 8192 份](../checks-indep/out/q101_full.txt) |
| X213 | $p$ 增长，$a\ge p^{60}$，同一随机排列的全部 $9\le k<(2^p-1)^2$ 前缀同时以高概率选中全局方向。单组起点误选比例依概率趋于 $1/4$，固定前缀序列的晚期绝对偏差上极限期望为 $O(p^{-1/2})$。各向同性和直接流最终全对 | [定理 W，先取训练时间极限](../q101/wide-flow.md) | [符号反集中核对](../checks-indep/out/q101_persistence.txt) · [有限维对照](../checks-indep/out/q101_rank_endpoint.csv) |
| X214 | 消去主奇异空间后，剩余未归一化乘积确定相对权重至趋零误差。另用局部谱判据和十二个凸组合独立排除部分端点 | [熵投影](../q101/entropy.md) · [消元](../q101/complete.md) · [组合界](../q101/endpoint-hull.md) | [熵核对](../checks-indep/out/q101_entropy.txt) · [组合计数](../checks-indep/out/q101_endpoint_hull.txt) |
| X215 | 宽度 16 的单次高斯起点，独立条件抽样共检查 1,996 份、接受 296 份，全部逐条验证持续误选。第 1 至 6 档的单份风险均高于直接流 | [独立于一般全局定理的证明与统计界](../q101/single.md) | [完整抽样](../checks-indep/out/q101_single_draws.csv) · [证书](../checks-indep/out/q101_single.csv) · [统计](../checks-indep/out/q101_single.txt) |
| X216 | 不等宽 $p<q$，小组和大组对角分别按 $\log t$、$(\log t)^{p/q}$ 增长。指定单向正倾斜的反向首项符号为 $p^2-q$ 的符号。抵消时进一步依赖初值 | [结论](../q101/unequal.md) · [入口](../q101/unequal-entry.md) · [临界项](../q101/unequal-cross.md) | [换算与系数](../checks-indep/out/q101_unequal.txt) |
| X217 | 任意有限可分矩形测量，(I) 下联合流收敛到全局最小核范数方向。包括任意正权重、logistic、分组 softmax、指数损失。直接流收敛到唯一 Frobenius 方向 | [定理 G](../q101/tame.md) · [有界](../q101/flag.md) · [无界](../q101/sphere.md) · [速率上界](../q101/upper-rate.md) | [坐标与导数恒等式](../checks-indep/out/q101_tame.txt) · [先例条件](../q105/tame.md) |
| X218 | 按奇异值取反双曲正弦后除以最小训练分差的对数，得到最优对偶证书的全时间极限。归一化乘积梯度在该证书每个正奇异值的两侧子空间上逐时收敛 | [增长率](../q101/dual-rate.md) · [逐时估计](../q101/pointwise.md) | [分块恒等式](../checks-indep/out/q101_tame.txt) · [多组对照](../checks-indep/out/q101_blocks.txt) |
| X219 | (I) 下实际联合方向在全部最优解中秩最大。最大秩可在相对边界。高斯全支撑且 (I) 几乎必然时，极限分布的支撑是整个最优集 | [定理 H](../q101/max-rank.md) · [满秩与八位应用](../q101/full.md) · [选解反例](../q101/selection.md) | [四位与三维实例](../checks-indep/out/q101_blocks.txt) |
| X220 | 充分小的固定步长或满足有限步判据的全批量 GD 也有全局方向与最大秩。原 $k=1$ 四个实际步长分别复得 1404 和 328。损失首项由最优值决定 | [步长条件](../q101/gd.md) · [插值](../q101/interpolation.md) · [时间换算](../q101/clock.md) | [64 条联合迭代](../checks-indep/out/q101_gd.csv) |
| X221 | 原始八位抽样，直接与 (I) 联合的实际误选阈值为 4、6。单份风险第 1–7 档联合较高，平均误选率第 1–4 档联合较高。与 X205 共同置信度至少 95.0036%。另组平均率比较至第 5 档 | [区间与配对](../q101/paired.md) · [独立内点证明](../q101/unperturbed.md) · [设计](../q101/design.md) | [65,536 个前缀](../checks-indep/out/q101_paired.csv) · [同时区间](../checks-indep/out/q101_paired.txt) |
| X222 | 正交多组、联合硬行投影包围零，(I) 下所有组增长，幂次由最小贡献与组宽之比决定。完整硬行联合指数倾斜有逐边正反公式，允许共享属性 | [多组定理与式 (10)](../q101/blocks.md) | [协方差与三组积分](../checks-indep/out/q101_blocks.txt) |
| X223 | 用 X217 证明固定注意力 OV 模型的方向，给出独立唯一性证书。任意正类计数的无约束特征模型达到中心化标签方向 | [OV](../q105/huang.md) · [特征](../q105/features.md) · [原文比较](../q105/literature.md) | [代数核验](../checks-indep/out/q101_huang.txt) |
| X224 | 在 X217、X220 的条件下，归一化乘积负梯度与各行权重都收敛。给定选中的对偶矩阵，极限权重由相对熵最小化确定，并给出正权重行的分差常数 | [完整对偶定理](../q101/dual-limit.md) · [时钟](../q101/clock.md) | [输运、度量及截断](../checks-indep/out/q101_tame.txt) |
| X225 | 12 条等权秩一比较，原问题方向唯一。两个满足 (I) 的零打分初值可保持能量和守恒差相同，选中不同对偶矩阵，未见比较分别趋于正负无穷。按奇异值字典序选对偶解的猜想不成立 | [构造与证明 §5–6](../q101/lex.md) | [初值和秩一轨道](../checks-indep/out/q101_lex.txt) |
| X226 | 八位 $k=8$ 新增 131,072 份。有 91 份保证仅联合错、0 份可能仅直接错。与 X221 的 A 组合并后第 1–8 档单份数据风险均为联合更高，同时置信度至少 95.0003% | [固定设计、统计和追加核验](../q101/holdout.md) | [逐份](../checks-indep/out/q101_holdout.csv) · [区间](../checks-indep/out/q101_holdout.txt) · [末六份](../checks-indep/out/q101_holdout_refine.txt) |
| X227 | $p\to\infty$，每查询八键。独立半样本正则逆矩阵的入射块和目标块有常数上界。硬行非负且组迹为零、列长和为 $p$ 的矩阵，最小两倍分差至多 $Cp^{-1/2-1/80000}$ | [正则逆矩阵](../q101/resolvent.md) · [对角](../q101/diagonal.md) · [初步间隔](../q101/ridge.md) | [双射和分块验算](../checks-indep/out/q101_ridge.txt) |
| X228 | 在 X227 的归一化下，Frobenius 范数至多 $C\sqrt p$。最小核范数若等于 $2p$，最优集就是总体线段。否则所有最优解的对称部分均有常数正下界 | [删列与恢复 §1–6](../q101/cavity.md) | [列插入与极分解](../checks-indep/out/q101_cavity.txt) |
| X229 | 组宽增长时，全部单比特测试以高概率最终严格答对的最小固定整数是 **8**，两种总体最优解集恢复仍需 **9**。第 8 档加入任意非硬行不改变原问题最优集，对偶乘子只需补零。最坏查询相对组均值的偏移至多 $\widetilde O(p^{-1/8})$ | [重抽](../q101/promotion.md) · [校正 §5](../q101/incidence.md) · [滤波](../q101/filter.md) · [间隔与宽度](../q101/projected.md) · [全部比较](../q101/close.md) | [重抽与幂次](../checks-indep/out/q101_projected.txt) · [完整测试](../checks-indep/out/q101_cavity.txt) |
| X230 | 八位第 1–8 档的实际流，单份数据风险和平均每项误选率均为联合较高。第 5–8 档另抽 56,164,352 份直接侧训练数据，末档保守差值下界为每百万项 0.2562 项。含三个阈值的同时置信度至少 96.88% | [分层与均值下界](../q101/mean.md) · [硬行](../q101/screen.md) · [全约束](../q101/screen-full.md) | [分块计数](../checks-indep/out/q101_screen.csv) · [汇总和预算](../checks-indep/out/q101_mean.txt) |
| X231 | 平均硬行是 $I/d$ 时，以不可见对称方向的最坏列和最小特征值给出误选可达充要条件。八位全部查询、一个负键、零打分、因子谱与所有训练分差相同，联合流可错 0 或 128 项。误选半径 $d^{-1/2}$ 量级与均匀单项指数均可达 | [选解、有限判据与构造](../q101/flat.md) | [整数核对](../checks-indep/q101_flat.py) · [方向与计数](../checks-indep/out/q101_flat.txt) |

解析命题由各页证明承担。表内脚本输出验证对应恒等式、边界例子或有限样本，未作形式化证明检查。复现命令见[记录 §3](../q101/record.md)。

### 待登记的读数修正

**D201。** [旧脚本](../checks-indep/indep_flows.py#L343)的不等宽组均值用了等宽换算。保留原始记录。正确换算为 $d\alpha(1+\beta)/(2p)$ 和 $d\alpha(1-\beta)/(2q)$，见[推导 §5](../q101/unequal.md)与[修正输出](../checks-indep/out/q101_unequal.txt)。这影响 X3 的组均值解释，未改变积分和交叉项本身。

### 待登记的问题

| 编号 | 进度与判据 | 关键证据 |
|---|---|---|
| Q201 | 已解。宽度 16 单次普通高斯起点的 5% 阈值为 6。全局性由 X217 解决，线段平局由 X219 排除，其余平局按两端保守处理 | [全局证书](../q101/tame.md) · [满秩](../q101/full.md) · [统计](../q101/paired.md) |
| Q202 | 已解。第 8 档两种目标的全部最优解以高概率无严格误选。定理 H 排除实际轨迹选择总体线段端点 | [X229](../q101/close.md) |
| Q203 | 部分。X213 全对一侧已无大尺度要求，单组秩受限一侧能否降到普通初值尺度？在有特殊不可见方向的数据上，四位部分查询已有 0 与 8 项的差异，X231 进一步覆盖八位全部查询下的 0 与 128 项 | [选解 §2](../q101/selection.md) · [组宽动力学](../q101/wide-flow.md) |
| Q204 | 对原始固定初值，如何界定首次全对与此后永久全对之间的间隔？如何由慢指数给出最后一次误选改变的时刻？ | [Q21 提案](../q101/q21-proposal.md) · [慢指数](../q101/rates.md) |
| Q205 | 如何由具体因子初值预言选中的对偶矩阵与平局测试的胜负？X224 证明极限存在，X225 排除原问题唯一和奇异值字典序两条捷径 | [逐行极限](../q101/dual-limit.md) · [反例](../q101/lex.md) |
| Q206 | 临界 $k=8$ 恢复概率的极限是多少？最大硬行分差与单列偏移能否给出同阶下界？ | [恢复界](../q101/boundary.md) · [分差界](../q101/projected.md) · [最坏列](../q101/close.md) |

### 合并日志候选

新增 Q101 的全局核范数和最大秩选解、局部二阶等价、完整对偶极限、实际训练的严格误选阈值及命题 C 的多组推广。固定八位时联合流在第 1–8 档的整份风险和平均误选率均较高。组宽增长时全对和恢复两个阈值为 8 和 9。Q105 核对近邻定理、假设和贡献边界。修正 X3 组均值的读法，补充 X8 的晚时结论，给出 Q21 首达与消退的研究入口。
