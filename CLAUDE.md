# QK 学习动力学理论 · 命题 C（单向匹配与反向分量）

## 这个仓库是什么

研究 QK（query–key）模块学习动力学的理论报告**命题 C**，以及审阅者的持续审阅工作区。

- 原始材料（**只读，不要修改**）：`QK-Reverse-Coupling-{EN,ZH}.pdf`（14 页）、`QK-Reverse-Coupling-Sources.zip`，以及解压后的 `QK-Reverse-Coupling-Sources/`（TeX 源、`checks/` 脚本与数据，SHA256 已校验）。
- 审阅工作区：`review/`。入口是 `review/README.md`。

## 一段话的结论

模型是 8 位符号属性（A、B 两组各 4 位）的双线性检索，配合总体成对 logistic 损失。比较两种训练：$G=U^\top V$ 两因子同步梯度流（联合流），和直接训练 $G$（直接流）。负键分布只在 4 阶统计量中编码单向目标 $\lambda E_{15}$。

主定理：联合流满足 $G_{15}-\lambda=G_{51}=\frac{4\lambda}{5\alpha}+O(\alpha^{-2})$，其中 $\alpha=\operatorname{tr}G/8\sim\log t$。直接流的这两项偏差为 $O(e^{-3\alpha/8})$。机制是因子化带来的预条件 $AF+FK$：其中 $A+K$ 含 $2\,\mathrm{sym}(Y)$，在标量梯度方向下产生对称化漂移。

审阅判断：数学与数值**可复现、未发现错误**。贡献是"QK 因子化的次主阶隐式偏好（残差对称化）"在一个精心控制的玩具模型中的严格刻画。局限在于：设定窄；分离只在渐近意义下成立；对称初值下模型从不误选；缺少文献定位。

试点（Q9、Q22 已确认，见 `review/04-verification.md` §3.5–3.6 与 X7、X8）：试点脚本已从同伴会话恢复到 `review/checks-indep/pilot/`，original 行精确复现（278 / 0 / 20 of 34 / 0.5516）。试点没有单向目标（γ=0），本文机制按设计不存在。第 400 步的误选是**有限样本泛化误差**：换成总体损失后为 0，非对角结构由抽到的训练样本决定。早期 Gram 放大（X6，因子化把 $(U_0+V_0)^\top(U_0+V_0)$ 整体放大）只主导早期误选。Q22 换成 GD（即报告的两种流）后：直接训练 G 几乎零误选，因子化约 310 次（H=16），所以**误选是因子化特有的有限样本效应**（X8）。Adam 下"直接训练误选更多"是直接 Adam 对照的伪影。因子化误选 = 早期 Gram 放大 + 一个与初值无关、随训练增长的有限样本成分。注意：总体损失探针（X5）的"不需要有限样本"只适用于早期，不适用于试点的第 400 步。

文献定位：
- 动力学工具都已知：Arora 2018 预条件、Du 2018 平衡守恒、Dominé 2025 λ-balanced。
- C3/C7 是 Soudry 2018 Thm 4 的实例，C13 基本已知（Tarzanagh 2023）。
- 主结论 C6 在检索范围内未见先例。
- 最近邻 Huang 2025 与 Ma 2026 在**主阶方向**层面展示因子化改变反向关联；本文是**次主阶、会衰减**的效应。

总体定位：workshop 水平的机制引理。详见 `review/03-assessment.md` §5。

## 关键文件

- `QK-Reverse-Coupling-Sources/QK-Reverse-Coupling-EN.tex`：最便于阅读的报告源（中文版内容一致）。
- `QK-Reverse-Coupling-Sources/checks/`：作者的核验脚本（`check_design.py`、`check_blocks.py`、`extra_checks.py`、`trajectory.py`）。
- `review/02-claims-register.md`：声明登记表（C#/X#），记录状态与证据。
- `review/checks-indep/indep_flows.py`：审阅者从公式独立重写的实现。用法 `python -I indep_flows.py <experiment>`。
- `review/checks-indep/pilot/`：恢复的试点脚本（逐字，见 PROVENANCE.md）与 Q9 检验 `q9_pilot_check.py`（`python -I q9_pilot_check.py {repro|corr|interv|extra|shared}`，每部分不到 1 分钟），以及 Q22 的 GD 对照 `q22_gd.py`（`flow H k...`、`diag H k`、`gd`）。
- `review/checks-indep/adam_probe.py`（优化器与初值探针，`python -I adam_probe.py OPT LR SIGMA [--rotate]`）、`probe_table.py`、`wishart_check.py`、`static_nuclear.py`：见 `review/04-verification.md` §3.4 与 03 §3.3。稠密数据的随机初值运行每个配置约 4–10 分钟，适合放到后台并行。

## 工作约定

- **多 agent 协作**：分支、编号段、进度文件、合并标准和 agent-cache 用法见 @AGENTS.md。
- 与用户交流和撰写文档**使用中文**；数学记号沿用报告记号（见 `review/01-background.md` §5 的记号表与命名冲突提示）。
- 作者的 `trajectory.py` 会**覆盖** `checks/*.csv`，一定要在副本上运行（例如复制到临时目录）。
- Python 环境：3.12，依赖固定为 `checks/requirements.txt`（numpy 2.3.5、scipy 1.17.0、sympy 1.14.0）。系统自带的 `python3` 是 3.9 且没有 numpy，请用 `uv venv -p ~/.local/bin/python3.12` 建 venv。
- 编号约定：C# 为报告声明，X# 为审阅扩展，D# 为缺陷，Q# 为开放问题。编号固定不变。本会话在 `agent/mac-claude` 分支上新增编号用 101–199 段。
- 新结论要先有证据（脚本 + 输出写进 `review/checks-indep/out/`）。在 agent 分支上，结论和准备改动的登记条目写进 `review/agents/mac-claude.md`；登记表和 `review/README.md` 的更新日志等合并到 main 时再改。
- 外部检索时不要用报告标题或独特措辞（未发表工作），只用通用技术术语。
