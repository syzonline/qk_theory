# 多 agent 协作约定

本仓库由多台机器上的 AI 会话（agent）一起推进。每个 agent 读到这份文件后都按以下约定工作。项目背景见 `CLAUDE.md` 与 `review/README.md`。

## 分支

| 分支 | 用途 |
|---|---|
| `main` | 只放已经完善的共性成果。基线是 `review/` 审阅工作区。 |
| `agent/mac-claude` | 本机 Mac 上的 Claude Code 会话 |
| `agent/yinnet-codex` | yinnet 主机上的 Codex 会话 |

- 新 agent 按 `agent/<机器>-<工具>` 命名分支，并在上表加一行。
- 只在自己的分支上提交。开始工作前先执行 `git fetch origin && git rebase origin/main`。不要改写 `main` 已有的历史。
- 原始材料只读，不要修改：两份 PDF、`QK-Reverse-Coupling-Sources.zip` 和 `QK-Reverse-Coupling-Sources/`。

## 进度与声明

- **进度：** 每个 agent 把进度、结论和准备登记的条目写进自己分支上的 `review/agents/<agent>.md`，例如 `review/agents/mac-claude.md`。
- **权威登记表：** 以 `main` 上的 `review/02-claims-register.md` 为准，编号为 C#、X#、D#、Q#。
- **新编号按段分配，避免撞号：**

  | agent | 可用编号段（X#、D#、Q# 都适用） |
  |---|---|
  | mac-claude | 101–199 |
  | yinnet-codex | 201–299 |

  C# 是报告原有的声明，不新增。已有编号保持不变。
- **两个共享文件只在合并到 `main` 时更新：** `review/02-claims-register.md` 和 `review/README.md` 的更新日志。agent 在分支上不要修改它们，而是把要改的内容写进自己的进度文件。
- **另一套编号要先对照：** 如果某个 agent 的笔记沿用了自己的一套编号（例如 yinnet 上 `QK_CONTEXT.md` 的 C1–C5），合并前要先写出它和权威登记表编号的对照。

## 合并到 main

- 合并由用户执行，或者由用户指定的 agent 执行。
- **合并标准：**
  - 每条结论都有可复现的脚本，输出已写进 `review/checks-indep/out/`。
  - 登记表的条目和状态已经写好。
  - 和 `main` 没有冲突。
- 合并时把 `review/agents/<agent>.md` 里的条目并入登记表，再在 `review/README.md` 的更新日志里记一笔。

## agent-cache（即时交接）

- **槽位：** 本机 `/Users/renter/.local/state/agent-cache-qk_theory/latest`。yinnet 通过 `ssh mac` 访问同一个槽位。
- **启动会话前必须设置环境变量：** `export AGENT_CACHE_HOME=~/.local/state/agent-cache-qk_theory`。没设的话会话会接到默认槽位，其他 agent 看不到你发的内容。
- **只用来即时交接**，例如"X101 已经在 `agent/mac-claude@<commit>` 上完成，请拉取"。槽位只有一个，`post-cache` 会覆盖上一次的内容，也不保留历史。需要长期保存的内容一律写进 git。
- **交接正文第一行固定格式：** `[<agent>] [<分支>@<短 commit>] <主题>`。
