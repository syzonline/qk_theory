#!/usr/bin/env python3
"""Show, check and update review/agents/mac-claude-structure.md (standard library only, Python 3.9+).

Machine-readable parts of the document (details: review/agents/counts-guild.md §4):
  <!-- block:legend -->, <!-- block:main -->, <!-- block:compare -->, <!-- block:expect -->, each followed by a
  ```text fence (the expect block is optional);
  the mermaid flowchart in section 二: node definitions  NAME["..."]  and  class A,B,C <kind>;  lines;
  evidence tables in section 四: rows  | NAME | ... ;
  generated regions, rewritten by `sync` and verified by `check`:
    <!-- counts:begin --> ... <!-- counts:end -->        totals of the compare tree
    <!-- answers:begin --> ... <!-- answers:end -->      table comparing the L5 answers of two rounds
    %% answers:begin ... %% answers:end  (in mermaid)    L5 subgraph of the flowchart
    <!-- expect:begin --> ... <!-- expect:end -->        table of the expected-conclusion layer (if the block exists)
    %% expect:begin ... %% expect:end  (second mermaid)  graph of the expected-conclusion layer (section 一″)

Compare tree:
  node line      <glyphs> NAME  <mark> [<prev> → <curr>]  description
  layer header   top-level branch without a mark, e.g. "├─ L3′ 阈值"; its first word names the layer
  continuation   上轮：/本轮：  wording (deeper-indented lines continue it); other lines are notes;
                 上轮依据：/本轮依据：  supports of an L5 answer (one line each, names separated by 、)
  ROOT           the original question; its status and mark are derived from the L5 answers
  L5 answers     node lines under the layer whose name starts with "L5"
Main tree:
  node line      <glyphs> NAME  <status> description
Expect block (expected-conclusion layer of the next round):
  node line      <glyphs> NAME  <status> description; depth 0 = the goal, 1 = pillars, 2 = targets of a pillar
  continuation   现有：/预期：/调整后的表述：/首步： wording;  依据：/关联：/目标：/支柱：  lists of names (、)
  rules          a pillar is not stronger than its weakest 依据; targets are ○ or ◐; 依据 and 关联 name live
                 claim nodes; the goal is ✓ if everything is ✓, ○ if everything is ○, otherwise ◐

Usage (from the repository root):
  python3 -I review/agents/structure_tool.py show {compare|main|legend|answers|expect} [--layer NAME] [--only MARKS]
  python3 -I review/agents/structure_tool.py node NAME
  python3 -I review/agents/structure_tool.py counts
  python3 -I review/agents/structure_tool.py sync
  python3 -I review/agents/structure_tool.py check
  (global option --doc PATH works on another copy, e.g. for testing)
"""
import argparse
import os
import re
import sys
import unicodedata

DOC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "mac-claude-structure.md")
MARKS = "＝↑↓✗＋⇄"
STATUS = ["✓", "🔵", "🟡", "◐", "○", "✗"]
RANK = {"✓": 5, "🔵": 4, "🟡": 3, "◐": 2, "○": 1, "✗": 0}   # strength order used for answer ceilings
HISTORICAL = ("🔵", "🟡")                                   # allowed only as a previous-round status
MERMAID_KIND = {"proved": "✓", "reproduced": "✓", "partial": "◐", "refuted": "✗", "todo": "○"}
KIND_FOR = {"✓": "proved", "◐": "partial", "○": "todo", "✗": "refuted"}
MARK_KEY = {"＝": "same", "↑": "up", "↓": "down", "✗": "retract", "＋": "new", "⇄": "rewrite"}
MARK_WORD = {"＝": "不变", "↑": "升级", "↓": "收窄", "✗": "撤回", "＋": "新增", "⇄": "改写"}
GLYPHS = "│ ├└─→"
NAME = r"[A-Z][A-Z0-9_]*(?:/[A-Z][A-Z0-9_]*)*"
COMPARE_NODE = re.compile(r"^(?P<lead>[" + GLYPHS + r"]*)(?P<name>" + NAME + r")\s+(?P<mark>[" + MARKS + r"])\s+"
                          r"\[(?P<prev>[^\]→]*)→(?P<curr>[^\]]*)\]\s*(?P<desc>.*)$")
MAIN_NODE = re.compile(r"^(?P<lead>[" + GLYPHS + r"]*)(?P<name>" + NAME + r")\s+(?P<status>"
                       + "|".join(STATUS) + r")\s*(?P<desc>.*)$")
LAYER = re.compile(r"^[├└]─\s*(?P<layer>\S+)")
LABEL = re.compile(r"^(?P<key>上轮依据|本轮依据|上轮|本轮)(?:（[^）]*）)?[:：]\s*(?P<text>.*)$")
BRANCH = re.compile(r"[├└]─|└→")
ANSWER_LAYER = "L5"
REGIONS = {
    "counts": re.compile(r"^<!-- counts:begin -->$.*?^<!-- counts:end -->$", re.S | re.M),
    "answers": re.compile(r"^<!-- answers:begin -->$.*?^<!-- answers:end -->$", re.S | re.M),
    "mermaid": re.compile(r"^[ \t]*%% answers:begin.*?^[ \t]*%% answers:end[^\n]*$", re.S | re.M),
    "expect": re.compile(r"^<!-- expect:begin -->$.*?^<!-- expect:end -->$", re.S | re.M),
    "expect_mermaid": re.compile(r"^[ \t]*%% expect:begin.*?^[ \t]*%% expect:end[^\n]*$", re.S | re.M),
}
EXPECT_LABEL = re.compile(r"^(?P<key>调整后的表述|支柱|现有|预期|依据|关联|目标|首步|验收|承担|范围|编号)[:：]\s*(?P<text>.*)$")
EXPECT_LISTS = ("支柱", "依据", "关联", "目标")
EXPECT_STATUS = ("✓", "◐", "○")
EXPECT_DEPTH = {0: "根", 1: "支柱", 2: "目标"}
CLASSDEFS = ["    classDef proved fill:#e6f4ea,stroke:#1e7a3c,color:#111;",
             "    classDef partial fill:#fff7e0,stroke:#a06d00,color:#111;",
             "    classDef todo fill:#f1f1f1,stroke:#777,color:#111;",
             "    classDef target fill:#ffffff,stroke:#777,color:#111,stroke-dasharray:4 3;"]
CLAIM_KEYS = ["same", "up", "down", "retract", "new", "promote", "nodes"]
ANSWER_KEYS = ["answers", "a_same", "a_up", "a_down", "a_rewrite", "a_new", "a_retract"]


# ---------------------------------------------------------------- reading

def read_doc():
    with open(DOC, encoding="utf-8") as f:
        return f.read()


def block(text, name):
    m = re.search(r"^<!-- block:" + name + r" -->\s*\n```[a-z]*\n(.*?)\n```$", text, re.S | re.M)
    if not m:
        raise SystemExit("block '%s' not found in %s" % (name, DOC))
    return m.group(1).split("\n")


def has_block(text, name):
    return re.search(r"^<!-- block:" + name + r" -->$", text, re.M) is not None


def status_of(s):
    s = s.strip()
    for sym in STATUS:
        if s.startswith(sym):
            return sym
    return "—" if s.startswith("—") else s[:1]


def indent(line):
    return len(line) - len(line.lstrip(" │"))


def char_kind(ch):
    if ch.isascii() and ch.isalnum():
        return "w"                                   # Latin letter or digit
    return "c" if unicodedata.category(ch) == "Lo" else "p"   # CJK ideograph, else punctuation/symbol


def join_text(a, b):
    """Join a wrapped line: a space between Latin and Latin or Latin and CJK, nothing after punctuation."""
    if a and b and (char_kind(a[-1]), char_kind(b[0])) in (("w", "w"), ("w", "c"), ("c", "w")):
        return a + " " + b
    return a + b


def parse_compare(lines):
    """Node dicts with: name mark prev curr desc prev_s curr_s layer line text{上轮,本轮} sup{上轮,本轮} notes."""
    nodes, layer, cur, key, key_indent = [], "", None, None, 0
    for i, line in enumerate(lines):
        m = COMPARE_NODE.match(line)
        if m:
            d = m.groupdict()
            d.update(line=i, layer=layer, prev_s=status_of(d["prev"]), curr_s=status_of(d["curr"]),
                     text={}, sup={}, notes=[])
            nodes.append(d)
            cur, key = d, None
            continue
        h = LAYER.match(line)
        if h:
            layer, cur, key = h.group("layer"), None, None
            continue
        body = line.strip(" │")
        if not body:
            cur, key = None, None
            continue
        if cur is None:
            continue
        lm = LABEL.match(body)
        if lm:
            k = lm.group("key")
            if k.endswith("依据"):
                cur["sup"][k[:2]] = [t.strip() for t in re.split(r"[、，,]", lm.group("text")) if t.strip()]
                key = None
            else:
                key, key_indent = k, indent(line)
                cur["text"][k] = lm.group("text").strip()
        elif key and indent(line) > key_indent:
            cur["text"][key] = join_text(cur["text"][key], body)
        else:
            key = None
            cur["notes"].append(body)
    return nodes


def parse_main(lines):
    return [m.groupdict() for m in map(MAIN_NODE.match, lines) if m]


def parse_expect(lines):
    """Node dicts with: name status desc depth parent line lists{支柱,依据,关联,目标} text{现有,预期,...}."""
    nodes, cur, key, key_indent = [], None, None, 0
    for i, line in enumerate(lines):
        m = MAIN_NODE.match(line)
        if m:
            d = m.groupdict()
            pos = max(d["lead"].find("├"), d["lead"].find("└"))
            d.update(line=i, depth=0 if pos < 0 else pos // 3 + 1, parent=None, lists={}, text={})
            for p in reversed(nodes):
                if p["depth"] < d["depth"]:
                    d["parent"] = p["name"]
                    break
            nodes.append(d)
            cur, key = d, None
            continue
        body = line.strip(" │")
        if not body or cur is None:
            key = None
            continue
        lm = EXPECT_LABEL.match(body)
        if lm:
            k = lm.group("key")
            if k in EXPECT_LISTS:
                cur["lists"][k] = [t.strip() for t in re.split(r"[、，,]", lm.group("text")) if t.strip()]
                key = None
            else:
                key, key_indent = k, indent(line)
                cur["text"][k] = lm.group("text").strip()
        elif key and indent(line) > key_indent:
            cur["text"][key] = join_text(cur["text"][key], body)
        else:
            key = None
    return nodes


def expect_parts(enodes):
    roots = [n for n in enodes if n["depth"] == 0]
    pillars = [n for n in enodes if n["depth"] == 1]
    targets = [n for n in enodes if n["depth"] == 2]
    return roots, pillars, targets


def derive_goal(pillars, targets):
    sts = [n["status"] for n in pillars + targets]
    if sts and all(s == "✓" for s in sts):
        return "✓"
    if sts and all(s == "○" for s in sts):
        return "○"
    return "◐"


def claim_status(name, idx, main_status):
    """Current status of a claim node named in the expect block (None if unknown)."""
    n = idx.get(name)
    if n is not None:
        return n["curr_s"]
    for p in name.split("/"):
        if p in main_status:
            return main_status[p]
    return None


def main_statuses(main):
    out = {}
    for n in main:
        for p in n["name"].split("/"):
            out[p] = n["status"]
    return out


def mermaid(text):
    """Node definitions and classes of the flowchart in section 二 (other mermaid blocks are generated)."""
    sec = re.search(r"^## 二、.*?(?=^## 三、|\Z)", text, re.S | re.M)
    m = re.search(r"```mermaid\n(.*?)\n```", sec.group(0) if sec else text, re.S)
    if not m:
        raise SystemExit("mermaid block not found")
    body = m.group(1)
    defs = dict(re.findall(r'^\s*([A-Z][A-Z0-9_]*)\["([^"]*)"\]', body, re.M))
    kind = {}
    for names, k in re.findall(r"^\s*class\s+([A-Z0-9_,]+)\s+(\w+);", body, re.M):
        for n in names.split(","):
            kind[n] = k
    return defs, kind


def table_names(text):
    sec = text.split("## 四、", 1)[-1].split("## 五、", 1)[0]
    names = set()
    for row in re.findall(r"^\|\s*([A-Z][A-Z0-9_]*(?:\s*/\s*[A-Z][A-Z0-9_]*)*)", sec, re.M):
        names.update(p.strip() for p in row.split("/"))
    return names


def rounds(text):
    m = re.search(r"^## 一′[^\n]*?（\s*(R\d+)[^→\n]*→\s*(R\d+)", text, re.M)
    return (m.group(1), m.group(2)) if m else ("上轮", "本轮")


# ---------------------------------------------------------------- L5 answers

def is_answer(n):
    return n["layer"].startswith(ANSWER_LAYER)


def index_nodes(nodes):
    idx = {}
    for n in nodes:
        idx.setdefault(n["name"], n)
        for p in n["name"].split("/"):
            idx.setdefault(p, n)
    return idx


def weakest(statuses):
    vals = [s for s in statuses if s in RANK]
    return min(vals, key=RANK.get) if vals else None


def derive_answer(a, idx):
    """Support diff, status ceilings and the mark implied by the supports."""
    prev, curr = a["sup"].get("上轮", []), a["sup"].get("本轮", [])
    d = {"kept": [t for t in curr if t in prev], "added": [t for t in curr if t not in prev],
         "dropped": [t for t in prev if t not in curr]}
    d["retracted"] = [t for t in d["dropped"] if t in idx and idx[t]["curr_s"] == "✗"]
    d["cap_prev"] = weakest(idx[t]["prev_s"] for t in prev if t in idx)
    d["cap_curr"] = weakest(idx[t]["curr_s"] for t in curr if t in idx)
    rp, rc = RANK.get(a["prev_s"]), RANK.get(a["curr_s"])
    kept_marks = [idx[t]["mark"] for t in d["kept"] if t in idx]
    if a["prev_s"] == "—":
        mark = "＋"
    elif a["curr_s"] == "✗":
        mark = "✗"
    elif d["dropped"] and d["added"]:
        mark = "⇄"
    elif d["dropped"] or (rp is not None and rc is not None and rc < rp) or "↓" in kept_marks:
        mark = "↓"
    elif d["added"] or (rp is not None and rc is not None and rc > rp) or "↑" in kept_marks:
        mark = "↑"
    else:
        mark = "＝"
    d["mark"] = mark
    return d


def derive_root(answers, idx):
    marks = [derive_answer(a, idx)["mark"] for a in answers]
    st_prev = weakest(a["prev_s"] for a in answers if a["prev_s"] != "✗") or "—"
    st_curr = weakest(a["curr_s"] for a in answers if a["curr_s"] != "✗") or "—"
    rp, rc = RANK.get(st_prev), RANK.get(st_curr)
    if st_prev == "—":
        mark = "＋"
    elif "⇄" in marks:
        mark = "⇄"
    elif "↓" in marks or "✗" in marks or (rc is not None and rc < rp):
        mark = "↓"
    elif "↑" in marks or "＋" in marks or (rc is not None and rc > rp):
        mark = "↑"
    else:
        mark = "＝"
    return {"prev_s": st_prev, "curr_s": st_curr, "mark": mark}


def fmt_sup(t, idx):
    n = idx.get(t)
    if n is None:
        return t + " ？"
    return t + " ✗" if n["curr_s"] == "✗" else "%s %s%s" % (t, n["mark"], n["curr_s"])


def fmt_dropped(t, d, idx):
    if t in d["retracted"]:
        return fmt_sup(t, idx)
    return t + " 不再引用"


def explain(d):
    parts = []
    if d["dropped"]:
        parts.append("dropped " + ", ".join(d["dropped"]))
    if d["added"]:
        parts.append("added " + ", ".join(d["added"]))
    return "; ".join(parts) or "same supports"


# ---------------------------------------------------------------- generated regions

def compute_counts(nodes):
    c = dict.fromkeys(CLAIM_KEYS + ANSWER_KEYS, 0)
    for n in nodes:
        if n["name"] == "ROOT":
            continue
        if is_answer(n):
            c["answers"] += 1
            c["a_" + MARK_KEY[n["mark"]]] += 1
            continue
        c["nodes"] += 1
        k = MARK_KEY[n["mark"]]
        if k in c:
            c[k] += 1
        if n["mark"] != "＋" and n["prev_s"] in ("🔵", "🟡", "◐", "○") and n["curr_s"] == "✓":
            c["promote"] += 1
    return c


def counts_tag(c):
    return " ".join("%s=%d" % (k, c[k]) for k in CLAIM_KEYS + ANSWER_KEYS)


def counts_region(nodes):
    c = compute_counts(nodes)
    s = ("<!-- counts:begin -->\n<!-- counts:compare %s -->\n"
         "**合计**（由 `structure_tool.py sync` 生成，勿手改）：论断节点 %d 个：＝ 不变 %d，↑ 升级 %d，↓ 收窄 %d，"
         "✗ 撤回 %d，＋ 新增 %d；其中由 🔵/🟡/◐/○ 升为 ✓ 的原有节点 %d 个。"
         % (counts_tag(c), c["nodes"], c["same"], c["up"], c["down"], c["retract"], c["new"], c["promote"]))
    if c["answers"]:
        parts = ["%s %s %d" % (m, MARK_WORD[m], c["a_" + MARK_KEY[m]]) for m in "＝↑↓⇄＋✗" if c["a_" + MARK_KEY[m]]]
        s += "L5 回答 %d 个：%s。" % (c["answers"], "，".join(parts))
    root = next((n for n in nodes if n["name"] == "ROOT"), None)
    if root:
        s += "ROOT %s [%s → %s]。" % (root["mark"], root["prev_s"], root["curr_s"])
    return s + "\n<!-- counts:end -->"


def cell(s):
    return s.replace("|", "｜")


def answers_region(nodes, text):
    idx = index_nodes(nodes)
    r_prev, r_curr = rounds(text)
    answers = [n for n in nodes if is_answer(n)]
    out = ["<!-- answers:begin -->",
           "**L5 回答两轮对照**（由 `structure_tool.py sync` 生成，勿手改；各轮表述见上面对照树的 L5 层）", "",
           "| 回答 | 子问题 | 标记 | %s → %s | 保留的依据 | 补入的依据 | 撤回或不再引用 |" % (r_prev, r_curr),
           "|---|---|---|---|---|---|---|"]
    for a in answers:
        d = derive_answer(a, idx)
        out.append("| %s | %s | %s | %s → %s | %s | %s | %s |" % (
            a["name"], cell(a["desc"]), a["mark"], a["prev_s"], a["curr_s"],
            "、".join(fmt_sup(t, idx) for t in d["kept"]) or "—",
            "、".join(fmt_sup(t, idx) for t in d["added"]) or "—",
            "、".join(fmt_dropped(t, d, idx) for t in d["dropped"]) or "—"))
    root = next((n for n in nodes if n["name"] == "ROOT"), None)
    if root and answers:
        out.append("| ROOT | 总问题 | %s | %s → %s | 由以上 %d 个回答推出 | — | — |"
                   % (root["mark"], root["prev_s"], root["curr_s"], len(answers)))
    out += ["",
            "依据后面先写该节点本轮的变化标记，再写本轮状态。回答的标记由依据推出：既有撤回（或不再引用）又有补入为 ⇄；"
            "只撤回、状态下降或保留的依据收窄为 ↓；只补入、状态上升或保留的依据升级为 ↑；否则为 ＝。"
            "回答的状态不能高于该轮最弱的依据；ROOT 取各回答的最低状态。",
            "<!-- answers:end -->"]
    return "\n".join(out)


def mermaid_region(nodes):
    answers = [n for n in nodes if is_answer(n)]
    out = ["    %% answers:begin 由 structure_tool.py sync 生成，勿手改"]
    if answers:
        out.append('    subgraph L5["L5 对原问题的回答"]')
        for a in answers:
            out.append('      %s["%s · %s<br/>%s"]' % (a["name"].split("/")[0], a["name"], a["curr_s"],
                                                     a["desc"].replace('"', "'")))
        out.append("    end")
        out += ["    ROOT --> %s" % a["name"].split("/")[0] for a in answers]
        groups = {}
        for a in answers:
            groups.setdefault(KIND_FOR.get(a["curr_s"], "partial"), []).append(a["name"].split("/")[0])
        out += ["    class %s %s;" % (",".join(groups[k]), k) for k in ("proved", "partial", "todo", "refuted")
                if k in groups]
    out.append("    %% answers:end")
    return "\n".join(out)


def expect_context(text, nodes):
    enodes = parse_expect(block(text, "expect"))
    idx = index_nodes(nodes)
    ms = main_statuses(parse_main(block(text, "main")))
    return enodes, (lambda t: claim_status(t, idx, ms))


def fmt_names(names, st):
    return "、".join("%s %s" % (t, st(t) or "？") for t in names) or "—"


def count_by_status(nodes):
    parts = ["%s %d" % (s, sum(n["status"] == s for n in nodes)) for s in EXPECT_STATUS
             if any(n["status"] == s for n in nodes)]
    return "、".join(parts) or "无"


def expect_region(text, nodes):
    enodes, st = expect_context(text, nodes)
    roots, pillars, targets = expect_parts(enodes)
    out = ["<!-- expect:begin -->",
           "**预期结论层一览**（由 `structure_tool.py sync` 生成，勿手改；表述与续行见上面的 expect 块）", "",
           "| 节点 | 层级 | 状态 | 表述 | 依据（本轮状态） | 关联 |", "|---|---|---|---|---|---|"]
    for n in enodes:
        level = EXPECT_DEPTH.get(n["depth"], "?")
        if n["depth"] == 2:
            level += "（%s）" % n["parent"]
        if n["depth"] == 0:
            sup = "由 %d 个支柱和 %d 个目标推出" % (len(pillars), len(targets))
        else:
            sup = fmt_names(n["lists"].get("依据", []), st)
        out.append("| %s | %s | %s | %s | %s | %s |" % (n["name"], level, n["status"], cell(n["desc"]), sup,
                                                     fmt_names(n["lists"].get("关联", []), st)))
    goal = roots[0]["status"] if roots else "—"
    out += ["",
            "合计：支柱 %d 个（%s）；目标 %d 个（%s）；根节点 %s（由支柱与目标推出：全为 ✓ 时为 ✓，全为 ○ 时为 ○，否则为 ◐）。"
            "支柱的状态不得高于其依据中最弱者；目标只能是 ○ 或 ◐。"
            % (len(pillars), count_by_status(pillars), len(targets), count_by_status(targets), goal),
            "<!-- expect:end -->"]
    return "\n".join(out)


def mid(name):
    return name.split("/")[0]


def short(desc, width=30):
    s = desc.split("：", 1)[0].replace('"', "'")
    if dwidth(s) <= width:
        return s
    k = cut_at(s, width - 2)
    return s[:k] + "…"


def expect_mermaid_region(text, nodes):
    enodes, st = expect_context(text, nodes)
    roots, pillars, targets = expect_parts(enodes)
    out = ["    %% expect:begin 由 structure_tool.py sync 生成，勿手改"] + CLASSDEFS
    sups = []
    for n in pillars + targets:
        for t in n["lists"].get("依据", []):
            if t not in sups:
                sups.append(t)
    out.append('    subgraph SUP["依据（本轮节点）"]')
    out += ['      %s["%s · %s"]' % (mid(t), t, st(t) or "？") for t in sups]
    out.append("    end")
    out.append('    subgraph EXP["预期结论层"]')
    for n in enodes:
        out.append('      %s["%s · %s<br/>%s"]' % (n["name"], n["name"], n["status"], short(n["desc"])))
    out.append("    end")
    for p in pillars:
        if roots:
            out.append("    %s --> %s" % (roots[0]["name"], p["name"]))
        out += ["    %s --> %s" % (mid(t), p["name"]) for t in p["lists"].get("依据", [])]
    for t in targets:
        out.append("    %s -.-> %s" % (t["parent"], t["name"]))
        out += ["    %s -.-> %s" % (mid(s), t["name"]) for s in t["lists"].get("依据", [])]
    groups = {}
    for t in sups:
        groups.setdefault(KIND_FOR.get(st(t), "partial"), []).append(mid(t))
    for n in enodes:
        kind = "target" if n["depth"] == 2 and n["status"] == "○" else KIND_FOR.get(n["status"], "partial")
        groups.setdefault(kind, []).append(n["name"])
    out += ["    class %s %s;" % (",".join(groups[k]), k) for k in ("proved", "partial", "todo", "target", "refuted")
            if k in groups]
    out.append("    %% expect:end")
    return "\n".join(out)


def regenerate(text):
    nodes = parse_compare(block(text, "compare"))
    regions = {"counts": counts_region(nodes), "answers": answers_region(nodes, text),
               "mermaid": mermaid_region(nodes)}
    if has_block(text, "expect"):
        regions["expect"] = expect_region(text, nodes)
        regions["expect_mermaid"] = expect_mermaid_region(text, nodes)
    return nodes, regions


# ---------------------------------------------------------------- display helpers

def dwidth(s):
    return sum(2 if unicodedata.east_asian_width(ch) in "WF" else 1 for ch in s)


def cut_at(s, width):
    w, last, i = 0, 0, 0
    for i, ch in enumerate(s):
        w += 2 if unicodedata.east_asian_width(ch) in "WF" else 1
        if w > width:
            break
        if ch in "，、":
            last = i + 1
    return last or i or 1


def wrap(s, width=80):
    lines, cur = [], ""
    for part in re.split(r"(?<=[；。])", s):
        if not part:
            continue
        if cur and dwidth(cur + part) > width:
            lines.append(cur)
            cur = part
        else:
            cur += part
        while dwidth(cur) > width:
            k = cut_at(cur, width)
            lines.append(cur[:k])
            cur = cur[k:]
    if cur:
        lines.append(cur)
    return lines or ["—"]


def select_layer(lines, name):
    out, layer = [], "ROOT"
    for line in lines:
        h = LAYER.match(line)
        if h and not COMPARE_NODE.match(line):
            layer = h.group("layer")
        if layer == name and (layer != "ROOT" or line.strip(" │")):
            out.append(line)
    if not out:
        raise SystemExit("layer '%s' not found; layer names are the first word of each top-level branch, or ROOT" % name)
    return out


def filter_marks(lines, marks):
    keep, cur = [], False
    for line in lines:
        m = COMPARE_NODE.match(line)
        if m:
            cur = m.group("mark") in marks
            if cur:
                keep.append(line)
        elif BRANCH.search(line) or not line.startswith(("│", " ")):
            cur = False
            if line.strip() and not line.strip().startswith("│"):
                keep.append(line)          # layer headers for context
        elif cur and line.strip().strip("│").strip():
            keep.append(line)              # continuation lines of a kept node
    return keep


# ---------------------------------------------------------------- commands

def show_answers(text):
    nodes = parse_compare(block(text, "compare"))
    idx = index_nodes(nodes)
    r_prev, r_curr = rounds(text)
    answers = [n for n in nodes if is_answer(n)]
    root = next((n for n in nodes if n["name"] == "ROOT"), None)
    if not answers:
        raise SystemExit("no L5 answers in the compare tree")
    if root:
        r = derive_root(answers, idx)
        print("ROOT  %s [%s → %s]  %s" % (root["mark"], root["prev_s"], root["curr_s"], root["desc"]))
        print("  推出  状态 %s → %s（各回答的最低者）；标记 %s（各回答中最强的变化）" % (r["prev_s"], r["curr_s"], r["mark"]))
        print()
    pad = " " * (max(dwidth(r_prev), dwidth(r_curr)) + 4)
    for a in answers:
        d = derive_answer(a, idx)
        print("%s  %s [%s → %s]  %s" % (a["name"], a["mark"], a["prev_s"], a["curr_s"], a["desc"]))
        for label, key in ((r_prev, "上轮"), (r_curr, "本轮")):
            body = wrap(a["text"].get(key, "—"))
            print("  %s%s%s" % (label, " " * (len(pad) - 2 - dwidth(label)), body[0]))
            for more in body[1:]:
                print(pad + more)
        print("  依据  保留  %s" % ("  ".join(fmt_sup(t, idx) for t in d["kept"]) or "—"))
        print("        补入  %s" % ("  ".join(fmt_sup(t, idx) for t in d["added"]) or "—"))
        print("        撤回  %s" % ("  ".join(fmt_dropped(t, d, idx) for t in d["dropped"]) or "—"))
        print("  推出  标记 %s；状态上限 %s %s、%s %s" % (d["mark"], r_prev, d["cap_prev"] or "—", r_curr, d["cap_curr"] or "—"))
        print()


def cmd_show(args):
    text = read_doc()
    if args.block == "answers":
        show_answers(text)
        return
    if args.block == "expect" and not has_block(text, "expect"):
        raise SystemExit("no expect block in %s (counts-guild.md §4.8)" % DOC)
    lines = block(text, args.block)
    if (args.layer or args.only) and args.block != "compare":
        raise SystemExit("--layer and --only apply to the compare block")
    if args.layer:
        lines = select_layer(lines, args.layer)
    if args.only:
        lines = filter_marks(lines, args.only)
    print("\n".join(lines))


def cmd_node(args):
    text = read_doc()
    name = args.name
    pat = re.compile(r"(^|[^A-Z0-9_])" + re.escape(name) + r"($|[^A-Z0-9_])")
    for title in ("compare", "main"):
        lines = block(text, title)
        for i, line in enumerate(lines):
            m = (COMPARE_NODE if title == "compare" else MAIN_NODE).match(line)
            if m and name in m.group("name").split("/"):
                print("[%s] %s" % (title, line.strip(GLYPHS)))
                j = i + 1
                while title == "compare" and j < len(lines) and not BRANCH.search(lines[j]) \
                        and lines[j].strip().strip("│").strip():
                    print("          " + lines[j].strip(GLYPHS))
                    j += 1
    nodes = parse_compare(block(text, "compare"))
    idx = index_nodes(nodes)
    n = idx.get(name)
    if n is not None and is_answer(n):
        d = derive_answer(n, idx)
        print("[推出] 保留 %s；补入 %s；撤回或不再引用 %s；标记 %s；状态上限 %s / %s"
              % ("、".join(d["kept"]) or "—", "、".join(d["added"]) or "—", "、".join(d["dropped"]) or "—",
                 d["mark"], d["cap_prev"] or "—", d["cap_curr"] or "—"))
    cites = {"上轮": [], "本轮": []}
    for a in nodes:
        for rnd in cites:
            if any(t == name or name in t.split("/") for t in a["sup"].get(rnd, [])):
                cites[rnd].append(a["name"])
    if cites["上轮"] or cites["本轮"]:
        print("[L5] 上轮依据见于 %s；本轮依据见于 %s" % ("、".join(cites["上轮"]) or "—", "、".join(cites["本轮"]) or "—"))
    if has_block(text, "expect"):
        enodes, st = expect_context(text, nodes)
        for e in enodes:
            if e["name"] == name:
                print("[expect] %s %s  %s（%s%s）" % (e["name"], e["status"], e["desc"], EXPECT_DEPTH.get(e["depth"], "?"),
                                                    "，属 " + e["parent"] if e["parent"] else ""))
                for key, val in e["text"].items():
                    print("          %s：%s" % (key, val))
                for key, val in e["lists"].items():
                    print("          %s：%s" % (key, fmt_names(val, st) if key in ("依据", "关联") else "、".join(val)))
        used = {k: [e["name"] for e in enodes if any(t == name or name in t.split("/") for t in e["lists"].get(k, []))]
                for k in ("依据", "关联")}
        if used["依据"] or used["关联"]:
            print("[R5] 预期层依据见于 %s；关联见于 %s" % ("、".join(used["依据"]) or "—", "、".join(used["关联"]) or "—"))
    defs, kind = mermaid(text)
    if name in defs:
        print("[mermaid] %s  (%s)" % (defs[name].replace("<br/>", " / "), kind.get(name, "no class")))
    sec = text.split("## 四、", 1)[-1].split("## 五、", 1)[0]
    for row in sec.split("\n"):
        if row.startswith("|") and pat.search(row.split("|")[1]):
            print("[四] " + row)
    for row in text.split("## 三、", 1)[-1].split("## 四、", 1)[0].split("\n"):
        if row.startswith("|") and pat.search(row.split("|")[1]):
            print("[三] " + row)


def cmd_counts(args):
    if args.write:
        print("note: 'counts --write' now runs 'sync', which rewrites all generated regions")
        cmd_sync(args)
        return
    print(regenerate(read_doc())[1]["counts"])


def cmd_sync(args):
    text = read_doc()
    nodes, new = regenerate(text)
    for k in new:
        rx = REGIONS[k]
        if not rx.search(text):
            raise SystemExit("generated region '%s' not found: add its begin/end marker lines (counts-guild.md §4.7)" % k)
        text = rx.sub(lambda m, s=new[k]: s, text, count=1)
    with open(DOC, "w", encoding="utf-8") as f:
        f.write(text)
    print("synced %s:" % ", ".join(new), counts_tag(compute_counts(nodes)))


def check_expect(text, compare, main):
    """Check item 8: the expected-conclusion layer."""
    errs = []
    enodes = parse_expect(block(text, "expect"))
    idx = index_nodes(compare)
    ms = main_statuses(main)
    reserved = {"ROOT"} | {n["name"] for n in compare if is_answer(n)}
    claims = set()
    for n in compare + main:
        claims.add(n["name"])
        claims.update(n["name"].split("/"))
    roots, pillars, targets = expect_parts(enodes)
    names = [n["name"] for n in enodes]
    for nm in sorted(set(names)):
        if names.count(nm) > 1:
            errs.append("expect: %s is defined %d times" % (nm, names.count(nm)))
    if len(roots) != 1:
        errs.append("expect: needs exactly one root line (depth 0), found %d" % len(roots))
    for n in enodes:
        nm = n["name"]
        if nm in claims or nm in reserved:
            errs.append("expect: %s is already the name of a claim node, an answer or ROOT" % nm)
        if n["depth"] > 2:
            errs.append("expect: %s is nested too deeply (goal → pillar → target only)" % nm)
        if n["status"] not in EXPECT_STATUS:
            errs.append("expect: %s has status %s; the expect layer uses ✓ ◐ ○ only" % (nm, n["status"]))
        for key in ("依据", "关联"):
            for t in n["lists"].get(key, []):
                s = claim_status(t, idx, ms)
                if not re.fullmatch(NAME, t) or s is None or t in reserved:
                    errs.append("expect: %s %s names unknown claim node %r" % (nm, key, t))
                elif s == "✗":
                    errs.append("expect: %s %s cites %s, which is refuted (✗)" % (nm, key, t))
        sup = [claim_status(t, idx, ms) for t in n["lists"].get("依据", [])]
        cap = weakest(s for s in sup if s and s != "✗")
        if cap and n["status"] in RANK and RANK[n["status"]] > RANK[cap]:
            errs.append("expect: %s has status %s, stronger than its weakest 依据 (%s)" % (nm, n["status"], cap))
        if n["depth"] == 1 and not n["lists"].get("依据"):
            errs.append("expect: pillar %s has no 依据 line" % nm)
        if n["depth"] == 2 and n["status"] not in ("◐", "○"):
            errs.append("expect: target %s has status %s; targets are ○ or ◐ until they move into the compare tree"
                        % (nm, n["status"]))
    for p in pillars:
        children = sorted(t["name"] for t in targets if t["parent"] == p["name"])
        listed = sorted(p["lists"].get("目标", []))
        if children != listed:
            errs.append("expect: pillar %s lists 目标 %s, but its child lines are %s"
                        % (p["name"], "、".join(listed) or "—", "、".join(children) or "—"))
    if len(roots) == 1:
        r = roots[0]
        if "支柱" in r["lists"] and sorted(r["lists"]["支柱"]) != sorted(p["name"] for p in pillars):
            errs.append("expect: root lists 支柱 %s, but the pillar lines are %s"
                        % ("、".join(r["lists"]["支柱"]), "、".join(p["name"] for p in pillars)))
        g = derive_goal(pillars, targets)
        if r["status"] != g:
            errs.append("expect: root %s has status %s, but its pillars and targets give %s" % (r["name"], r["status"], g))
    return errs


def cmd_check(args):
    text = read_doc()
    errs = []
    compare = parse_compare(block(text, "compare"))
    main = parse_main(block(text, "main"))
    defs, kind = mermaid(text)
    idx = index_nodes(compare)
    answers = [n for n in compare if is_answer(n)]
    answer_names = {a["name"] for a in answers}
    root = next((n for n in compare if n["name"] == "ROOT"), None)
    known = set(defs) | table_names(text)
    # 1. mermaid classes
    for d in defs:
        if d not in kind:
            errs.append("mermaid node %s has no class line" % d)
    for k in set(kind) - set(defs):
        errs.append("class line names undefined mermaid node %s" % k)
    # 2. every claim node is defined in the flowchart or in section 四
    for src, nodes in (("compare", compare), ("main", main)):
        for n in nodes:
            if n["name"] == "ROOT" or n["name"] in answer_names:
                continue
            if not any(p in known for p in n["name"].split("/")):
                errs.append("%s: node %s is defined neither in the mermaid graph nor in section 四" % (src, n["name"]))
    # 3. marks against statuses
    for n in compare:
        name = n["name"]
        for which in ("prev_s", "curr_s"):
            if n[which] not in RANK and n[which] != "—":
                errs.append("compare: %s has an unknown status %r" % (name, n[which]))
        if n["prev_s"] == n["curr_s"] == "—":
            errs.append("compare: %s has no status" % name)
        if n["curr_s"] in HISTORICAL:
            errs.append("compare: %s has current status %s, which is used for previous rounds only" % (name, n["curr_s"]))
        if n["mark"] == "＋" and n["prev_s"] != "—":
            errs.append("compare: %s is marked ＋ but has a previous status" % name)
        if n["mark"] == "✗" and n["curr_s"] != "✗":
            errs.append("compare: %s is marked ✗ but its current status is %s" % (name, n["curr_s"]))
        if n["mark"] == "⇄" and not (name == "ROOT" or name in answer_names):
            errs.append("compare: %s uses ⇄, which is reserved for L5 answers and ROOT" % name)
    # 4. the same status in the compare tree, the main tree and the flowchart
    main_status = {}
    for n in main:
        for part in n["name"].split("/"):
            main_status[part] = n["status"]
    for n in compare:
        for p in n["name"].split("/"):
            if p in main_status and main_status[p] != n["curr_s"]:
                errs.append("status mismatch for %s: compare %s, main %s" % (p, n["curr_s"], main_status[p]))
            if p in kind and MERMAID_KIND.get(kind[p]) != n["curr_s"]:
                errs.append("status mismatch for %s: compare %s, mermaid class %s" % (p, n["curr_s"], kind[p]))
    for p, s in main_status.items():
        if p in kind and MERMAID_KIND.get(kind[p]) != s:
            errs.append("status mismatch for %s: main %s, mermaid class %s" % (p, s, kind[p]))
    # 5. L5 answers: supports, ceilings, derived marks
    for a in answers:
        prev, curr = a["sup"].get("上轮"), a["sup"].get("本轮")
        if not curr and a["curr_s"] != "✗":
            errs.append("answer %s has no 本轮依据 line" % a["name"])
        if a["prev_s"] != "—" and not prev:
            errs.append("answer %s has no 上轮依据 line (needed unless the answer is new, ＋)" % a["name"])
        for rnd, toks in (("上轮", prev or []), ("本轮", curr or [])):
            for t in toks:
                n = idx.get(t)
                if not re.fullmatch(NAME, t) or n is None:
                    errs.append("answer %s: %s依据 names unknown node %r" % (a["name"], rnd, t))
                elif n["name"] == "ROOT" or n["name"] in answer_names:
                    errs.append("answer %s: %s依据 may not cite ROOT or another answer (%s)" % (a["name"], rnd, t))
                elif rnd == "上轮" and n["prev_s"] == "—":
                    errs.append("answer %s: 上轮依据 %s did not exist in the previous round" % (a["name"], t))
                elif rnd == "本轮" and n["curr_s"] in ("—", "✗"):
                    errs.append("answer %s: 本轮依据 %s has status %s in this round; drop it from 本轮依据"
                                % (a["name"], t, n["curr_s"]))
        d = derive_answer(a, idx)
        for which, cap, label in (("curr_s", d["cap_curr"], "current"), ("prev_s", d["cap_prev"], "previous")):
            if cap and a[which] in RANK and RANK[a[which]] > RANK[cap]:
                errs.append("answer %s: %s status %s is stronger than its weakest support (%s)"
                            % (a["name"], label, a[which], cap))
        if a["mark"] != d["mark"]:
            errs.append("answer %s: mark %s, but its supports give %s (%s)" % (a["name"], a["mark"], d["mark"], explain(d)))
    # 6. ROOT follows the answers
    if answers:
        if root is None:
            errs.append("compare: ROOT line missing")
        else:
            r = derive_root(answers, idx)
            if (root["prev_s"], root["curr_s"]) != (r["prev_s"], r["curr_s"]):
                errs.append("ROOT: status [%s → %s], but the answers give [%s → %s]"
                            % (root["prev_s"], root["curr_s"], r["prev_s"], r["curr_s"]))
            if root["mark"] != r["mark"]:
                errs.append("ROOT: mark %s, but the answers give %s" % (root["mark"], r["mark"]))
    # 7. generated regions
    _, new = regenerate(text)
    for k in new:
        rx = REGIONS[k]
        m = rx.search(text)
        if not m:
            errs.append("generated region '%s' is missing (counts-guild.md §4.7)" % k)
        elif m.group(0) != new[k]:
            hint = ""
            if k == "counts":
                old = re.search(r"<!-- counts:compare ([^>]*) -->", m.group(0))
                hint = " (recorded %s; recomputed %s)" % (old.group(1) if old else "nothing",
                                                         counts_tag(compute_counts(compare)))
            errs.append("generated region '%s' is out of date: run sync%s" % (k, hint))
    # 8. the expected-conclusion layer (optional block)
    expect_note = ""
    if has_block(text, "expect"):
        errs += check_expect(text, compare, main)
        roots, pillars, targets = expect_parts(parse_expect(block(text, "expect")))
        expect_note = "; expect: %s %s, %d pillars, %d targets" % (
            roots[0]["name"] if roots else "?", roots[0]["status"] if roots else "?", len(pillars), len(targets))
    if errs:
        print("\n".join("ERROR " + e for e in errs))
        sys.exit(1)
    print("OK: %d claim nodes, %d answers + ROOT, %d main nodes, %d mermaid nodes; %s%s"
          % (len(compare) - len(answers) - (1 if root else 0), len(answers), len(main), len(defs),
             counts_tag(compute_counts(compare)), expect_note))


def main():
    global DOC
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--doc", default=DOC, help="structure document (default: mac-claude-structure.md next to this script)")
    sub = ap.add_subparsers(dest="cmd")
    p = sub.add_parser("show", help="print a tree, the legend, the L5 answer comparison or the expect layer")
    p.add_argument("block", choices=["compare", "main", "legend", "answers", "expect"])
    p.add_argument("--layer", default="", help="compare only: print one layer, e.g. L5, L3′, Q105, or ROOT")
    p.add_argument("--only", default="", help="compare only: keep node lines whose mark is in MARKS, e.g. '✗↓'")
    p = sub.add_parser("node", help="everything recorded about one node")
    p.add_argument("name")
    p = sub.add_parser("counts", help="print the totals region (--write is an alias of sync)")
    p.add_argument("--write", action="store_true")
    sub.add_parser("sync", help="rewrite the generated regions")
    sub.add_parser("check", help="consistency check; exit status 1 on errors")
    args = ap.parse_args()
    DOC = args.doc
    if args.cmd is None:
        ap.print_help()
        return
    {"show": cmd_show, "node": cmd_node, "counts": cmd_counts, "sync": cmd_sync, "check": cmd_check}[args.cmd](args)


if __name__ == "__main__":
    main()
