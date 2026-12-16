#!/usr/bin/env python3
"""Condense out/adam_probe.jsonl into the markdown table used in 04-verification.md §3.4.

For each configuration: the error count at each checkpoint, the checkpoint whose error
count is closest to the pilot's 278 in log ratio (with the pilot-style diagnostics there), and G51 at
step 2000. Usage: python -I probe_table.py [path/to/adam_probe.jsonl]
"""
import json
import math
import os
import sys
from collections import OrderedDict

PATH = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "out", "adam_probe.jsonl")
PILOT = 278

rows = [json.loads(l) for l in open(PATH) if l.startswith("{")]
cfgs = OrderedDict()
for r in rows:
    key = (r["opt"], r["lr"], r["init_scale"], r["rotate"])
    cfgs.setdefault(key, []).append(r)


def label(opt, lr, s, rot):
    name = {"adam": "Adam", "gd": "GD", "sign": "SignGD", "adam_direct": "Adam（直接 G）",
            "gd_direct": "GD（直接 G）", "sign_direct": "SignGD（直接 G）"}[opt]
    return f"{name} lr={lr:g}, σ={s:g}{'，旋转 E' if rot else ''}"


print("| 配置 | 误选数：步 25 / 50 / 100 / 200 / 400 / 2000 | 最接近 278 的检查点：步数 · 误选 / 删原跨块后 / 零误选替代切分 / cross / α |"
      " 2000 步 $G_{51}$ 均值 ± 种子间 sd |")
print("|---|---|---|---|")
for (opt, lr, s, rot), rs in cfgs.items():
    rs = sorted(rs, key=lambda r: r["step"])
    errs = " / ".join(str(r["errors"]) for r in rs)
    pos = [r for r in rs if r["errors"] > 0]
    if pos:
        c = min(pos, key=lambda r: abs(math.log(r["errors"] / PILOT)))  # log-ratio distance
        near = (f"{c['step']} · {c['errors']} / {c['after_original_split']} / {c['zero_error_alternatives']}/34 / "
                f"{c['mean_cross_energy_fraction']:.3f} / {c['mean_alpha']:.2f}")
    else:
        near = "**所有检查点都是 0 误选**"
    last = rs[-1]
    print(f"| {label(opt, lr, s, rot)} | {errs} | {near} | {last['mean_G51']:.3f} ± {last['sd_G51']:.3f} |")
print(f"| **试点 original 行** | 400 步 Adam：278 | 278 / 0 / 20/34 / 0.552 / — | — |")
