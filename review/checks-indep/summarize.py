#!/usr/bin/env python3
"""Print compact tables from out/*.jsonl (produced by indep_flows.py).

Usage:  python -I summarize.py [OUT_DIR]      (default: ./out next to this file)
"""
import json
import os
import sys

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")


def load(name):
    path = os.path.join(OUT, name + ".jsonl")
    if not os.path.exists(path):
        return []
    return [json.loads(l) for l in open(path) if l.startswith("{") and '"done"' not in l]


def section(title):
    print("\n=== " + title + " ===")


section("table1: paper design, gamma=0.2, canonical init (compare Table 1, p.13)")
for r in load("table1"):
    print(f"{r['mode']:6s} alpha={r['alpha']:6.1f}  a(G15-l)={r['scaled_fwd']: .6f}  aG51={r['scaled_rev']: .6f}  pred={r['pred']:.6f}")

section("controls (joint): converge to pred at O(1/alpha)")
for r in load("controls"):
    print(f"{r['design']:8s} g={r['gamma']: .2f} alpha={r['alpha']:5.1f}  aG51={r['scaled_rev']: .6f}  pred={r['pred']: .6f}")

section("early expansion (12): ratios -> 1 as alpha -> 0")
for r in load("early"):
    print(f"{r['mode']:6s} alpha={r['a']:.4f}  G51/(-g a^2/480)={r['ratio_rev']:.5f}  G15/(g a^3/10800)={r['ratio_fwd']:.5f}")

section("sign change of G51 (paper: joint 3.149, direct 4.032)")
for r in load("signchange"):
    print(f"{r['mode']:6s} crossings={r['crossings']}")

section("perturbed / random initializations (joint, pred 4l/5=0.324372)")
for r in load("perturb"):
    if r["alpha"] in (40.0, 80.0):
        print(f"{r['init']:36s} alpha={r['alpha']:5.1f}  aG51={r['scaled_rev']:.5f}  b={r['b']: .4f}")
for r in load("perturb_long"):
    print(f"random H={r['H']:<3d} seed={r['seed']}  alpha={r['alpha']:6.1f}  aG51={r['scaled_rev']:.6f}  (aG51-pred)*alpha={r['c_est']:.4f}")

section("equal groups of n bits (hardtilt): joint aG51 -> n/(n+1) * lambda ?")
for r in load("general_n"):
    if r["mode"] == "joint" and (r["n"] > 3 or not r["grouped"]):
        print(f"n={r['n']} alpha={r['alpha']:6.1f}  aG51={r['scaled_rev']:.6f}  pred={r['pred']:.6f}  ratio={r['scaled_rev']/r['pred']:.5f}")

section("unequal groups (exploratory): imbalance b and per-group diagonal")
for r in load("unequal_long"):
    print(f"({r['nA']},{r['nB']}) {r['mode']:6s} alpha={r['alpha']:6.1f}  b={r['b']: .4f}  diagA={r['mean_diag_A']:8.2f}  diagB={r['mean_diag_B']:8.2f}  aG51={r['scaled_rev']: .4f}  a(G15-l)={r['scaled_fwd']: .4f}")
for r in load("unequal"):
    if r["mode"] == "joint" and r["alpha"] == 80.0:
        print(f"({r['nA']},{r['nB']}) joint {r['init']:30s} alpha=80  aG51={r['scaled_rev']: .4f}  b={r['b']: .4f}")

section("physical time t (canonical init, paper design)")
for r in load("physical"):
    print(f"{r['mode']:6s} t={r['t']:8.0e}  alpha={r['alpha']:7.3f}  G15={r['forward']: .4f}  G51={r['reverse']: .5f}  min_single={r['min_single']:.3f}")

section("optimizer probe (adam_probe.py, exploratory; pilot 'original': err=278 afterOrig=0 zeroAlt=20/34 cross=0.552)")
for r in load("adam_probe"):
    tag = f"{r['opt']}{' rot' if r['rotate'] else ''} lr={r['lr']:g} init={r['init_scale']:g}"
    print(f"{tag:24s} step={r['step']:5d}  err={r['errors']:5d}/{r['of']}  seedsErr={r['seeds_with_errors']:2d}  "
          f"afterOrig={r['after_original_split']:4d}  zeroAlt={r['zero_error_alternatives']:2d}/34  "
          f"cross={r['mean_cross_energy_fraction']:.3f}  alpha={r['mean_alpha']:6.2f}  "
          f"G15={r['mean_G15']: .3f}  G51={r['mean_G51']: .3f}+-{r['sd_G51']:.3f}")
