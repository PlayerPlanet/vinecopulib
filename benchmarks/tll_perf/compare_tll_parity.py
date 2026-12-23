#!/usr/bin/env python3
"""Compare two dumps of tll_parity (baseline vs. candidate).

usage: compare_tll_parity.py BASE CAND [--rtol 1e-10] [--atol 1e-300]
                             [--markdown OUT.md]

Every value must satisfy |a - b| <= atol + rtol * max(|a|, |b|). Discrete
outcomes (selected families, vine structure matrices) must be identical.
Prints the worst relative difference per quantity (the last key component)
and exits non-zero if any gate fails.
"""

import argparse
import math
import sys
from collections import defaultdict

EXACT = ("family", "families", "matrix")


def load(path):
    out = {}
    with open(path) as f:
        for line in f:
            parts = line.split()
            if not parts:
                continue
            key, count = parts[0], int(parts[1])
            vals = [float(v) for v in parts[2 : 2 + count]]
            if len(vals) != count:
                raise ValueError(f"{path}: truncated record {key}")
            out[key] = vals
    return out


def rel(a, b):
    if a == b or (math.isnan(a) and math.isnan(b)):
        return 0.0, 0.0
    if math.isnan(a) or math.isnan(b) or math.isinf(a) or math.isinf(b):
        return math.inf, math.inf
    d = abs(a - b)
    return d / max(abs(a), abs(b)), d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("base")
    ap.add_argument("cand")
    ap.add_argument("--rtol", type=float, default=1e-10)
    ap.add_argument("--atol", type=float, default=1e-300)
    ap.add_argument("--markdown")
    args = ap.parse_args()

    base, cand = load(args.base), load(args.cand)
    failures = []
    missing = sorted(set(base) ^ set(cand))
    if missing:
        failures.append(f"{len(missing)} keys present in only one dump, "
                        f"e.g. {missing[:3]}")

    worst = defaultdict(lambda: (0.0, 0.0, "", 0))  # rel, abs, key, count
    for key in sorted(set(base) & set(cand)):
        a, b = base[key], cand[key]
        quantity = key.rsplit("/", 1)[-1]
        if len(a) != len(b):
            failures.append(f"{key}: length {len(a)} vs {len(b)}")
            continue
        if quantity in EXACT:
            if a != b:
                failures.append(f"{key}: discrete outcome differs")
            continue
        r_max, d_max = 0.0, 0.0
        for x, y in zip(a, b):
            r, d = rel(x, y)
            if d > args.atol + args.rtol * max(abs(x), abs(y)):
                failures.append(f"{key}: {x!r} vs {y!r} (rel {r:.3g})")
                break
            r_max, d_max = max(r_max, r), max(d_max, d)
        w = worst[quantity]
        worst[quantity] = (
            max(w[0], r_max),
            max(w[1], d_max),
            key if r_max >= w[0] and r_max > 0 else w[2],
            w[3] + len(a),
        )

    lines = [
        f"| quantity | values | worst rel. diff | worst abs. diff | worst key |",
        f"|---|---:|---:|---:|---|",
    ]
    for q in sorted(worst):
        r, d, k, c = worst[q]
        lines.append(f"| {q} | {c} | {r:.2e} | {d:.2e} | `{k}` |")
    exact_keys = [k for k in base if k.rsplit("/", 1)[-1] in EXACT]
    lines.append(
        f"\nDiscrete outcomes compared for identity: {len(exact_keys)} records "
        f"(selected families, vine structures)."
    )
    lines.append(
        f"Gate: |a - b| <= {args.atol:g} + {args.rtol:g} * max(|a|, |b|); "
        f"{len(failures)} failures."
    )
    report = "\n".join(lines)
    print(report)
    for f in failures[:50]:
        print("FAIL", f)
    if args.markdown:
        with open(args.markdown, "w") as fh:
            fh.write(report + "\n")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
