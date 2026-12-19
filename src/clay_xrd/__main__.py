"""python3 -m clay_xrd <csv> [--treatment air|glycol|heated]"""
from __future__ import annotations

import csv
import sys

from .core import find_peaks, identify


def main(argv: list[str] | None = None) -> int:
    argv = argv if argv is not None else sys.argv[1:]
    if not argv:
        print(__doc__.strip(), file=sys.stderr)
        return 2
    path = argv[0]
    treatment = "air"
    if "--treatment" in argv:
        i = argv.index("--treatment")
        if i + 1 >= len(argv):
            print("--treatment 需要一个值", file=sys.stderr)
            return 2
        treatment = argv[i + 1]

    xs, ys = [], []
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            xs.append(float(row["two_theta"]))
            ys.append(float(row["intensity"]))

    peaks = find_peaks(xs, ys)
    print(f"{len(peaks)} 个峰（{treatment}）")
    for p in sorted(peaks, key=lambda p: -p.intensity)[:10]:
        print(f"  2θ {p.two_theta:6.2f}  d {p.d:6.2f} Å  I {p.intensity:8.1f}")
    for m in identify([p.d for p in peaks], treatment):
        print(f"  -> {m['mineral']:<10} 观测 {m['observed_d']:.2f} Å（期望 {m['expected_d']}）")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
