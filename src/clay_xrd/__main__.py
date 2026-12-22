"""python3 -m clay_xrd <csv> [--treatment air|glycol|heated] [--glycol <csv>] [--heated <csv>]

主文件按空气干燥图谱处理；给出 --glycol / --heated 时，额外做处理组合判读。
"""
from __future__ import annotations

import csv
import sys

from .core import classify_treatment, find_peaks, identify


def _read(path: str) -> tuple[list[float], list[float]]:
    xs, ys = [], []
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames or not {"two_theta", "intensity"} <= set(reader.fieldnames):
            raise ValueError(f"{path}: CSV 需要 two_theta,intensity 两列")
        for i, row in enumerate(reader, start=2):
            try:
                xs.append(float(row["two_theta"]))
                ys.append(float(row["intensity"]))
            except (TypeError, ValueError) as e:
                raise ValueError(f"{path}:{i}: 数值无法解析：{e}") from e
    if not xs:
        raise ValueError(f"{path}: 没有数据行")
    return xs, ys


def _flag(argv: list[str], name: str) -> str | None:
    if name not in argv:
        return None
    i = argv.index(name)
    if i + 1 >= len(argv):
        raise SystemExit(f"{name} 需要一个值")
    return argv[i + 1]


def main(argv: list[str] | None = None) -> int:
    argv = argv if argv is not None else sys.argv[1:]
    if not argv:
        print(__doc__.strip(), file=sys.stderr)
        return 2
    path = argv[0]
    treatment = _flag(argv, "--treatment") or "air"
    glycol_path = _flag(argv, "--glycol")
    heated_path = _flag(argv, "--heated")

    try:
        peaks = find_peaks(*_read(path))
        identified = identify([p.d for p in peaks], treatment)
        glycol_d = [p.d for p in find_peaks(*_read(glycol_path))] if glycol_path else None
        heated_d = [p.d for p in find_peaks(*_read(heated_path))] if heated_path else None
        classified = (classify_treatment([p.d for p in peaks], glycol_d, heated_d)
                      if (glycol_path or heated_path) else [])
    except (ValueError, KeyError, OSError) as e:
        print(f"错误：{e}", file=sys.stderr)
        return 2

    print(f"{len(peaks)} 个峰（{treatment}）")
    for p in sorted(peaks, key=lambda p: -p.intensity)[:10]:
        print(f"  2θ {p.two_theta:6.2f}  d {p.d:6.2f} Å  I {p.intensity:8.1f}")
    for m in identified:
        print(f"  -> {m['mineral']:<10} 观测 {m['observed_d']:.2f} Å（期望 {m['expected_d']}）")

    if glycol_path or heated_path:
        print("  处理组合判读：")
        for r in classified:
            print(f"  -> {r['mineral']:<18} {r['confidence']:<6} {r['evidence']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
