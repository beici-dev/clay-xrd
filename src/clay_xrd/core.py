"""clay-xrd：黏土矿物 XRD 的峰识别与判读。

不是定量物相分析：不做 Rietveld、不做全图拟合、不做仪器校正。
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

CU_KA = 1.5406  # Å，Cu Kα1


def d_spacing(two_theta_deg: float, wavelength: float = CU_KA) -> float:
    """Bragg 定律：d = λ / (2 sin θ)。"""
    if wavelength <= 0:
        raise ValueError("波长必须为正")
    if not (0.0 < two_theta_deg < 360.0):
        raise ValueError("2θ 必须在 (0, 360) 度之间")
    theta = math.radians(two_theta_deg / 2.0)
    return wavelength / (2.0 * math.sin(theta))


def two_theta_from_d(d: float, wavelength: float = CU_KA) -> float:
    if wavelength <= 0:
        raise ValueError("波长必须为正")
    if d < wavelength / 2.0:
        raise ValueError(f"d 必须 ≥ λ/2（{wavelength / 2.0:.4f} Å）")
    return 2.0 * math.degrees(math.asin(wavelength / (2.0 * d)))


@dataclass(frozen=True)
class Peak:
    two_theta: float
    d: float
    intensity: float
    prominence: float


def find_peaks(two_theta, intensity, min_prominence: float = 0.02) -> list[Peak]:
    """局部极大值，按相对 prominence 过滤（近似算法）。"""
    x = np.asarray(two_theta, float)
    y = np.asarray(intensity, float)
    if len(x) != len(y) or len(x) < 3:
        raise ValueError("需要等长且至少 3 个点的数据")
    if min_prominence < 0:
        raise ValueError("min_prominence 不能为负")
    if not np.all(np.isfinite(x)) or not np.all(np.isfinite(y)):
        raise ValueError("数据含 NaN 或无穷值")
    span = float(y.max() - y.min())
    threshold = min_prominence * span if span > 0 else 0.0

    peaks: list[Peak] = []
    for i in range(1, len(y) - 1):
        if not (y[i] > y[i - 1] and y[i] >= y[i + 1]):
            continue
        # 平顶峰先合并成同一段，再向两侧走到严格更高的点为止，记录沿途最低鞍部。
        # 用严格小于停止，避免跨过另一个等高相邻峰而把 prominence 夸大。
        lo, hi = i, i
        while lo > 0 and y[lo - 1] == y[i]:
            lo -= 1
        while hi < len(y) - 1 and y[hi + 1] == y[i]:
            hi += 1
        left_min, left = y[i], lo - 1
        while left >= 0 and y[left] < y[i]:
            left_min = min(left_min, float(y[left]))
            left -= 1
        right_min, right = y[i], hi + 1
        while right < len(y) and y[right] < y[i]:
            right_min = min(right_min, float(y[right]))
            right += 1
        prominence = float(y[i] - max(left_min, right_min))
        if prominence >= threshold:
            peaks.append(Peak(float(x[i]), d_spacing(float(x[i])),
                              float(y[i]), prominence))
    return peaks


# 参考 d 值（Å）。treatment 键：air / glycol / heated；"any" 表示与处理无关。
PHASES: dict[str, dict[str, list[float]]] = {
    "smectite": {"air": [15.0], "glycol": [17.0], "heated": [10.0]},
    "illite": {"any": [10.0, 5.0, 3.33]},
    "kaolinite": {"any": [7.15, 3.57]},
    "chlorite": {"any": [14.2, 7.1, 4.72, 3.54]},
    "quartz": {"any": [4.26, 3.34]},
    "calcite": {"any": [3.03]},
    "feldspar": {"any": [3.19]},
}
TREATMENTS = ("air", "glycol", "heated")


def _check_tolerance(tolerance: float) -> None:
    if not (0.0 < tolerance < 1.0):
        raise ValueError("tolerance 必须在 (0, 1) 之间")


def identify(d_values, treatment: str = "air",
             tolerance: float = 0.03) -> list[dict]:
    """按 d 值匹配参考表；tolerance 为相对容差。

    同一 d 值可能匹配多种矿物（不是排他判读）：~7 Å 附近高岭石/绿泥石歧义需加热区分；
    ~3.33–3.34 Å 附近石英/白云母（illite）重叠，不能单峰定相。
    """
    if treatment not in TREATMENTS:
        raise ValueError(f"未知处理 {treatment!r}（可选：{', '.join(TREATMENTS)}）")
    _check_tolerance(tolerance)
    out = []
    for d in d_values:
        for mineral, table in PHASES.items():
            if treatment in table:
                expected = table[treatment]
            else:
                expected = table.get("any") or []
            for e in expected:
                if abs(d - e) <= tolerance * e:
                    out.append({"mineral": mineral, "observed_d": float(d),
                                "expected_d": e, "delta": float(d - e)})
    return out


def smectite_expansion(air_d, glycol_d, tolerance: float = 0.03) -> float | None:
    """空气干燥 → 乙二醇处理后的峰移（Å）。

    需要空气干燥图谱有 ~15 Å 峰，且乙二醇图谱有 ~17 Å 峰；否则返回 None，
    不把无关的峰差当成膨胀量。
    """
    _check_tolerance(tolerance)
    # 两侧使用同一相对容差；固定 1.5 Å 会把 14.2 Å 绿泥石误当作蒙脱石空气峰。
    air = [d for d in air_d if abs(d - 15.0) <= tolerance * 15.0]
    glycol = [d for d in glycol_d if abs(d - 17.0) <= tolerance * 17.0]
    if not air or not glycol:
        return None
    base = min(air, key=lambda d: abs(d - 15.0))
    near = min(glycol, key=lambda d: abs(d - 17.0))
    return float(near - base)


_CONFIDENCE = {"low": 0, "medium": 1, "high": 2}


def _has(d_values, target: float, tolerance: float) -> bool:
    return any(abs(d - target) <= tolerance * target for d in d_values)


def classify_treatment(air_d, glycol_d=None, heated_d=None,
                       tolerance: float = 0.03) -> list[dict]:
    """用空气干燥、乙二醇与加热三种处理的 d 值判读黏土矿物。

    返回按置信度排序的条目：``mineral``、``evidence``、``confidence``
    （high / medium / low）。这是判读辅助，不是定量物相分析。

    注意：本函数不接收加热温度；高岭石 ``high`` 假定 heated 图谱来自约 550 °C
    的充分脱羟处理，温度不足时 7.15 Å 峰不会塌陷，不能据此判为高岭石。
    """
    _check_tolerance(tolerance)
    air_d = list(air_d)
    glycol = list(glycol_d or [])
    heated = list(heated_d or [])
    found: dict[str, dict] = {}

    def add(mineral: str, evidence: str, confidence: str) -> None:
        old = found.get(mineral)
        if old is None or _CONFIDENCE[confidence] > _CONFIDENCE[old["confidence"]]:
            found[mineral] = {"mineral": mineral, "evidence": evidence,
                              "confidence": confidence}

    if _has(air_d, 15.0, tolerance):
        if _has(glycol, 17.0, tolerance):
            if _has(heated, 10.0, tolerance):
                add("smectite", "15 Å 峰经乙二醇处理移至 ~17 Å，加热后收缩到 ~10 Å", "high")
            else:
                add("smectite", "15 Å 峰经乙二醇处理移至 ~17 Å", "medium")
        elif _has(heated, 10.0, tolerance):
            add("smectite", "15 Å 峰加热后收缩到 ~10 Å", "medium")

    if _has(air_d, 10.0, tolerance):
        add("illite", "空气干燥图谱有 ~10 Å 峰", "medium")

    if _has(air_d, 7.15, tolerance):
        if heated and not _has(heated, 7.15, tolerance):
            add("kaolinite", "~7.15 Å 峰加热后消失", "high")
        elif _has(air_d, 14.2, tolerance) and not _has(glycol, 17.0, tolerance):
            add("chlorite", "~7 Å 峰与不膨胀的 ~14.2 Å 峰共存", "medium")
        else:
            add("kaolinite/chlorite", "只有 ~7 Å 峰，缺少加热处理，无法区分", "low")

    if _has(air_d, 14.2, tolerance) and not _has(glycol, 17.0, tolerance):
        add("chlorite", "~14.2 Å 峰不随乙二醇处理膨胀", "medium")

    for mineral, d in (("quartz", 4.26), ("quartz", 3.34), ("calcite", 3.03), ("feldspar", 3.19)):
        if _has(air_d, d, tolerance):
            add(mineral, f"出现 {d} Å 反射", "medium")

    return sorted(found.values(),
                  key=lambda r: (-_CONFIDENCE[r["confidence"]], r["mineral"]))
