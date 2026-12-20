"""clay-xrd：黏土矿物 XRD 峰识别。"""
from .core import (
    CU_KA, PHASES, Peak, classify_treatment, d_spacing, find_peaks, identify,
    smectite_expansion, two_theta_from_d,
)

__all__ = [
    "CU_KA", "PHASES", "Peak", "d_spacing", "two_theta_from_d",
    "find_peaks", "identify", "smectite_expansion", "classify_treatment",
]
__version__ = "0.1.0"
