# clay-xrd

[![CI](https://github.com/beici-dev/clay-xrd/actions/workflows/ci.yml/badge.svg)](https://github.com/beici-dev/clay-xrd/actions/workflows/ci.yml)

> 黏土矿物 XRD 的峰识别与判读。

给定一条 XRD 曲线（2θ, intensity），找出峰、换算 d 值、按参考表判读可能存在的黏土矿物，并用乙二醇处理前后的 d 值判断膨胀性黏土（蒙脱石类）。

## 功能

| 函数 | 作用 |
| --- | --- |
| `d_spacing(two_theta)` | Bragg 定律，Cu Kα，返回 Å |
| `two_theta_from_d(d)` | 反向换算 |
| `find_peaks(x, y)` | 局部极大值 + prominence 过滤 |
| `identify(d_values, treatment)` | 按参考表匹配（smectite / illite / kaolinite / chlorite / quartz / calcite / feldspar） |
| `smectite_expansion(air_d, glycol_d)` | 空气干燥 → 乙二醇的峰移 |

## 用法

```bash
python3 -m clay_xrd pattern.csv --treatment glycol
```

CSV 需要两列：`two_theta,intensity`。

```python
from clay_xrd import find_peaks, identify, smectite_expansion

peaks = find_peaks(two_theta, intensity)
print([(p.d, p.prominence) for p in peaks])
print(identify([p.d for p in peaks], "air"))
print(smectite_expansion([15.0, 10.0], [17.0, 10.0]))  # 2.0
```

## 处理组合判读

同一份样品的空气干燥、乙二醇饱和与加热图谱一起看，比单张图谱可靠。完整的中文入门教程见 [`docs/TUTORIAL.md`](docs/TUTORIAL.md)，示例数据在 `examples/`。

```python
from clay_xrd import classify_treatment

for r in classify_treatment([15.0, 10.0], [17.0, 10.0], [10.0]):
    print(r)
# {'mineral': 'smectite', 'evidence': '15 Å 峰经乙二醇处理移至 ~17 Å，加热后收缩到 ~10 Å', 'confidence': 'high'}
```

命令行也可以直接比较三份 CSV（主文件视为空气干燥）：

```bash
python3 -m clay_xrd air.csv --glycol glycol.csv --heated heated.csv
```

返回的 `confidence` 是判读置信度（high / medium / low），不是矿物含量。7 Å 峰在缺少加热处理时只能给出 `kaolinite/chlorite` 的歧义结论。

用合成图谱验证峰识别：

```python
import numpy as np
from clay_xrd import find_peaks, identify, two_theta_from_d

x = np.linspace(3, 35, 3201)
y = sum(np.exp(-0.5 * ((x - two_theta_from_d(d)) / 0.08) ** 2) for d in (15.0, 10.0, 7.15, 4.26))
print(identify([p.d for p in find_peaks(x, y)], "air"))
```

## 面向谁

零基础入门黏土矿物学的研究生、刚进实验室的本科生，以及需要复核黏土 XRD 判读的非专业人员。

它能帮你做到：

- 按标准三处理流程（air / glycol / heated）完成可辩护的常规判读；
- 看清每个结论的证据与置信度，以及何时必须请专家复核；
- 避免最常见的错误：只凭一张图定矿物、把 7 Å 峰直接当高岭石、忽略加热温度是否足够。

它不能替代：

- 样品制备与仪器操作经验；
- 定量物相分析（如 Rietveld）；
- 导师或岩矿专家的判断；
- 长期积累的科研判断力。

## 已知局限

- **不是定量物相分析**：不做 Rietveld、不做全图拟合、不测相对含量。
- 参考 d 值是常见的指示值，不是 IMA 全部种属；7 Å 峰的高岭石/绿泥石歧义需要加热处理区分。
- 不做仪器零点、样品位移、优选取向校正。
- prominence 是近似算法。

## 测试

```bash
PYTHONPATH=src python3 -m unittest discover -s tests -v
```

## 许可

代码 MIT。数据与文字 CC-BY-4.0。
