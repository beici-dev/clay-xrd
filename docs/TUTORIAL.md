# 黏土 XRD 入门：用三种处理判读一份样品

面向第一次接触黏土 XRD 的研究生。全程不需要自己算 d 值，也不需要编程基础。

## 你需要

- Python 3.10 或更新版本；
- 本仓库（含 `examples/` 里的三份合成图谱）；
- 或者一份真实样品的 air / glycol / heated 图谱。

## 1. 安装

```bash
git clone https://github.com/beici-dev/clay-xrd
cd clay-xrd
python3 -m pip install -e .
```

不安装也能用，在仓库根目录下运行即可：

```bash
PYTHONPATH=src python3 -m clay_xrd examples/air.csv \
    --glycol examples/glycol.csv --heated examples/heated.csv
```

## 2. 跑三处理对照

```bash
PYTHONPATH=src python3 -m clay_xrd examples/air.csv \
    --glycol examples/glycol.csv --heated examples/heated.csv
```

输出分三块：

1. **峰列表**：2θ、d 值、强度；
2. **`identify`**：每个 d 值可能对应的矿物（同一个峰可能匹配多个矿物，这是正常的）；
3. **处理组合判读**：结合三张图给出的结论与置信度。

关键几行：

```
  -> kaolinite          high   ~7.15 Å 峰加热后消失
  -> smectite           high   15 Å 峰经乙二醇处理移至 ~17 Å，加热后收缩到 ~10 Å
  -> illite             medium 空气干燥图谱有 ~10 Å 峰
  -> quartz             medium 出现 4.26 Å 反射
```

读法：

- `smectite high`：15 Å → 17 Å → 10 Å，三条证据都齐；
- `kaolinite high`：7.15 Å 峰在加热后消失；
- `illite medium`：10 Å 峰存在，但只有这一条证据；
- `quartz medium`：4.26 Å 是石英的特征反射，不是黏土。

## 3. 做一个实验：去掉加热图谱

```bash
PYTHONPATH=src python3 -m clay_xrd examples/air.csv --glycol examples/glycol.csv
```

对比判读部分：

```
  -> illite             medium 空气干燥图谱有 ~10 Å 峰
  -> quartz             medium 出现 4.26 Å 反射
  -> smectite           medium 15 Å 峰经乙二醇处理移至 ~17 Å
  -> kaolinite/chlorite low    只有 ~7 Å 峰，缺少加热处理，无法区分
```

两处变化：

- 蒙脱石从 `high` 降到 `medium`：少了“加热后收缩到 10 Å”的证据；
- 7 Å 峰从 `kaolinite high` 变成 `kaolinite/chlorite low`：没有加热，无法区分高岭石和绿泥石。

这就是定向片通常要做三种处理的原因。

## 4. 术语表

| 术语 | 含义 |
| --- | --- |
| 2θ | 衍射角 |
| d | 面网间距（Å），由 Bragg 定律 `d = λ / (2 sin θ)` 得到 |
| air / glycol / heated | 空气干燥 / 乙二醇饱和 / 加热 |
| 膨胀性黏土 | 层间可吸水或有机物，d 值随处理变化（蒙脱石类） |
| 伊利石 | 10 Å 峰，处理间基本稳定 |
| 高岭石 | 7.15 Å，加热后塌陷 |
| 绿泥石 | 14.2 Å，乙二醇后不膨胀，加热后部分变化 |
| prominence | 峰相对两侧鞍部的突出程度，不是峰高，也不是含量 |

## 5. 常见错误

- 只看一张图就定矿物；
- 把 7 Å 峰直接叫高岭石（绿泥石也有）；
- 加热温度不够（高岭石通常约 550 °C 才明显塌陷）；
- 乙二醇饱和不充分（15 Å 只移到 16 Å）；
- 把 prominence 当成矿物含量。

## 6. 什么时候停下来找专家

- 峰位整体偏移（可能是样品位移或仪器零点）；
- 7 Å 与 14 Å 同时存在，且加热后变化复杂；
- 你需要的是“含量”，而不是“有/无”；
- 背景高、峰形差，低角度有明显散射。

工具给的是带证据和置信度的判读，不是最终结论。报告里应写明处理条件和判读依据。
