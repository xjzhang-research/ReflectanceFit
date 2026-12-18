# 数据诊断：不拟合膜厚

## 最方便的用法

在 VS Code 打开 **diagnostics.py**，点击运行，选择新的 Excel/CSV。一次生成三组检查图，不会调用膜厚优化器，不会修改原始数据。

也可在项目目录运行：

```powershell
python diagnostics.py --input "example_data/measurement.xlsx"
```

## 四个入口

| 文件 | 功能 |
|---|---|
| diagnostics.py | 一次生成下面全部三组 |
| time_thickness_loss_map.py | Time–Thickness RMSE Map：直接遍历厚度 |
| spectrum_diagnostic_maps.py | Raw Intensity / Normalized Spectrum / Theoretical Spectrum 三张Map |
| fixed_wavelength_diagnostics.py | 五个固定波长的原始光强 I(t) 与理论 R(d) |

每个文件都可直接运行后选文件，或使用 `--input`。它们共用 diagnostics.py，避免三份代码各自硬编码实验参数。物理计算直接复用当前 main.py / optics.py / materials.py。

## 运行前核对默认值

- 读取 config_series.json 中的材料 n,k、角度、偏振与曝光；当前为SiO2/Si、30°。粗糙度关闭，scale固定1。
- 输入为宽表：Wavelength、bare_si，加数字时间列0.5、1、1.5……。自动寻找含波长列的Excel工作表，也能 `--sheet "Sheet1"` 指定；同一文件有多个光谱表时应指定。
- 默认使用完整时间轴和 dark 列。按需指定 --time-zero、--time-range 和 --dark-range。
- 波段400–800nm；Loss Map厚度0–800nm，步长1nm。
- 固定波长430/500/550/600/650nm：实验取最近CCD像素，记录实际波长；不扣暗、不归一化、不平滑。理论用指定精确波长，厚度400→100nm，步长0.25nm；不假定d与t线性对应。
- 归一化只使用扣暗BareSi大于0、至少达到峰值1%且至少达到10倍暗场MAD噪声估计的波长；灰色为排除区域。该阈值是可调筛选条件，不是普适精度保证。

最常改的时间/波长默认值也集中在 diagnostics.py 顶部的 DEFAULT_* 区域。

## 换实验参数示例

使用已有暗场列的示例

```powershell
```

如果表格已带可靠的 dark 列，不再从前段时间估计：

```powershell
python diagnostics.py --input "新数据.xlsx" --use-dark-column --dark-column dark
```

这种情况下无法由一列平均暗场恢复时间噪声，筛选只使用BareSi信号比例阈值；settings.json会记录这一点。

修改角度、波段、目标波长和厚度范围：

```powershell
python diagnostics.py --input "新数据.xlsx" --angle 30 --wavelength-range 420 680 --wavelengths 430 500 550 600 650 --thickness-range 0 800 --thickness-step 1 --decreasing-thickness 400 100
```

只生成一组可运行对应入口，或加 `--groups loss` / `--groups spectra` / `--groups fixed`。

其他参数：`--config 路径`、`--wavelength-column 波长列名`、`--baseline-column 基线列名`、`--time-multiplier 0.001`（毫秒表头转换为秒）、`--baseline 单独的基线文件.xlsx`、`--baseline-sheet 表名`、`--layer-index 1`（多层时只扫描这一层，其余厚度固定）、`--min-baseline-fraction 0.01`、`--dark-noise-multiplier 10`、`--output 输出父目录`。独立基线必须覆盖样品波长；当前使用相同暗谱，需确保该暗谱适用于基线的采集条件。

如果首次使用新的材料数据库，可能联网获取n,k；实验光谱不会上传。

## 输出

每次创建 `results/diagnostics_数据文件名_时间戳/`，包含：

- `01_loss_map/`：RMSE图PNG/PDF、二维数值NPZ、网格最小值CSV（不是优化结果）。
- `02_spectrum_maps/`：三张Map及合并PNG/PDF、数值NPZ、归一化mask.csv。
- `03_fixed_wavelengths/`：固定波长对照PNG/PDF、实验/理论CSV、实际CCD波长CSV。
- `settings.json`：输入路径、选中的sheet、时间/暗场/筛选条件、代码校验值。
- `config_used.json`：本次固定模型配置。

没有强制单调、没有时间到厚度的拟合，也不输出可信膜厚结论。旧版本诊断脚本已备份到 archive/diagnostic_scripts_时间戳。
