# Reflectance Fit

使用 Bare Si 参考光谱拟合单层或多层薄膜。支持斜入射、表面粗糙度、顶层膜厚分布和时间序列分析。

## 快速开始

1. Windows 首次运行时双击 `install_windows.bat`，安装后双击 `run_windows.bat`。也可以运行 `python app.py`。
2. 选择 **Single** 或 **Series**，指定样品、Bare Si、暗场和波长列。模板中的 `measurement.xlsx` 是占位文件名。
3. 在 **Film Stack** 核对材料、入射角、层序与参数范围。拟合时间序列时，在 **Temporal settings** 选择参数间的时间关系。
4. 点击 **Run Fit**。用 **Open Series Results** 打开已保存的 `thickness_vs_time.csv`。

## 操作指南

| 任务 | 文档 |
|---|---|
| 设置材料、参考光谱、膜层和扫描范围 | [拟合与诊断](docs/README_fit_diagnostics.md) |
| 选择独立拟合、Warm Start、Sequential MAP 或 Joint MAP | [时间关系与先验](docs/README_temporal.md) |
| 配置 Gaussian 厚度分布，区分膜厚分布和界面粗糙度 | [顶层膜厚分布](docs/README_distribution.md) |
| 检查原始光强、归一化光谱和膜厚误差图 | [光谱检查](docs/README_diagnostics.md) |

## 用合成光谱验证

从项目根目录运行以下命令。生成器只写入新目录。重复生成时用 `--output` 指定尚不存在的目录。

```shell
python generate_demo.py
python main.py synthetic_demo/config_demo.json --no-show
python main.py synthetic_demo/config_time_demo.json --no-show
python main.py synthetic_demo/config_oblique_time_demo.json --no-show
```

单帧示例的 SiO₂ 厚度为 137 nm，另有 3 nm EMA 层。时间序列包含 7 帧，厚度按每秒 2 nm 从 137 nm 降至 107 nm。斜入射示例使用 60°。所有演示光学常数仅供数值验证。

从项目根目录运行 `python -m unittest discover -s tests -v`。界面测试需要可用的 Tk 桌面环境。

## 表格列

单次数据：Wavelength、bare_si、dark、sample。

时间序列：Wavelength、bare_si、dark，加数字表头0.5、1、1.5……。数字表头默认按秒读取；不是秒时设置 time_multiplier_to_seconds。波长单位nm。名称区分大小写，可以通过 wavelength_column / intensity_column / dark_column 调整。sheet 可以设0（第一个表）或实际工作表名称。时间序列会按时间列取样，不使用 sample 列。

样品和 BareSi 可在同一表或不同文件。dark 是逐波长暗信号，通常由关灯时段估计；不是 BareSi。exposure_ms 需填写实际值并保证增益/测量响应可比较。

## 从关灯时段估计暗场（可选）

默认使用 dark 列。需要时按实际采集时间设置 time_series.dark_time_range_s 和 fit_time_range_s。仅当参考与样品暗场适用条件相同时启用 apply_dark_to_baseline。

## 拟合方式与结果

默认 data.mode=intensity：预测 CCD 信号 = 扣暗后的 BareSi 信号 × 理论 R_sample/R_BareSi。ratio 模式拟合实测与理论的比值；absolute_reflectance 用于已经校准的绝对反射率。

点击 **Film Stack** 即可选择材料、增删膜层、调整层序并实时查看结构。内置 Si / BareSi、SiO2、SiO、SiN、aSi、PolySi_EMA 与 H2O。PolySi_EMA 为可调近似。参见[离线材料的来源、波段与限制](optical_data/README.md)。

单个膜厚参数使用 profile_step_nm=2 的网格搜索和极小值精修。若增加多个自由参数，应启用 optimizer.global_search=true 并增加 random_starts；单参数profile会自动跳过。粗糙度支持 none、ema、gaussian。Gaussian 顶膜厚度下限须不小于最大sigma的3倍。

结果自动保存在 results 下的时间戳文件夹。单次包括拟合光谱、残差、参数与配置；时间序列包括 thickness_vs_time.xlsx、汇总图和逐帧结果。直接强度模式输出 rmse_intensity，同时记录 R² 和 nrmse_range（RMSE/实测信号极差）。不同拟合模式的RMSE单位不同，不能直接比较。

优化收敛、高R²不等于膜厚正确。刻蚀过程可添加 process_check 标记不合理结果，不会自动强制单调下降。

## 离线使用

下载完整仓库并解压，保留 optical_data 子目录。装好 Python 和依赖后，首次拟合、光学常数预览及后续运行均无需下载材料。可用 config_demo.json 和 config_time_demo.json 验证。名称带 DEMO 的常数仅供合成测试。

install_windows.bat 使用 pip 安装依赖，通常需联网。完全离线安装时，在相同 Windows 架构及 Python 版本的联网电脑上，用可信包源运行：

```bat
python -m pip download --only-binary=:all: -r requirements.txt -d wheels
```

按所在单位的软件管理要求，将依赖包和程序放到目标电脑，在项目目录中运行以下命令（须预装含 Tk 的 Python）：

```bat
python -m venv .venv
.venv\Scripts\python.exe -m pip install --no-index --find-links=wheels -r requirements.txt
run_windows.bat
```

请将测量数据、个人配置和结果保存在公开仓库之外。拟合快照和日志可能包含本地路径。
