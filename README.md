# Reflectance Fit

新版操作请参阅 [拟合与诊断](README_fit_diagnostics.md)。使用 Open Series Results 打开已保存的时间序列。支持 1 s、2.5 s 等秒数列名。

# 反射光谱膜厚拟合

根目录仅保留两份通用配置：

| 配置 | 用途 |
|---|---|
| config_single.json | 单条光谱拟合 |
| config_series.json | 多时刻光谱，输出膜厚随时间变化 |

## 打开与使用

运行 `python app.py`，或者双击 run_windows.bat。首次安装依赖使用 install_windows.bat。界面默认加载时间序列模板；顶部可切换“单次拟合模板”和“时间序列模板”。在模板中选择自己的数据后运行。模板中的 example_data/measurement.xlsx 是占位路径，需要替换，不是随包提供的实验。

默认是 SiO2/Si、30°（相对表面法线）、非偏振、直接 CCD 强度拟合。初始厚度400nm、边界1–1000nm，粗糙度关闭、强度scale固定1。这些只是可修改的初值/条件，并非适合所有样品的既定事实。

命令行：`python main.py config_single.json --no-show` 或 `python main.py config_series.json --no-show`。

## 表格列

单次数据：Wavelength、bare_si、dark、sample。

时间序列：Wavelength、bare_si、dark，加数字表头0.5、1、1.5……。数字表头默认按秒读取；不是秒时设置 time_multiplier_to_seconds。波长单位nm。名称区分大小写，可以通过 wavelength_column / intensity_column / dark_column 调整。sheet 可以设0（第一个表）或实际工作表名称。时间序列会按时间列取样，不使用 sample 列。

样品和 BareSi 可在同一表或不同文件。dark 是逐波长暗信号，通常由关灯时段估计；不是 BareSi。exposure_ms 需填写实际值并保证增益/测量响应可比较。

## 从关灯时段估计暗场（可选）

默认使用 dark 列。需要时按实际采集时间设置 time_series.dark_time_range_s 和 fit_time_range_s。仅当参考与样品暗场适用条件相同时启用 apply_dark_to_baseline。

## 拟合方式与结果

默认 data.mode=intensity：预测 CCD 信号 = 扣暗后的 BareSi 信号 × 理论 R_sample/R_BareSi。ratio 模式拟合实测与理论的比值；absolute_reflectance 用于已经校准的绝对反射率。

Si 光学常数来自 RI.info 的 Green-2008 数据，首次使用需要联网，之后缓存。SiO2 使用 Malitson 色散。SiN、Poly 或多层样品应在 materials 中提供正确 n,k，再修改 layers（空气向基底方向排列）。

单个膜厚参数使用 profile_step_nm=2 的网格搜索和极小值精修。若增加多个自由参数，应启用 optimizer.global_search=true 并增加 random_starts；单参数profile会自动跳过。粗糙度支持 none、ema、gaussian。Gaussian 顶膜厚度下限须不小于最大sigma的3倍。

结果自动保存在 results 下的时间戳文件夹。单次包括拟合光谱、残差、参数与配置；时间序列包括 thickness_vs_time.xlsx、汇总图和逐帧结果。直接强度模式输出 rmse_intensity，同时记录 R² 和 nrmse_range（RMSE/实测信号极差）。不同拟合模式的RMSE单位不同，不能直接比较。

优化收敛、高R²不等于膜厚正确。刻蚀过程可添加 process_check 标记不合理结果，不会自动强制单调下降。

## 旧文件

旧模拟示例、样品专用配置、公开数据逐光谱配置均放在 archive/configs_时间戳 中。旧配置的相对数据路径已调整。实验数据、nk缓存和历史拟合结果保留原位。结果中的 config_used.json / fit_result.json 是历史记录，不是日常需要加载的模板。


## 数据诊断（三组图，无膜厚拟合）

运行 `python diagnostics.py` 后选择数据，一次生成Loss Map、三张光谱Map和五个固定波长对照。更换实验须核对时间零点与暗场区间。详细参数和示例见 [README_diagnostics.md](README_diagnostics.md)。
