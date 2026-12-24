# Reflectance Fit · 单条光谱与拟合诊断

双击 run_windows.bat，或运行 python app.py。无参数运行 main.py 也打开窗口。保留原有命令行调用方式，例如 python main.py config_single.json --no-show。模板中的 measurement.xlsx 是占位路径。请先选择数据。内置材料无需联网。

## Film Stack · 材料与膜层

顶部 Film Stack 跳转到 03。示意图从上到下为入射空气、各层及基底。点击色带选层并用下拉框更换材料。图示显示初始厚度、Fit / Fixed 和 EMA 界面，色带高度不代表实际厚度。拟合结果见 Fit Results Table。

- Materials / n,k 可预览、修改或重命名材料。Plot n, k 使用 Measurement 的波长范围，留空时预览 400–800 nm。Apply 保存到当前界面。
- + Material 支持常数、本地文件、色散公式和内置表。详见[离线材料](../optical_data/README.md)。
- + Add above 在选中层上方插入新层。新层初始 10 nm，默认固定。Up / Down 调整层序，Delete 删除选中层，至少保留一层。各层独立保存初始值、上下限及 Fit 状态。
- 04 Surface 作用于空气与顶层之间。层间 EMA 在下方膜层设置，Lower film fraction 表示下方材料体积分数。已有 EMA 界面因移动或删除而消失时会请求确认。新界面默认关闭 EMA。
- 参考基底默认跟随样品基底。两者不同时取消 Ref. follows substrate 并指定参考基底。Save Configuration 保存设置，Load Configuration 恢复。改动在下一次 Run Fit 生效，旧结果继续使用原拟合快照。

## 检查多个候选解

1. 点击 Single 或 Load Configuration。加载旧拟合目录中的 config_used.json 可以还原拟合输入设置。请核实原始路径、Sheet、入射角和材料。切换模板会替换界面设置，先另存需要保留的配置。
2. 分别指定样品和参考，填入准确列名。忽略首尾空格及 BOM，仍区分大小写。Sample 与 sample 不同。两边均可选择 None / corrected 或 Column。曝光必须为正，校正信号为（原始计数 − 暗场）/ 曝光毫秒数。旧配置另有 dark_constant 时保留 Legacy 选项，明确切换到 None 或 Column 会取消额外常数扣除。已有时间区间扣暗设置时，Time interval 按关灯区间逐波长取中位数。样品与参考都不需要扣暗时两处均应改为 None。
3. 选择目标，核实膜层顺序由空气指向基底。勾 Fit 才参与优化。点击 Run Fit。先检查参数表、HIT、残差的周期结构和 Log。切换 Series 后可从成功的时间点中选择某帧做相同诊断。Thickness Evolution 显示曲线，完整表格保存在结果目录。高级设置、工作表名称、材料库、膜层增删、时间列映射可在 JSON 中检查与修改。
4. 在顶部选择层，Reference nm 填独立实测膜厚。Thickness RMSE Scan 用 100–700 nm、0.5 nm 先跑 Fixed，再跑 Profile。每次选择一种模式，最近一次两种模式的结果可叠加，切换膜层会清除原图。更改参考线或 Linear / Log 后点 Redraw。对数坐标不显示零值，零误差请用 Linear。扫描按 min + k × step 取点，不超过 max，端点不一定落在网格上。离散最低值不能代替连续优化结果，局部谷值在离散内部点识别。
5. Fixed Thickness Comparison 在逗号列表中添加或删除候选，用 + Fitted、+ Reference 追加精确值。选择 Intensity、Reflectance 或 Residual 后点击 Compare Fixed Thickness。Residual 是当前目标的预测减实测。对比各候选的系统性残差，同时看反射率图中不同波段的一致性。若两个解都符合光谱，需核实实际层结构、n,k、参考面与独立测量的厚度定义。优化收敛和低 RMSE 不能证明物理解唯一。

## 物理量与目标

- layers[i].thickness_nm 是实体层厚度。roughness.mode=ema 时在顶膜外加 Bruggeman 混合层，value_nm 是 EMA 厚度，solid_fraction 是膜材占比，默认 0.5，另一半为空气。关闭表面时 mode=none，value_nm 和 fit 不生效。埋藏界面独立控制，仅在下方膜层的 interface_ema.enabled=true 时额外添加上下两层混合层。该对象也支持 value_nm、bounds_nm、fit、solid_fraction，分数指下层。不会自动给基底加层。
- Gaussian 沿用原有定义，value_nm 为 σ，顶膜 d 按平均表面计，须 d ≥ 3σ。Stack 显示有限模型层几何厚度之和（不含半无限基底），EMA 加层直接相加，Gaussian 顶层建模到平均面上方 3σ。它不是光程 Σnd。EMA 厚度、Gaussian σ、独立 RMS 不能直接互换。
- data.mode=intensity 使用原有校正强度。预测为 B × scale × R_model / R_ref，B 是校正参考强度。参考按原程序线性对齐至样品的重叠波长，不外推。ratio 保留原有强度比目标。absolute_reflectance 仅用于已校准 R 的输入，若已无暗场及曝光因子，请选 None 并填曝光 1。
- 新增 reflectance 需要 data.reference_confirmed=true。只有有效光路响应、增益、暗场、曝光和参考模型一致才应确认。实验 R = S / B × R_ref，预测 R = scale × R_model。默认 scale 固定 1。参考光学模型沿用 baseline_layers 和 baseline_substrate。未确认时仅显示估计 R。Display ref. min 只影响诊断，Fit ref. min 是 data.min_baseline_intensity。校准与绘图只在 B > max(阈值, 1e-12) 时除法，缺口为 NaN，排除范围见日志。强度目标仍保留原有点。Full overlap 受光谱重叠和材料有效范围限制，原始绝对 R 输入不能还原 CCD 强度。
- 单帧拟合使用未加权光谱残差，MAP 目标另含光谱尺度和时间先验。Objective_MSE = mean((预测 − 实测)²)，RMSE 为其平方根，NRMSE 为 RMSE 除实测极差。不同量纲间不可直接比较。HIT 标识距边界小于边界跨度的 0.1%。Fixed 不提供优化不确定度。Profile 以当前结果为起点并沿用原优化器、多起点和适用的厚度网格搜索。其余参数全部固定时直接求值。多参数问题可在 JSON 调整 global_search 与 random_starts，耗时会增加。扫描无效点查看 Error，失败点不参与最低值选择。
- diagnostics 保存图页设置。拟合后左侧改动仅在下次 Run Fit 生效。Fit snapshot JSON 显示实际设置与报告。图下工具栏可缩放、平移、复位。Export Figure 支持 PNG/PDF/SVG。Export CSV 导出当前页，叠加扫描时导出最近一次，所有扫描及候选结果分别保存在结果的时间戳子目录。取消计算可能留下已写入的部分结果。
- 用 python -m unittest discover -s tests -v 运行测试。界面测试需 Windows 桌面及 Tk。test_fit_diagnostics.py 临时生成合成数据。合成例子为 350.3 nm、30°、无噪声；0.5 nm 扫描的离散最低点为 350.5 nm。该例仅检验数值处理。


## Thickness Evolution

- 打开 Open Series Results，选原结果目录中的 thickness_vs_time.csv。保留同目录 config_used.json 和逐帧文件夹。历史模式不执行拟合，左侧保持原输入设置。Run Fit 将使用左侧设置重新计算。
- 时间序列运行时自动刷新。Layers 可多选。时间为实际秒数，点间连线仅辅助观察。橙色菱形表示有自由参数触边，红叉只标识失败时刻，缺失值为空。点击成功帧跳转到 Intensity Fit，查看已保存的光谱和残差。缩放或平移工具启用时先关闭工具再点击。
- Reference (nm) 输入后点 Apply。Axis ranges 设置各轴范围，Auto 恢复。Export Figure 可选 PNG/PDF。Export CSV 导出全部时间点和所有层，Thickness_nm 指第一层实体膜厚，各层另列 d_序号_材料_nm。Objective_Value 为未加权 MSE。EMA 未启用时该字段留空，Gaussian σ 另列。固定模型没有优化成功状态，旧结果中缺少的边界信息留空。
