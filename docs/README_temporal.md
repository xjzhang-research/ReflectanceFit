# 时间序列联合拟合

打开 Series 或载入已有时间序列 JSON，再点顶部 Temporal settings。先在主界面设好光学模型、各层初值和上下界。更改层序、材料或 Fit 开关后，重新打开 Temporal settings 核对关系并点 Apply。使用 Save Configuration 可保存整套设置。旧模板和单条光谱仍按原逻辑运行。

## 选择模式

- Independent 每帧独立搜索并按光谱误差选解。
- Warm Start 将上一帧成功结果作为下一帧初值，仍按光谱误差选解。
- Sequential MAP 按顺序估计，每步使用之前已选的参数，不回溯。Shared 在首个有效帧估计后锁定，自动速率从第 3 个有效帧开始，用此前累计变化估计。这是点估计近似，未传播完整后验分布。
- Joint MAP 使用全序列数据。先动态规划比较候选路径，再对原始光谱联合优化，比较路径初值和逐帧光谱最优初值。窗口填 0 时进行完整稀疏 TRF 优化。候选来自当前 Run Fit 的各次成功搜索，开启 Global search 或增加 Random starts 可扩大覆盖范围。仍可能漏解。

两个 MAP 模式中的 Warm start candidate search 只影响第一阶段。关闭时依然会计算时间先验。预搜索完成前日志显示帧进度，最终结果在第二阶段完成后显示。

## 时间、噪声与强度

Axis 选择 Seconds、Minutes、Cycles 或 Custom。等间隔与不等间隔均可。宽表自动识别的数字表头乘以 Numeric multiplier 后就是所选单位的坐标。秒改分钟时可填 0.016666666666666666。带 s 的显式秒表头在分钟模式自动除以 60。手动列映射、长表及 manifest 的数值直接按所选单位使用。暗场和筛选区间随坐标单位设置。重复坐标会报错。缺失或失败的帧保留缺口，跨缺口使用实际间隔。不同实验段应分开处理。

Spectral SD 是拟合目标中每个波长点使用的误差标准差。强度模式按曝光校正后的光强填写，反射率或比值模式使用相应无量纲尺度。当前假设各波长独立同方差。波长密集重采样、相关误差或模型偏差可能改变先验的相对作用。用重复测量与独立参考校准，勿直接把演示值当成所有仪器的默认值。

## 每个参数如何设置

主界面中的层厚、界面 EMA、粗糙度、顶层膜厚分布 σ 和 Scale 按当前启用项自动生成。Fixed 取主界面初值，不参与优化。其余关系均使用主界面的参数边界。Apply 会同步 Fit 勾选状态。

| Relationship | 含义 |
|---|---|
| Independent | 每帧单独估计，无跨帧惩罚 |
| Shared | 联合模式下全序列只拟合一个值 |
| Random walk | 约束相邻值之差，期望变化为零 |
| Linear trend | 围绕线性趋势波动，Rate 可为 auto 或指定数值。正数表示减小，负数表示增长 |
| Smoothness | 惩罚相邻两段斜率之差，需要至少三个有效帧 |

Process SD 越小，关系约束越强。若相邻间隔为 h，Random walk 与 Linear trend 的残差为 (当前值 − 上一值 + Rate × h)/(Process SD × √h)。Random walk 的 Rate 为零。Smoothness 的残差是斜率差除以 Process SD 与相邻间隔平均值平方根之积。Process SD 的单位相应为参数单位或斜率单位除以坐标单位的平方根。两帧时自由趋势可以完全连接两点，单帧不估计速率。

Initial mean 和 Initial SD 只针对第一个有效帧，Initial SD 留空即关闭。初始先验中心不会替代主界面设置的搜索初值。顶层膜厚分布 σ 是光学模型参数，与过程标准差、光谱误差均不同。

## 长序列与结果

Joint window 默认 0。需要限制局部优化规模时可填至少 3 个有效帧，采用半窗重叠、正反向各一遍的近似优化。保留窗口边界上的先验和全局共享变量，仍读入全序列。仅当有效帧数超过窗口大小才启用，结果标注 approximate。优先用 0 作为对照。

输出目录中的 thickness_vs_time.xlsx 包含 Series、Relationships、MAP 和联合求解的 Starts。candidate_ 列是相同光谱单独按最低误差选出的值，rate_ 列是自动估计的全程平均变化率。spectral_score 是光谱残差平方和除以 Spectral SD 的平方，prior_score 是分配给本帧的先验惩罚，两者相加再对帧求和即为总目标。原始 RMSE 不含先验。不同先验尺度下的总目标不应直接比较。兼容字段 time_s 在非秒模式下存储轴坐标，应结合 axis_unit 和 axis_value 使用。

使用 Open Series Results 打开最外层的 thickness_vs_time.csv。图中叉号标注与最终厚度相差超过 0.1 nm 的单帧光谱解。逐帧报告中的 Jacobian 为局部光谱灵敏度。候选阶段保存于 candidates，最终各帧保存在外层 frame 目录。不要把收敛、R² 或平滑趋势作为物理正确性的独立证据。

