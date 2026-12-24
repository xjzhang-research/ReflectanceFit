# Gaussian Thickness Distribution · 顶层膜厚分布

## 操作

1. 在 03 FILM STACK 选中第 1 层。Bulk 是厚度分布中心 μ（nm），可固定或勾选 Fit，边界限制中心的位置。添加或移动层后，分布始终作用于最靠近空气的第 1 层。
2. 在 04B THICKNESS DISTRIBUTION 勾选 Enable Gaussian Thickness Distribution。它会自动关掉 04 Surface Roughness。重新开启表面粗糙度会关闭膜厚分布。埋藏界面的 EMA 保持原设置。
3. Spread σ nm 的三格依次是初始值、下限和上限，默认 30、0、100 nm。勾选 Fit 优化宽度，取消勾选则固定为初始值。σ = 0 且固定时恢复均匀膜。该设置不增加膜层数或堆叠厚度。
4. Run Fit 后，在 Fit Results Table 查看 Spread σ nm。Fit snapshot JSON 中的 thickness_distribution 记录中心和宽度。Save Configuration 保存输入设置。旧配置默认不启用分布。
5. 固定膜厚比较和 Fixed Scan 使用已拟合的 σ。Profile Scan 在 σ 勾选 Fit 时重新优化它。扫描第 1 层时横轴是 μ。时间序列的 Thickness Evolution、逐帧结果与汇总 CSV / XLSX 会单独列出 thickness_sigma_nm。独立的 diagnostics.py 不拟合，使用配置给定的 σ。

## 计算与限制

- 模型假定各局部区域内的多层膜相干，不同区域之间按反射强度非相干加权。顶层厚度服从非负截断的高斯分布。程序对每个采样厚度调用 optics.reflectance，先平均 R，再应用参考校准和强度比例。实测光谱不作平滑。参考结构不参与样品平均。
- 积分在标准化坐标 [max(−8, −μ/σ), 8] 上重新归一化，用加阶 Gauss–Legendre 积分检查收敛。σ 的含义是分布宽度参数，不是厚度拟合误差。μ 小于 3σ 时会提示截断，分布实际均值和标准差可能偏离输入值。中心的搜索边界不裁剪积分。
- 只有第 1 层膜厚和 σ 两个自由参数时，程序会额外在厚度方向粗扫并卷积均匀模型预测，选一个附加起点。所有结果均由完整积分和原有最小二乘目标精修。多起点不保证唯一解。其他自由参数较多时可打开 Global search，计算时间会增加。
- 04 中的 gaussian 用渐变有效介质模拟界面，仍受底限 ≥ 3 倍最大界面 σ 的限制。04B 的 σ 描述测量光斑内的等效膜厚分布，不能直接当作表面 RMS 粗糙度，也不能单独证明表面出现液滴或破裂。请同时检查参考校准、残差和参数边界。

## 可选 JSON 字段

```json
{
  "thickness_distribution": {
    "enabled": true,
    "mode": "gaussian",
    "sigma_nm": 30,
    "bounds_nm": [0, 100],
    "fit": true
  }
}
```

启用时应将 roughness.mode 设为 none。示例是顶层字段片段。省略 thickness_distribution 等效于关闭。
