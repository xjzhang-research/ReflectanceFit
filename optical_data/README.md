# 离线光学常数

本目录的数据来自 [RefractiveIndex.INFO 数据库快照](https://github.com/polyanskiy/refractiveindex.info-database/tree/e6d15e364f70de1cad8a96a20f75689f2fba8b21/database/data/main)，遵循 [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/)。数据库引用见 [Polyanskiy, Scientific Data (2024)](https://doi.org/10.1038/s41597-023-02898-2)。该声明仅针对数据库资料。程序运行时不访问这些链接。

| Film Stack 选项 | 波长范围 (nm) | 来源及限制 |
|---|---:|---|
| Si / BareSi | 250–1450 | [Green 2008](https://doi.org/10.1016/j.solmat.2008.06.009)，Si/nk/Green-2008.yml，300 K 本征晶硅。同一组光学常数，未添加原生氧化层。 |
| SiO2 | 210–3710 | [Malitson](https://doi.org/10.1364/JOSA.55.001205)，SiO2/nk/Malitson.yml。保留原有熔融石英色散及适用范围，假设 k = 0。 |
| SiO | 240–14000 | [Hass & Salzberg](https://doi.org/10.1364/JOSA.44.000181)，SiO/nk/Hass.yml，图中提取的一氧化硅数据。普通二氧化硅请选 SiO2。 |
| SiN | 310–5504 | [Luke 等](https://doi.org/10.1364/OL.40.004823)，Si3N4/nk/Luke.yml，Si₃N₄ 色散，假设 k = 0。富硅或有吸收的 SiNₓ 薄膜请使用实测表。 |
| aSi | 103.3–2066 | [Pierce & Spicer](https://doi.org/10.1103/PhysRevB.5.3017)，Si/nk/Pierce.yml，非晶硅，数值由 Palik 编著的手册整理。 |
| PolySi_EMA | 250–1450 | 晶硅和非晶硅的 Bruggeman 有效介质估算，范围取两者交集。见下文。 |
| H2O | 200–200000 | [Hale & Querry](https://doi.org/10.1364/AO.12.000555)，H2O/nk/Hale.yml，25 °C 纯液态水。 |

表格使用 wavelength_nm、n、k，复折射率约定为 n + ik。原始波长从 µm 换算为 nm。Hass 的 n、k 原始采样波长不同，取两组节点的并集并分别作线性插值。程序仅对材料常数按波长线性插值，超出数据范围会报错。薄膜与参考结构中未用到的材料不限制波段。

## 多晶硅

[两相有效介质模型的参考文献，式 (5)](https://pmc.ncbi.nlm.nih.gov/articles/PMC8400450/)。程序复用 optics.bruggeman，在介电函数上混合 Green 晶硅和 Pierce 非晶硅。默认晶硅体积分数 0.90 是可编辑的演示假设，并非文献样品的复现或待测样品的标定值。在 Materials / n,k 中调整 c-Si fraction（0 到 1），该值在拟合中保持固定。此体相近似独立于表面粗糙层，没有自动添加 EMA 界面。

若有对应样品的实测 n、k，优先使用 + Material → CSV / Excel，给新材料命名并选入膜层。使用相同预设模拟和反演只验证数值一致性，不能证明该预设适用于具体样品。

## 兼容性

旧 JSON 的 ri_database 标识继续可用。内置表优先按标识读取本目录文件；其他标识仅查找已有本地 nk_cache。找不到时提示选择本地数据。SiN 对应 nitride_luke，PolySi_EMA 对应 polysi_ema 和 crystalline_fraction。旧配置里的同名自定义材料优先保留。BareSi 提供理论光学常数，强度法仍需要实际测得的参考光谱。
