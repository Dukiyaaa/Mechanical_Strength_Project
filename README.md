# Mechanical_Strength_Project

机械强度大作业：F1 赛车车轮快拆结构的设计、轻量化、静强度校核与随机振动疲劳分析。

> **最终状态（2026-12-23）：第二轮 R2 已完成并封版，不再改 CAD、不再重算，也不再有第三轮。**

## 最终交付导航

- **最终 CAD：** `SW/Round2/车轮_R2.SLDPRT`、`车轴_R2.SLDPRT`、`装配体_R2.SLDASM`、`装配体_R2_final.STEP`。
  - 车轮：轮毂/右端大盘内侧根部整圈 **R10圆角**；车轴：尾端同心 **Ø40×深300 mm盲孔**，总长仍500 mm。
  - 螺母、平键不另改，仍由第一轮自建件引用。
- **最终 ANSYS：** `ANSYS/Round2_WheelR10.mechdb`。大型 `*_Mech_Files` 求解工作区不入 Git，本机保留；最终证据与结构化数据见下。
- **最终结果与原图：** [ANSYS/Round2_Final/](ANSYS/Round2_Final/)
  - [final_results.json](ANSYS/Round2_Final/final_results.json)：数值、单位、质量、警告与局限的机读版本。
  - [R1_vs_R2_final_comparison.csv](ANSYS/Round2_Final/R1_vs_R2_final_comparison.csv)：第一轮最终（候选A，200阶）与第二轮最终R2对照。
  - [Final_Modal_200_frequencies.csv](ANSYS/Round2_Final/Final_Modal_200_frequencies.csv)：R2最终200阶固有频率。
  - `ANSYS/Round2_Final/Native_Screenshots/`：用户发送的7张原始ANSYS结果截图（仅转存PNG，未改云图/数值），`manifest.json`记录哈希。
- **第一轮资料：** [ANSYS/Round1_Fatigue/](ANSYS/Round1_Fatigue/)，其中 [Mode_Sensitivity.md](ANSYS/Round1_Fatigue/Mode_Sensitivity.md) 为20/40/80/120/160/200阶收敛研究；最终统计取200阶。`AI_Calculation/`仅为早期离线筛查，不是ANSYS原生结果。
- `SW/`根目录v3是与第一轮对应的自建基准；`mytest`早期过程稿不在最终仓库数据范围。AI旧v2及AI重绘/重生成汇报图不作为最终证据。

## 最终R2结果摘要

统一载荷：轮心远力 `Fx=−58.96771 kN，Fy=+91.39961 kN`，绕X力矩 `Mx=+414.787155 N·m`；轴尾固定，五个默认键合接触，阻尼比2%，随机振动200阶模态。模型无真实螺旋牙型、预紧或摩擦，材料及S–N为ANSYS库近似，属课程条件性预测而非试验认证。

| 指标 | 第一轮最终：候选A（200阶） | 最终R2 | R2相对R1 |
|---|---:|---:|---:|
| 非车轮质量 | 27.594399 kg | **22.234057 kg** | **−5.360342 kg（−19.43%）** |
| 总质量 | 56.079974 kg | **50.782982 kg** | −5.296992 kg（−9.45%） |
| 静力P95最大von-Mises应力 | 1032.331 MPa | **1119.008 MPa** | +8.40% |
| 静力最大PEEQ | 0 | **0** | 均无塑性 |
| 静力名义屈服安全系数（1634 MPa） | 1.5828 | **1.4602** | −7.75% |
| 随机振动1σ最大等效应力 | 260.42 MPa | **248.71 MPa** | −4.50% |
| 随机振动疲劳最小寿命（Steinberg） | 56,374 s | **14,554 s** | **−74.18%** |
| 寿命换算（90 s/圈） | 626.38圈 | **161.71圈** | −74.18% |
| 每圈最大Miner损伤 | 1.5965×10⁻³ | **6.1837×10⁻³** | ×3.873 |

- R2总变形6.6575 mm；车轮常驻材料库近似值为屈服1634 MPa/抗拉1764 MPa，静力仍在线弹性范围。
- R2疲劳寿命14,554 s＝4.0428 h＝161.71圈（90 s/圈）。按78圈最长赛程累计损伤约0.4823＜1，寿命约为78圈的2.07倍，按该简化模型可预测完赛，但疲劳裕度较第一轮明显下降。
