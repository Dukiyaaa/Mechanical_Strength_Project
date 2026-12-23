# Step 3 · 候选A随机振动 APDL 激励宏（待用户载入）

文件：`v3_candidateA_random_psd.mac`（v2：纯 ASCII，CRLF，1690 行）
SHA256：`5485ae71eb0b0934ee00c375b5e72f8847ef4e6aa956ecbd50363ebf46981083`

## 用途
ANSYS Mechanical 中文 GUI 的 Random Vibration →插入 没有 PSD Force/PSD Moment；本宏通过随机振动分支下的 Commands (APDL) 使用 MAPDL 原生 nodal-excitation PSD。

## 输入（均来自用户亲自生成的 CSV，seed 202621040214）
- 一个原有轮心远程点 pilot node `28364`（待一次成功求解后核对；来自 Round1_CandidateA_Mech_Files/Modal/ds.dat）。
- 表1 Fx：F1 轴向，全局 −X 为方向，N²/Hz；1,925 行。
- 表2 Fy：F2 径向，全局 +Y 为方向，N²/Hz；1,925 行。
- 表3 Mx：周向力矩 T→绕全局 +X，广义力矩谱 (N·m)²/Hz；1,925 行。
- 三谱独立、均为零均值随机过程；fmin=1.111111110 Hz，fmax=2138.88889 Hz，Δf=fs/3850=1.111111111 Hz。
- 模态20阶；ζ=0.02恒定阻尼（与GUI设置一致）；SPOPT,PSD,20,ON；输出1σ相对位移/加速度及应力响应PSD。

## 用户在GUI里怎么做
1. 确认操作的是 `Round1_CandidateA.mechdb`，已保存。
2. 左侧树点选随机振动下的 `命令(APDL)`。
3. 在左下详情 `文件名` 浏览选择本目录的 `.mac`；若对话框只显示部分后缀，把文件类型改为“所有文件”。
4. 文件状态应显示已找到；`步选择模式`应为“随机振动解决方案”，`目标` Mechanical APDL，`问题求解命令`是。
5. Ctrl+S。把详情截图给助手，先确认文件已关联，不要急着求解。
6. 若确认后才点 随机振动→求解。本次仅助手准备了命令文件，**尚未在ANSYS执行，不代表求解通过或已有结果**。

## 首次试算重点核查（日志）
- 28364 是否被识别为有效pilot / 是否具有 MX 转动自由度；若报0自由度/无参与因子/约束冲突，停止，把 `.out/.err` 尾部发来，不改模型直接重试。
- 是否三条PFACT均成功写psd数据；20阶是否参与；1σ应力是否非零且合理。
- 该路线是频域PSD近似；不能把1σ/PSD直接叫疲劳寿命，也不等价于题面R=0脉冲。后续若要算累计损伤仍需另行做频域疲劳假设并标明。

状态：宏已生成并逐项回读校验（频率/谱值1925点与CSV相对误差0）；未送入ANSYS。


## v2 修订（2026-12-23 10:24首次试算后）
- 用户首次试算的报错“SOLVER模块内部出现错误：常规错误”不是许可证，也不是28364自由度不支持：solve.out 显示 pilot DOF set 为 UX UY UZ ROTX ROTY ROTZ，三条PFACT均成功并给出非零参与因子（Fx表模态10主导；Fy表模态3/5；Mx表模态9主导1.479）。
- 首次宏两个错误：①PFACT后把三个F全清零，导致最终SOLVE没有活动激励，日志“No spectrum solution has been performed … Issue a SOLVE first”；②宏自己带SOLVE/FINISH，与Mechanical外层SOLVER流程冲突（后面外层SOLVE变无效、rst无结果）。
- v2修改：PFACT仍分别隔离方向；PFACT3后恢复 F,28364,FX,-1.0 / FY,+1.0 / MX,+1.0 三条物理激励都有效；删除宏自己的SOLVE、FINISH，由Mechanical外部SOLVE。需要用户在GUI重新导入同一路径刷新命令文本、保存再求解。
- 第一次日志已复制到 Round1_Fatigue/Attempt_Logs/attempt1_20261223_1024/；被替代宏保存在 User_Input/Step3_APDL/attempt1_original_superseded/，请勿再导入旧版。
- v2截至准备时尚未在ANSYS试算成功，不能宣称已出随机响应。
