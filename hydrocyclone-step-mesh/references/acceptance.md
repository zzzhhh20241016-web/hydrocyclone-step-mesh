# 工具调用与验收

在支持的客户端发现实际工具后依次使用 check_setup、inspect_reference、plan_mesh。缺少工具时走本地脚本。不要把计划当成实际网格。

- generate_mesh(mode="baseline") 返回 job_id。用 mesh_status(job_id=...) 查询直到结束，丢失编号可用 list_jobs。避免重复提交，取消时用 stop_after_case。
- 基准通过后，可用 generate_mesh(mode="optimize",a_max=7,b_max=7,max_hex=220000,min_j=0.339236,max_below05=8)。这是两条边399–1008与399–1349从5节点起的9组局部搜索，max_hex 控制预算，不能指定精确目标。按用户要求替换门槛。只有 completed 并核对结果后接受。partial、failed、stopped、interrupted 不视为完成；no_acceptable_mesh 明确报告无合格方案。
- 原始参考为204230个六面体、212082个节点、15322个边界四边形，入口40、溢流734、末端沉砂2054。原始最小角点归一化Jacobian约0.3392362，1%分位约0.86994，低于0.5有8个，集中于 x≈37.2、y≈120.34、z≈188至246 mm。仅基准复现比较原面数，加密后检查边界覆盖和开口面积。
- 先排除非正角点、面连接和开口异常。独立检查只覆盖这些项目及传入数量和质量门槛。另查 ICEM 负体积、投影及 Fluent 正交质量、偏斜度和尺度。角点指标与内置 Determinant、正交质量不同。缺数据写未验证。若用户要求最小值0.5，传 --min-j 0.5 --max-bad 0。默认目标偏差3%为试算假设。优先最大化最小值，再减少低质量数、提高1%分位、减小目标偏差。不同规模同时报告比例，避免只比绝对个数。
- 初筛后根据 worst.csv 坐标定位，先调局部间距和增长率，再考虑 O-grid 尺度和内部顶点。每次回到完整网格验证，固定几何边界，保留旧方案。独立规划器只调 GRID；其他操作需有对应功能的 ICEM 脚本或工具。
- 遇到 candidate.blk 缺失先查看 icem.log、steps.log、failed.flag 和诊断包。无 START 查启动器、路径及许可；RESTORE 查模板配对；SAVE BLOCKING 查命令和目录权限；PREMESH 查关联和拓扑；WRITE UNS 查文件布局及写出结果。确认 done.flag 和两个非空文件，不用固定睡眠代替完成信号。超时后先确认旧进程是否仍在运行。不要伪造完成标志。
