# NMEA / RTCM 混合日志支持

主入口仍为 gps_delay_analyzer.py，无需转换文件扩展名。UM760A 的混合日志可以直接在 GPS 原始文件输入框选择。

## 导航数据

优先读取校验通过且定位有效的 UBX NAV-PVT；没有有效 NAV-PVT 时，读取校验通过的 NMEA RMC/GGA。RMC 的日期和 UTC 时间转换为 GPS 周内毫秒，包含 GPS−UTC 闰秒偏移，不能把 hhmmss 直接乘以 1000 当作 iTOW。闰秒表包含至 2017-01-01 的历史事件；未来新增闰秒时需要更新。

RMC 提供经纬度、水平速率和可选航向。航向有值时，可由水平速率分解 N/E 速度；GGA 补充海拔和使用卫星数。没有的航向、垂直速度、hAcc、vAcc、sAcc 保留为 NaN，不用零或 HDOP 替代。解析结果仍输出到 analysis_output/<文件名>.pvt.csv，并沿用 100 ms 时间格去重及原始时间列。

当前动态精度需要完整三轴速度，ULog GPS1 身份时钟映射也需要三轴速度与位置匹配；RMC/GGA 无法单独满足。相对精度项目限定 UBX fixType=3，RMC/GGA 无法判定这个条件，因此会明确拒绝，而不擅自把 GGA quality=1 等同于 fixType=3。提供完整导航协议输出后，才能继续接入这些指标。

## 载噪比

载噪比入口优先读取 UBX NAV-SAT / NAV-SVINFO；没有时回退读取通过 CRC24Q 校验的 RTCM MSM4/5/6/7。可在原有“C/N0 载噪比对比”和“统筹项目”中使用。

- UBX：保持原有参与定位卫星统计口径。
- RTCM：按同一历元、同一星座和卫星去重，每颗卫星取各信号中最大的正 C/N0，再对卫星求算术平均；卫星数为有正 C/N0 的观测卫星数。MSM6/7 的 C/N0 分辨率为 0.0625 dB-Hz。
- RTCM 使用 GPS、Galileo、QZSS、SBAS、北斗消息；北斗 BDT 转 GPS 时间加 14 秒并处理周回绕。当前不合并 GLONASS 和 NavIC，以避免在缺少时间上下文时错误对齐。
- RTCM 观测数据无法判断参与定位状态。图例、CSV 和报告明确标注口径；CSV 的 used_satellites 留 NaN，新增 statistics_basis、satellite_count。比较 UBX 与 RTCM 时，两者卫星筛选和信号取值不同，不能直接解释为同口径的性能优劣。

## log_1.log 验证结果

文件头标识 UM760A-02。校验通过的 RMC、GGA 各 872 条，其中各有 841 条有效定位；所有完整 RMC 的航向字段均为空。导航解析得到 841 个历元，缺失三轴速度及 sAcc。

RTCM 载噪比解析接受 3366 帧 MSM，合并后得到 845 个有效观测历元；接受的星座范围见上文。文件末尾不完整消息会跳过。载噪比与导航消息的有效范围可以不同，二者分别解析，不以定位状态过滤原始 RTCM 观测。

运行协议及回归检查：

    python -m unittest discover -s script -p 'test_*.py'
