# GPS 实时载噪比上位机

已安装依赖时，也可以双击本目录的 `start_gps_cno_live.cmd` 启动。

在项目根目录安装依赖并启动：

```powershell
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe script\gps_cno_live.py
```

1. 连接接收机，点击“刷新串口”，选择 COM 口和接收机的实际波特率，点击“打开串口”。串口使用 8N1、无流控，只读接收，不发送接收机配置命令。
2. 接收机必须输出 **UBX NAV-SAT 或 NAV-SVINFO**。仅 NMEA / NAV-PVT 不足以计算本项目的载噪比指标。若无有效数据，界面会提示检查输出协议、波特率和接线。
3. 上图显示参与定位卫星的平均 C/N0，下图显示参与定位、跟踪及有效 C/N0 卫星数。默认显示最近 300 秒，填 0 可显示全部。实时视图会自动缩放，查看静止历史可先关闭串口，再用图下方工具栏缩放。
4. “导出全部曲线数据 CSV”保存全部已接收历元，不受显示范围和屏幕抽样影响；“保存当前曲线 PNG”保存当前范围。导入本工具导出的 CSV 可恢复曲线，也可以导入原始 UBX 二进制日志（`.ubx` / `.log` / `.bin`）。CSV 导入会替换当前数据，失败时保留原数据；连接串口时不允许导入。
5. 关闭串口不清空数据，再次打开会追加记录段。数据暂存在内存，退出前需导出；长时间记录请留意内存并分段导出。

## 与项目算法的一致性

文件分析与串口分析复用 `pylib.cno_analysis.decode_satellites`：校验 UBX 帧、去重卫星、同一历元优先 NAV-SAT，参与定位标志分别取 NAV-SAT flags 的 bit 3 和 NAV-SVINFO flags 的 bit 0。平均 C/N0 只统计参与定位且 C/N0 > 0 的卫星；跟踪数沿用原项目定义，为消息内去重后的卫星条目数（SVINFO 排除未分配通道及编号 0）。

实时记录额外保留参与定位星数为 0 的历元，以显示失锁，平均 C/N0 为 NaN，曲线断开；原项目离线 UBX 导入仍过滤这些历元。横轴为本机单调时钟的接收相对时间，GPS 周内时间 `itow_ms` 和 UTC 接收时间另存 CSV。离线 UBX 导入的横轴则使用 iTOW 相对首历元时间。

CSV 列：`elapsed_s,itow_ms,received_utc,source,tracked_count,used_count,cno_count,mean_cno`。空的有效卫星集合导出为 `nan`，不填零；单位为秒、毫秒和 dB-Hz。
