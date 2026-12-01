# PODAnalysis 使用手册

## 1. 安装与运行

安装 Python 3.10 或更新版本，推荐创建独立 conda 环境：

```powershell
conda create -n GNSS python=3.13
conda activate GNSS
python -m pip install -r requirements.txt
python main.py --config config.example.json
```

将输入文件放入 `data/`，或修改配置的 `input`。所有相对路径以 JSON 所在目录为基准。程序每次分析一台接收机。自动下载星历需要 PATH 中的 `curl`，读取 `.Z` 压缩文件需要 `gzip`。

## 2. 输入文件

程序递归扫描输入目录。至少提供一个观测文件，其余文件按分析需要提供。

| 类型 | 名称与格式 | 用途 |
| --- | --- | --- |
| 观测 | `*.rnx`、`*.YYo`，内容为 RINEX 3.x 观测格式 | 必需，用于观测质量和连续性 |
| 接收机参考轨道 | `*posvel.csv`，或通过 `reference_orbit` 配置 | PDOP 和轨道外符合 |
| 姿态 | `*att.csv` | 姿态角和姿态机动 |
| GNSS 星历 | `*.sp3`、SP3 格式 `.PRE`、RINEX 广播导航 | 卫星位置和 PDOP |
| 解算轨道 | `orbit` 配置匹配的 SP3 格式文件 | 轨道内符合和外符合 |
| 事件 | `maneuvers.csv`、`maneuver_events.csv` 或指定路径 | 用户指定喷气和姿态机动 |

RINEX 类型按文件头识别，`.26o`、`.26O` 也支持 RINEX 3.x。多个同接收机分片按历元、卫星和观测码合并，冲突字段排除并写入日志。文件时间按声明的时标换算，图和 CSV 输出 UTC。

### 2.1 双频观测

分析前按系统、卫星和信号配置筛选，再逐卫星、逐历元检查双频。至少两个不同载波频率，每频都要有同信号的有效伪距和相位，例如 GPS `C1C/L1C` 与 `C2X/L2X`。同频不同跟踪码只算一个频率。双频比例为合格卫星历元数除以筛选前至少一项观测有效的卫星历元数。历元连续性仍使用原始及合并后的完整时间序列。

### 2.2 接收机参考轨道

`*posvel.csv` 需要时间及 ECEF 位置、速度六列。列名大小写不敏感，可带单位或不带单位，位置单位 m，速度单位 m/s：

```csv
日期(UTC),X(m),Y(m),Z(m),Vx(m/s),Vy(m/s),Vz(m/s)
2026-01-01 00:00:00,7000000,0,0,0,7500,0
```

位置和速度列也可写作 `x,y,z,vx,vy,vz`。时间列支持包含 `UTC` 的日期时间、`GPST` 或 `gps_time` 日期时间、`unix` UTC 秒，以及 `gps_week` 与 `gps_second` 周秒。其他列名如 `time` 默认 UTC。GPST 日期时间不带 UTC 时区标记，Unix 支持小数秒。多个时间字段并存时，优先顺序为 UTC、GPST、Unix、GPS 周秒、其他列。

默认查找 `*posvel.csv`。可使用 `"reference_orbit": {"path": "./reference", "pattern": "*.sp3"}` 指定文件或目录，`pattern` 在目录内匹配。参考轨道缺测或时间无法对齐时，PDOP 和外符合记录缺测原因。

### 2.3 姿态

`*att.csv` 至少包含 `UTC,gps_seconds,roll_deg,pitch_deg,yaw_deg`。UTC 为日期时间，`gps_seconds` 为 GPS 历元起算秒数，姿态角单位为度。支持额外列及样例中的 `#` 注释。UTC 与 GPS 秒不一致时记录并使用 UTC。

### 2.4 事件列表

事件 CSV 使用 UTF-8。下例仅示范格式：

```csv
event_type,center_utc,duration_s,direction,thrust_mN
thrust,2026-01-01T01:00:00Z,60,"[1, 0, 0]",38
attitude,2026-01-01T02:00:00Z,,,
```

`event_type` 为 `thrust` 或 `attitude`，`imaging` 归为姿态机动。喷气需要正时长、推力和非零三维方向向量。也可提供 `start_utc` 和 `end_utc` 指定区间。仅提供姿态机动时刻时作为点事件，在质量分析中采用配置的邻域。

可自动识别输入目录中的 `maneuvers.csv`、`maneuver_events.csv`，或用 `maneuver_analysis.events_file` 指定。只要存在用户列表，即使为空或没有落在时间窗的事件，也使用该列表；否则从姿态数据自动识别。

## 3. JSON 配置

必须提供 `input` 和 `output.dir`；其他项可省略。完整模板为 `config.example.json`。

| 参数 | 说明与默认值 |
| --- | --- |
| `input` | 一台接收机的输入目录 |
| `name` | 可选报告名称 |
| `lli` | 保留载波 LLI，默认 `true`。设为 `false` 时读取和合并前忽略 LLI，MW/GF 周跳检测不直接使用 LLI |
| `analysis.system` | 系统列表，如 `["G", "C"]`；空列表为全部 |
| `analysis.exclude_sat` | 排除卫星，如 `["G03"]` |
| `analysis.freq` | 信号列表，如 `["G_1C", "G_2X"]`；空列表为全部 |
| `analysis.timestart`、`analysis.timeend` | 含时区的 ISO 8601，如 `2026-01-01T00:00:00Z`，包含首尾；`null` 不限制 |
| `analysis.arc_missing_epochs` | 连续缺失多少标称历元切弧，默认 `5` |
| `precision.apply_filters` | 质量筛选开关，默认 `true`，LLI 还受顶层 `lli` 控制 |
| `precision.cn0_min_dbhz` | 标准信号强度门限，默认 `41`。明确声明为原始强度的数据跳过该门限 |
| `ephemeris.download` | 自动下载星历，默认 `true`；关闭后仍使用本地和缓存 |
| `ephemeris.timeout_seconds` | 单地址超时秒数，默认 `15` |
| `reference_orbit` | 可选的 `{ "path": "...", "pattern": "..." }` |
| `orbit` | 解算轨道模式数组，如 `["KIN*.PRE", "RED*.PRE"]`；默认空 |
| `orbit_outlier_percent` | 每组比较中剔除最大三维差的百分比，默认 `0.5`，`0` 保留全部 |
| `maneuver_analysis.enabled` | 机动质量分析开关，默认 `true` |
| `maneuver_analysis.window_seconds` | 事件前后窗口，默认各 `900` 秒 |
| `maneuver_analysis.major_only` | 自动识别时只统计主要机动，默认 `true` |
| `maneuver_analysis.events_file` | 可选用户事件 CSV 路径 |
| `maneuver_analysis.point_window_seconds` | 点事件质量分析邻域总长，默认 `120` 秒 |
| `output.dir` | 输出目录 |
| `output.write_csv`、`output.write_png`、`output.write_pdf` | 输出开关，均默认 `true` |
| `comments` | 可选报告备注，支持字符串、字符串数组或按章节命名的对象 |
| `append` | 可选外部图片章节，图片路径相对于 JSON |

Windows JSON 路径可用 `/`，也可将反斜杠写成 `\\`。`lli: false` 应根据输入文件的 LLI 可靠性决定，程序不修改原始文件。

## 4. 轨道和插值

一个 `orbit` 模式对应一组解算轨道分片，组内需要单台航天器位置。内符合对轨道组两两比较，外符合将每组解算轨道与参考轨道比较，三维差为 ECEF 位置差模长。按 `orbit_outlier_percent` 剔除最大差值，数量向下取整；逐历元 CSV 保留原值并标记 `outlier_dropped`。

精密轨道采用最多八点的自适应 Lagrange/Neville 插值，接收机 CSV 轨道采用线性插值。精确命中直接取样，插值要求双侧覆盖且不跨超过两个标称周期的缺口。PDOP 优先使用本地精密星历，再按配置和缓存尝试精密或广播产品；卫星不足四颗、参考位置缺测或几何秩不足时留空并记录原因。

## 5. 输出

| 文件 | 内容 |
| --- | --- |
| `report.pdf`、`report.md` | 图文报告与公式附录 |
| `run.log` | 输入、筛选、冲突、星历来源和分析明细 |
| `continuity_*` | 原始与合并历元间隔、频数和图 |
| `dual_frequency_summary.csv` | 双频卫星历元比例 |
| `fast_*` 与图 | 可见性、收星数、强度、周跳、相位噪声、多路径、CMC、IOD |
| `tracking_arc_*` | 连续跟踪弧长与分布 |
| `precision_direct_*`、`precision_reference_*` | 两种三次差的逐星和信号精度、残差 |
| `pdop_*` | PDOP 状态、时序、星历来源和内插统计 |
| `attitude.*`、`maneuver_*` | 姿态、机动事件和质量统计 |
| `orbit_comparison_*`、轨道差异图 | 内外符合、逐历元结果和统计 |
| `orbit_interpolation_details.csv` | 比较时的插值方法、点数、节点、位置与缺测原因 |

Markdown 和 `run.log` 始终生成，PDF、PNG、CSV 按开关生成。指标和算法数学模型见 [observation_mathematical_models.typ](observation_mathematical_models.typ)。

## 6. 公式附录

程序读取 `tmp/report_formula_appendix-01.png` 和 `tmp/report_formula_appendix-02.png`，不运行 Typst。修改公式时，编辑 `tmp/report_formula_appendix.typ`，单独安装 Typst 和 PDF 渲染工具，从项目根目录执行：

```powershell
typst compile tmp/report_formula_appendix.typ tmp/report_formula_appendix.pdf
pdftoppm -r 220 -png tmp/report_formula_appendix.pdf tmp/report_formula_appendix
```

将生成的两页命名为 `report_formula_appendix-01.png`、`report_formula_appendix-02.png` 并检查排版。完整数学模型可用 `typst compile docs/observation_mathematical_models.typ` 单独编译。

## 7. 常见问题

- **无三次差结果**：检查双频比例、连续四历元、强度门限、LLI 和日志。持续非零的 LLI 会影响精度筛选，可核实来源后配置 `lli`。
- **PDOP 无结果**：检查接收机参考轨道时间覆盖、卫星星历和可用卫星数。查看 `run.log`、`pdop_status.csv`。
- **星历下载慢**：设置 `ephemeris.download` 为 `false`，并提供本地星历或使用已有缓存。
- **缺少公式附录**：检查 `tmp` 中两张 `report_formula_appendix` PNG 是否存在。
- **移植后缺少模块**：在目标 Python 环境安装 `requirements.txt`，并携带程序目录及两张附录 PNG。

运行 `python -m unittest discover -s tests -v` 可执行回归测试。测试用于开发和移植验证，正常分析不需要运行测试。
