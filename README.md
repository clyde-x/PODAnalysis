# PODAnalysis

PODAnalysis 对单台 GNSS 接收机的 RINEX 观测进行精密定轨前检查。它汇总观测连续性、双频可用性、周跳、信号质量、三次差观测精度和 PDOP，也可结合姿态事件及解算轨道开展对比。

## 安装与运行

需要 Python 3.10 或更新版本。以下示例使用 conda 环境：

```powershell
conda create -n GNSS python=3.13
conda activate GNSS
python -m pip install -r requirements.txt
```

将一台接收机的输入文件放到 `data/`，复制并编辑 `config.example.json` 后运行：

```powershell
python main.py --config config.example.json
```

`input` 和 `output.dir` 等路径相对于 JSON 文件所在目录解析。入口只接收 `--config`。输出默认写入 `output/`，包括 `report.pdf`、`report.md`、`run.log` 和诊断图表。完整的输入字段、示例、配置、结果解读与常见问题见 [使用手册](docs/USER_GUIDE.md)。

## 主要功能

- 合并同一接收机的 RINEX 3.x 观测分片，检查原始及合并后的历元间隔。
- 按同星同历元的码、相位双频完整性筛选，统计双频保留比例、收星数和跟踪弧长。
- 输出信号强度、MW/GF 周跳、GF 相位噪声、多路径、CMC 和电离层延迟变化率。
- 用直接三次差和参考星三次差评估观测精度。
- 使用接收机参考轨道与本地或下载的卫星星历计算 PDOP。
- 支持姿态机动与喷气事件，以及多组解算轨道的三维内、外符合检验。

## 文件与数学说明

| 路径 | 内容 |
| --- | --- |
| `main.py`、`bernese_precheck/` | 命令入口和分析程序 |
| `config.example.json` | 可复制的配置模板 |
| `docs/USER_GUIDE.md` | 输入格式、配置和输出说明 |
| `docs/observation_mathematical_models.typ` | 指标与算法的 Typst 数学模型原文 |
| `tmp/report_formula_appendix.typ` | 报告两页公式附录的 Typst 源文件 |
| `tmp/report_formula_appendix-01.png`、`-02.png` | 报告生成时读取的附录图片 |
| `tests/` | 不依赖真实用户数据的回归测试 |

运行项目只需要预制附录 PNG，无需安装 Typst。需要修改附录时，先单独编译 Typst 源文件并更新两张 PNG；详细步骤见使用手册。输入数据与运行输出应自行准备，仓库通过 `.gitignore` 忽略本地数据和结果。

## 测试

```powershell
python -m unittest discover -s tests -v
```

测试覆盖双频筛选、相位噪声、跟踪弧、轨道比较、机动质量和报告附录。测试不随每次分析自动运行，用于验证修改或移植后的行为。

## 许可

项目包含第三方移植代码，相关许可证和版权声明见 [LICENSE-FAST.txt](LICENSE-FAST.txt) 与 [LICENSE-RTKLIB.txt](LICENSE-RTKLIB.txt)。
