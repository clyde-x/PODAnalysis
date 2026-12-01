# BerneseRinexAnalysis

单接收机 RINEX 观测质量、观测精度与 PDOP 分析。

```powershell
conda activate GNSS
python -m pip install -r requirements.txt
python main.py --config config.example.json
```

配置中 `input`、`output.dir` 路径以 JSON 所在目录为基准。请自行准备输入文件，至少包含 RINEX 3.x 观测文件。支持 `.rnx`、`.YYo`，同目录可提供 `*posvel.csv`、`*att.csv`、SP3 精密星历及广播星历。轨道解算产品通过 `orbit` 数组指定匹配模式。启用下载时需要 PATH 中的 curl，读取 `.Z` 文件需要 gzip。

报告附录使用 `tmp/report_formula_appendix-01.png` 和 `tmp/report_formula_appendix-02.png`，需要保留。该目录中只包含报告生成必需的预制资源。

本项目包含第三方移植代码，相关许可见 LICENSE-FAST.txt 和 LICENSE-RTKLIB.txt。

运行测试：`python -m unittest discover -s tests -v`。输入数据和分析结果未包含在仓库中。
