"""PDF and Markdown report template for one receiver's observation-quality results."""

from collections import defaultdict
from contextlib import contextmanager, nullcontext
from datetime import datetime, timedelta
from html import escape
from io import BytesIO
from itertools import groupby
from math import isfinite, sqrt
import os
from pathlib import Path
import re

from .bands import band_label
from .tracking_arcs import SYSTEM_NAMES
from .maneuver_events import EVENT_NAMES

SUMMARY_TABLES = frozenset({
    "dual_frequency_summary",
    "continuity_histogram", "fast_satellite_count_summary", "fast_visibility_summary",
    "fast_signal_strength_summary", "fast_cycle_slips_summary", "cycle_slip_causes",
    "phase_unwrap_summary", "phase_unwrap_status",
    "fast_phase_noise_summary",
    "fast_multipath_summary", "fast_cmc_summary", "fast_iod_summary",
    "precision_direct_signals", "precision_reference_signals",
    "attitude_summary", "pdop_status", "pdop_summary", "pdop_sources", "pdop_interpolation",
    "pdop_source_coverage", "pdop_local_precise_products",
    "satellite_count_distribution", "visibility_strength_summary", "tracking_arc_summary",
    "orbit_comparison_summary", "orbit_comparison_products", "orbit_comparison_inputs",
    "attitude_maneuvers", "attitude_coverage",
    "maneuver_event_source",
    "maneuver_quality_windows", "maneuver_quality_summary", "maneuver_quality_settings",
})


def count(value):
    return f"{int(value):,}"


def number(value, digits=3):
    if value is None or not isfinite(float(value)):
        return "—"
    return f"{value:.{digits}f}"


def timestamp(value):
    return value.replace("T", " ").replace(".0000000Z", "Z").removesuffix("Z") if value else "—"


def _fonts():
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.cidfonts import UnicodeCIDFont
    from reportlab.pdfbase.ttfonts import TTFont, TTFError

    system_fonts = Path(os.environ.get("WINDIR", "C:/Windows")) / "Fonts"
    candidates = [
        (system_fonts / "Deng.ttf", system_fonts / "Dengb.ttf"),
        (system_fonts / "simhei.ttf", system_fonts / "simhei.ttf"),
    ]
    from matplotlib import font_manager
    for item in font_manager.fontManager.ttflist:
        if item.name in {"Noto Sans SC", "Noto Sans CJK SC", "WenQuanYi Zen Hei", "PingFang SC"}:
            candidates.append((Path(item.fname), Path(item.fname)))
    for regular, bold in candidates:
        if not regular.is_file():
            continue
        try:
            pdfmetrics.registerFont(TTFont("ReportChinese", str(regular)))
            pdfmetrics.registerFont(TTFont("ReportChineseBold", str(bold if bold.is_file() else regular)))
            return "ReportChinese", "ReportChineseBold"
        except (TTFError, OSError):
            continue
    pdfmetrics.registerFont(UnicodeCIDFont("STSong-Light"))
    return "STSong-Light", "STSong-Light"


def _pdf_text(value, font_name):
    """Keep mathematical Unicode readable when the CJK font lacks a glyph."""
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont

    font = pdfmetrics.getFont(font_name)
    glyphs = getattr(font.face, 'charToGlyph', None)
    if glyphs is None:
        return escape(str(value))
    text = []
    for missing, characters in groupby(str(value), key=lambda char: ord(char) not in glyphs):
        run = escape(''.join(characters))
        if missing:
            if 'ReportSymbols' not in pdfmetrics.getRegisteredFontNames():
                import matplotlib
                source = Path(matplotlib.get_data_path()) / 'fonts/ttf/DejaVuSans.ttf'
                pdfmetrics.registerFont(TTFont('ReportSymbols', str(source)))
            run = f'<font name="ReportSymbols">{run}</font>'
        text.append(run)
    return ''.join(text)


class PdfLayout:
    def __init__(self, path, receiver, figures):
        from reportlab.lib.colors import HexColor
        from reportlab.lib.enums import TA_CENTER
        from reportlab.lib.pagesizes import A4
        from reportlab.lib.styles import ParagraphStyle
        from reportlab.platypus import SimpleDocTemplate

        self.receiver = receiver
        self.figures = figures
        self.ink = HexColor("#142B3C")
        self.muted = HexColor("#4C6474")
        self.teal = HexColor("#087F82")
        self.rule = HexColor("#DCE7EB")
        self.tint = HexColor("#F0F7F7")
        self.white = HexColor("#FFFFFF")
        font, bold = _fonts()
        self.font = font
        self.bold_font = bold
        self.doc = SimpleDocTemplate(
            str(path), pagesize=A4, leftMargin=45, rightMargin=45,
            topMargin=54, bottomMargin=52, title=f"{receiver} 单接收机定轨前观测质量报告",
            author="Precise Orbit Determination Analysis",
        )
        self.width = self.doc.width - 12  # Frame padding.
        self.story = []
        self.figure_number = 0
        self.styles = {}

        def style(key, size, leading, color, **options):
            self.styles[key] = ParagraphStyle(
                key, fontName=options.pop("fontName", font), fontSize=size, leading=leading,
                textColor=color, wordWrap="CJK", **options,
            )

        style("label", 10, 14, self.teal, fontName=bold, spaceAfter=5, keepWithNext=True)
        style("title", 24, 31, self.ink, fontName=bold, spaceAfter=11, keepWithNext=True)
        style("section", 17, 23, self.ink, fontName=bold, spaceBefore=12, spaceAfter=8, keepWithNext=True)
        style("body", 10, 16, self.ink, spaceAfter=7)
        style("muted", 9, 14, self.muted, spaceAfter=6)
        style("cell", 9, 13, self.ink)
        style("header", 9, 13, self.white, fontName=bold)
        style("caption", 8.5, 13, self.muted, alignment=TA_CENTER, spaceBefore=4, spaceAfter=8)

    def paragraph(self, value, style="body"):
        from reportlab.platypus import Paragraph

        chunks = []
        for text, is_bold in _rich(value):
            font = self.bold_font if is_bold else self.styles[style].fontName
            rendered = _pdf_text(text, font)
            chunks.append(f'<font name="{font}">{rendered}</font>' if is_bold else rendered)
        self.story.append(Paragraph("".join(chunks), self.styles[style]))

    def section(self, title):
        self.paragraph(title, "section")

    def comment(self, value):
        """章节内备注：多行按段落逐条写出，不做任何特殊标记。"""
        if not value:
            return
        for line in str(value).splitlines():
            if line.strip():
                self.paragraph(line.strip())

    def table(self, headers, rows, widths=None):
        from reportlab.platypus import Paragraph, Spacer, Table, TableStyle

        rows = list(rows)
        if not rows:
            self.paragraph("当前筛选范围内无可汇总数据。", "muted")
            return
        style_row = lambda values, style: [Paragraph(_pdf_text(value, self.styles[style].fontName), self.styles[style])
                                           for value in values]
        cells = [style_row(headers, "header")] + [style_row(row, "cell") for row in rows]
        fractions = widths or (1,) * len(headers)
        table = Table(cells, colWidths=[self.width * fraction / sum(fractions) for fraction in fractions],
                      repeatRows=1, hAlign="LEFT")
        table.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), self.ink),
            ("ROWBACKGROUNDS", (0, 1), (-1, -1), [self.white, self.tint]),
            ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
            ("TOPPADDING", (0, 0), (-1, -1), 5),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
            ("LINEBELOW", (0, -1), (-1, -1), 0.45, self.rule),
        ]))
        self.story.extend([table, Spacer(1, 8)])

    def image(self, name, caption, max_height=220, keep_with_caption=True, width_fraction=None):
        data = self.figures.get(name)
        if not data:
            return
        from reportlab.platypus import Image, KeepTogether, Paragraph

        image = Image(BytesIO(data))
        if width_fraction is not None:
            # Fixed share of the physical page width: multi-panel figures are
            # no longer shrunk by the height cap, and never exceed the frame.
            target = min(self.doc.pagesize[0] * width_fraction, self.width)
            scale = target / image.imageWidth
        else:
            scale = min(self.width / image.imageWidth, max_height / image.imageHeight)
        image.drawWidth = image.imageWidth * scale
        image.drawHeight = image.imageHeight * scale
        self.figure_number = FIGURE_NUMBERS.get(name, self.figure_number + 1)
        label = Paragraph(_pdf_text(f"图 {self.figure_number}  {caption}", self.font), self.styles["caption"])
        pieces = [image, label]
        self.story.extend([KeepTogether(pieces)] if keep_with_caption else pieces)

    @contextmanager
    def group(self, keep):
        from reportlab.platypus import KeepTogether

        start = len(self.story)
        yield
        if keep:
            self.story[start:] = [KeepTogether(self.story[start:])]

    def build(self):
        def page(canvas, document):
            width, height = document.pagesize
            canvas.setStrokeColor(self.rule)
            canvas.line(45, height - 39, width - 45, height - 39)
            canvas.line(45, 38, width - 45, 38)
            canvas.setFillColor(self.muted)
            canvas.setFont(self.font, 9)
            canvas.drawString(45, height - 30, "Precise Orbit Determination Analysis")
            canvas.drawRightString(width - 45, height - 30, self.receiver[:48])
            canvas.drawString(45, 24, "星载 GNSS 观测质量")
            canvas.drawRightString(width - 45, 24, str(document.page))

        self.doc.build(self.story, onFirstPage=page, onLaterPages=page)

    def appendix(self, name, title):
        from reportlab.platypus import Image, PageBreak

        self.story.append(PageBreak())
        self.section(title)
        picture = Image(BytesIO(self.figures[name]))
        scale = min(self.width / picture.imageWidth, 640 / picture.imageHeight)
        picture.drawWidth = picture.imageWidth * scale
        picture.drawHeight = picture.imageHeight * scale
        self.story.append(picture)


_MARKDOWN_SPECIAL = re.compile(r"([\\\x60*_\[\]<>|])")


def _md(value):
    return _MARKDOWN_SPECIAL.sub(r"\\\1", " ".join(str(value).splitlines()))


class MarkdownLayout:
    def __init__(self, figures, appendix_paths=None):
        self.figures = figures
        self.appendix_paths = appendix_paths or {}
        self.figure_number = 0
        self.blocks = []

    def paragraph(self, value, style="body"):
        prefix = {"title": "# ", "section": "## "}.get(style, "")
        text = "".join(f"**{_md(part)}**" if is_bold else _md(part) for part, is_bold in _rich(value))
        self.blocks.append(prefix + text)

    def section(self, title):
        self.paragraph(title, "section")

    def comment(self, value):
        if not value:
            return
        for line in str(value).splitlines():
            if line.strip():
                self.paragraph(line.strip())

    def table(self, headers, rows, widths=None):
        rows = list(rows)
        if not rows:
            self.paragraph("当前筛选范围内无可汇总数据。")
            return
        lines = ["| " + " | ".join(map(_md, row)) + " |"
                 for row in (headers, ["---"] * len(headers), *rows)]
        self.blocks.append("\n".join(lines))

    def image(self, name, caption, max_height=220, keep_with_caption=True, width_fraction=None):
        self.figure_number = FIGURE_NUMBERS.get(name, self.figure_number + 1)
        label = f"图 {self.figure_number}  {_md(caption)}"
        if name in self.figures:
            self.blocks.append(f"![{label}](./{name}.png)")
        elif name in self.appendix_paths:
            self.blocks.append(f"![{label}]({self.appendix_paths[name]})")
        self.blocks.append(label)

    def group(self, keep):
        return nullcontext()

    def build(self):
        return "\n\n".join(self.blocks) + "\n"

    def appendix(self, name, title):
        self.section(title)
        target = self.appendix_paths.get(name, f"./{name}.png")
        self.blocks.append(f"![{_md(title)}]({target})")


# 图片编号按报告模板固定，不随出现顺序递增。
FIGURE_NUMBERS = {
    "continuity_timeseries": 1, "continuity_histogram": 2,
    "satellite_count": 3, "satellite_count_histogram": 4,
    "visibility_signal_strength": 6, "signal_strength": 7,
    "cycle_slips": 8, "phase_unwrap": 9, "tracking_arc_histogram": 10,
    "phase_noise": 11, "multipath": 12, "cmc": 13, "iod": 14,
    "precision_direct_residuals": 15, "precision_reference_residuals": 16,
    "pdop_timeseries": 17, "attitude": 18, "satellite_count_maneuvers": 19,
    "orbit_internal_3d": 20, "orbit_external_3d": 21,
}


def _rich(value):
    """按 ** 标记拆分文本为 (片段, 是否粗体)。"""
    parts = re.split(r"(\*\*.*?\*\*)", str(value))
    return [(part[2:-2], True) if part.startswith("**") and part.endswith("**") else (part, False)
            for part in parts if part]


def _parse_markdown_table(text):
    """把 Markdown 表格字符串解析为 (表头, 数据行)。"""
    lines = [line.strip() for line in str(text).splitlines() if line.strip()]
    if len(lines) < 2:
        raise ValueError("append 表格至少需要表头和分隔行。")
    cells = []
    for line in lines:
        stripped = line.strip().strip("|")
        cells.append([item.strip() for item in stripped.split("|")])
    header, separator = cells[0], cells[1]
    if not all(re.fullmatch(r":?-{3,}:?", item) for item in separator):
        raise ValueError("append 表格第二行必须为 --- 分隔行。")
    if len(separator) != len(header):
        raise ValueError("append 表格分隔行列数与表头不一致。")
    return header, [row for row in cells[2:] if len(row) == len(header)]


SOURCE_LABELS = {
    "local_precise": "本地精密星历", "code_final": "CODE 最终产品", "code_rapid": "CODE 快速产品",
    "local_broadcast": "本地广播星历", "downloaded_broadcast": "广播星历（下载或缓存）", "unavailable": "卫星位置不可用",
    "receiver": "接收机参考轨道",
}
FAST_METRICS = (
    ("phase_noise", "GF 相位噪声", "m"), ("multipath", "多路径", "m"),
    ("cmc", "CMC 差分", "m"), ("iod", "电离层延迟变化率", "m/s"),
)


def _overview(layout, meta, tables):
    layout.paragraph("GNSS精密定轨分析报告", "title")
    layout.section("GNSS 观测质量概述")
    layout.paragraph(meta.get("name") or meta["receiver"])
    layout.paragraph(
        f"共{count(meta['observation_files'])}个观测文件，时间范围：{timestamp(meta['first'])} 至 "
        f"{timestamp(meta['last'])}，{count(meta['epochs'])} 个唯一历元，{count(meta['duplicates'])} 条重复历元。"
        f"接收机有效参考轨道 {count(meta['orbit_points'])} 点。"
    )
    layout.paragraph(f"系统 {meta['systems']}  /  信号 {meta['frequencies']} / 卫星排除 {meta['excluded']}")
    average = next((mean for system, mean, *_ in tables.get("fast_satellite_count_summary", []) if system == "ALL"), None)
    findings = []
    dual = next((row for row in tables.get("dual_frequency_summary", []) if row["system"] == "ALL"), None)
    if dual and dual["fraction"] is not None:
        findings.append(f"双频观测保留比例 {dual['fraction']:.2%}")
    if average is not None:
        findings.append(f"平均双频收星数 {average:.2f} 颗")
    if findings:
        layout.paragraph("。".join(findings) + "。")
    layout.section("历元连续性")
    original = {float(step): int(n) for name, step, n, _ in tables.get("continuity_histogram", []) if name == "original"}
    merged = {float(step): int(n) for name, step, n, _ in tables.get("continuity_histogram", []) if name == "merged"}
    layout.paragraph(
        f"标称采样间隔 {meta['nominal']:g} s。原文件有 {sum(n for step, n in original.items() if step < 0):,} 次倒序"
        f"和 {original.get(0, 0):,} 次相邻重复。合并后最长间隔为 "
        f"{f'{max(merged):g} s' if merged else '无数据'}，跨文件断点 {meta['cross_gaps']:,} 处。"
    )
    steps = sorted(set(original) | set(merged))
    shown = steps if len(steps) <= 10 else sorted(
        sorted(steps, key=lambda step: -(original.get(step, 0) + merged.get(step, 0)))[:9]
    )
    total_merged = sum(merged.values())
    rows = [(f"{step:g}", count(original.get(step, 0)), count(merged.get(step, 0)),
             f"{merged.get(step, 0) / total_merged:.3%}" if merged else "—") for step in shown]
    if len(shown) < len(steps):
        other = set(steps) - set(shown)
        rows.append(("其余", count(sum(original.get(step, 0) for step in other)),
                     count(sum(merged.get(step, 0) for step in other)),
                     f"{sum(merged.get(step, 0) for step in other) / total_merged:.3%}" if merged else "—"))
    layout.table(("间隔 (s)", "原文件次数", "合并后次数", "合并后占比"), rows)
    if meta["assumed_time_origin"]:
        layout.paragraph("输入 RINEX 头注明观测起算历元为导出时的假定值，实际定轨前需确认这一时间基准。", "muted")
    if steps:
        layout.image("continuity_timeseries", "原始与合并序列的相邻历元间隔", 173)
        layout.image("continuity_histogram", "相邻历元间隔频数", 173)


def _fast(layout, tables, arc_missing_epochs, comments=None):
    layout.section("收星质量")
    dual = tables.get("dual_frequency_summary", [])
    if dual:
        layout.paragraph("**双频收星：**以下收星数及观测分析仅使用双频伪距和载波相位的合格卫星。")
        layout.table(("系统", "筛选前卫星历元", "双频卫星历元", "双频比例"),
                     ((row['system'], count(row['satellite_epochs']), count(row['dual_satellite_epochs']),
                       f"{row['fraction']:.2%}" if row['fraction'] is not None else "—") for row in dual))
    layout.paragraph("**收星数：**收星数如下：")
    layout.table(("系统", "平均收星数", "最少", "最多", ">5 颗历元占比"),
                 ((system, number(mean, 2), count(low), count(high), f"{above5:.2%}")
                  for system, mean, low, high, above5 in tables.get("fast_satellite_count_summary", [])))
    if tables.get("fast_satellite_count_summary"):
        layout.image("satellite_count", "分系统双频收星数时序", 145)
    distribution = [(satellites, fraction) for system, satellites, _, fraction
                    in tables.get("satellite_count_distribution", []) if system == "ALL"]
    if distribution:
        peak = max(fraction for _, fraction in distribution)
        modes = "、".join(str(satellites) for satellites, fraction in distribution if fraction == peak)
        layout.paragraph(f"合计收星数中，{modes} 颗最常见，各占 {peak:.2%}。统计包含零收星历元。")
        layout.image("satellite_count_histogram", "逐历元双频收星数分布", 155)

    slips = tables.get("fast_cycle_slips_summary", [])
    if slips:
        samples, events = sum(row[1] for row in slips), sum(row[2] for row in slips)
        layout.paragraph(f"**周跳检测：**联合使用 MW 与 GF 组合，识别失锁及相位跳变。共检查 {count(samples)} 个卫星历元，"
                         f"检测到 {count(events)} 次周跳。逐星周跳间隔指标为该星参与检测的历元数除以周跳次数，"
                         "间隔越长说明跟踪性能越好。")
        layout.image("cycle_slips", "逐星周跳间隔指标", 138)
        causes = tables.get("cycle_slip_causes", [])
        if causes:
            layout.table(("系统", "MW 标记", "GF 标记", "合计", "MW 占比"),
                         ((system, count(mw), count(gf), count(total),
                           f"{ratio:.2%}" if ratio is not None else "—")
                          for system, mw, gf, total, ratio in causes))
    else:
        layout.paragraph("缺少可供 TurboEdit 使用的连续双频观测。", "muted")

    arc_summary = tables.get("tracking_arc_summary", [])
    if arc_summary:
        layout.paragraph("**载波相位弧段统计：**按周跳切分弧段，每条弧段对应一个模糊度参数；"
                         "同时按失锁标志、采样步长变化和连续缺失切分。弧段越长、长弧段数量越多，则载波相位模糊度固定效果更好。")
        layout.table(("星座", "弧段数", "中位弧长 (s)", "最长弧段 (s)"),
                     ((SYSTEM_NAMES.get(system, system), count(n), number(typical, 2), number(longest, 2))
                      for system, n, typical, longest in arc_summary))
        layout.image("tracking_arc_histogram", "各星座连续跟踪弧长分布", 215)

    matched = tables.get("visibility_strength_summary", [])
    if matched or tables.get("fast_signal_strength_summary"):
        layout.paragraph("**信号强度：**着色图按同一卫星、同一信号和同一历元匹配强度。色标沿用观测源单位。")
        layout.table(("系统／频段", "单位", "有效样本", "平均强度"),
                     ((band_label(system, code), unit, count(n), number(mean, 2))
                      for system, code, unit, n, mean in tables.get("fast_signal_strength_summary", [])))
    if matched:
        layout.image("visibility_signal_strength", "按信号强度着色的卫星可见性", 300, width_fraction=0.8)
    if tables.get("fast_signal_strength_summary"):
        layout.image("signal_strength", "按信号汇总的强度分布", 138)

    unwrap = tables.get("phase_unwrap_status", [])
    if unwrap and unwrap[0][1]:
        total, bad, fraction, satellites, epochs_n, removed = unwrap[0]
        layout.paragraph(
            f"**其他异常：**原始观测中载波相位存在解包异常：接收机将解包失败的观测置为默认值 -1 cycle。"
            f"共检出 {count(bad)}/{count(total)} 个（{fraction:.3%}），涉及 {count(satellites)} 颗卫星、"
            f"{count(epochs_n)} 个历元。这些占位值不是真实相位观测，已在双频筛选前剔除，"
            "不参与后续周跳、噪声、多路径、CMC、IOD、精度与 PDOP 统计。"
        )
        rows = [(f"{system} {band}", count(total_n), count(bad_n),
                 f"{ratio:.3%}" if ratio is not None else "—", count(n_sat), count(n_epoch))
                for system, band, total_n, bad_n, ratio, n_sat, n_epoch
                in tables.get("phase_unwrap_summary", [])]
        layout.table(("系统／频段", "载波观测数", "默认值 -1 数", "占比", "涉及卫星", "涉及历元"), rows)
        layout.image("phase_unwrap", "载波相位解包异常（默认值 -1）统计", 230)

    if isinstance(comments, dict):
        layout.comment(comments.get("收星质量"))

    layout.section("组合诊断")
    layout.paragraph("对观测数据计算GF组合相位噪声、伪距多路径、CMC差分、电离层延迟变化率。"
                     "其中GF相位噪声反映双频相位的高频波动；多路径组合主要反映码多路径及噪声；"
                     "CMC 差分用于观察码相位不一致和伪距突变；电离层延迟变化率 IOD 反映电离层延迟随时间的变化。"
                     "核心公式统一见末尾附录。")
    rows = []
    for key, name, unit in FAST_METRICS:
        pooled = defaultdict(lambda: [0, 0.0])
        for sat, code, n, rms in tables.get(f"fast_{key}_summary", []):
            if n and isfinite(rms):
                group = pooled[sat[0], code]
                group[0] += n
                group[1] += n * rms**2
        if not pooled:
            rows.append((name, "—", unit, "0", "—"))
        for (system, code), (n, squares) in sorted(pooled.items()):
            rows.append((name, band_label(system, code), unit, count(n), number(sqrt(squares / n), 5)))
    layout.table(("指标", "系统／频段", "单位", "有效样本", "总体 RMS"), rows, (1.4, 1, 0.7, 1, 1))
    for key, name, _ in FAST_METRICS:
        if tables.get(f"fast_{key}_summary"):
            layout.image(key, f"{name}时序", 185, width_fraction=0.8)

    if isinstance(comments, dict):
        layout.comment(comments.get("组合诊断"))


def _precision(layout, meta, tables):
    layout.section("观测精度")
    layout.paragraph("使用高次差法（三次差）估计伪距和载波相关的观测精度。直接三次差抑制观测的平滑趋势，"
                     "参考星三次差进一步削弱接收机公共项。剔除异常值，总体 STD 由同信号各星保留残差合并计算，"
                     "伪距单位是 米m、载波相位单位是 周cycle。")
    rows = []
    spread = defaultdict(list)
    for key, label in (("direct", "直接三次差"), ("reference", "参考星三次差")):
        for row in tables.get(f"precision_{key}_signals", []):
            if isfinite(row["pooled_std"]):
                spread[row["kind"]].append(row["pooled_std"])
            rows.append((label, row["signal"], "伪距" if row["kind"] == "pseudorange" else "载波",
                         f"{number(row['pooled_std'], 5)} {row['unit']}", count(row["residual_count"])))
    layout.table(("方法", "频段", "观测量", "总体 STD", "保留残差数"), rows, (1.2, 1.1, 0.75, 1.2, 1))
    ranges = [f"{label}总体 STD 为 {min(spread[kind]):.4g} 至 {max(spread[kind]):.4g} {unit}"
              for kind, label, unit in (("pseudorange", "伪距", "m"), ("carrier_phase", "载波相位", "cycle"))
              if spread[kind]]
    if ranges:
        layout.paragraph("。".join(ranges) + "。")
    if tables.get("precision_direct_signals"):
        layout.image("precision_direct_residuals", "直接三次差归一化残差", 185, width_fraction=0.8)
    if tables.get("precision_reference_signals"):
        layout.image("precision_reference_residuals", "参考星三次差归一化残差", 185, width_fraction=0.8)


def _geometry(layout, meta, tables):
    layout.section("PDOP分析")
    layout.paragraph("PDOP 描述卫星空间几何对观测误差的放大程度，越小表示几何条件越好。PDOP计算方法见附录。")
    solutions = tables.get("pdop_summary", [])
    sources = tables.get("pdop_sources", [])
    if not solutions:
        message = "当前观测范围没有有效 PDOP。"
        if sources and all(source == "unavailable" for source, _ in sources):
            message += "没有匹配到可用的 GNSS 卫星星历。"
        if not meta["download"]:
            message += "本次关闭自动星历下载。"
        elif meta["download_failures"]:
            message += "自动下载记录见 run.log。"
        layout.paragraph(message)
    if solutions:
        layout.table(("系统", "有效历元", "平均 PDOP", "中位数", "P95"),
                     ((system, count(n), number(mean), number(median), number(p95))
                      for system, n, mean, median, p95 in solutions))
        combined = next((row for row in solutions if row[0] == "ALL"), None)
        if combined and combined[2] > combined[4]:
            layout.paragraph("合计均值高于 P95，少量较高的 PDOP 值抬高了均值。", "muted")
        layout.image("pdop_timeseries", "有效 PDOP 时序与合计 P95", 155)
    coverage = tables.get("pdop_source_coverage", [])
    used = [(source, n) for source, n, *_ in (coverage or sources) if n and source != "unavailable"]
    if used:
        precise = {"local_precise", "code_final", "code_rapid"}
        broadcast = {"local_broadcast", "downloaded_broadcast"}
        kinds = {source for source, _ in used}
        if kinds & precise and kinds & broadcast:
            ephemeris = "精密星历与广播星历混合"
        elif kinds & precise:
            ephemeris = "精密星历"
        elif kinds & broadcast:
            ephemeris = "广播星历"
        else:
            ephemeris = "、".join(SOURCE_LABELS.get(source, source) for source in sorted(kinds))
        detail = "，".join(f"{SOURCE_LABELS.get(source, source)} {count(n)} 个卫星历元" for source, n in used)
        layout.paragraph(f"本次 PDOP 计算使用{ephemeris}作为卫星位置来源：{detail}。")
    elif not solutions:
        layout.paragraph("本次未取得可用于 PDOP 计算的卫星位置星历。")
    if solutions and meta["download_failures"] and any(source == "unavailable" for source, _ in sources):
        layout.paragraph("部分卫星位置未覆盖，自动下载明细见 run.log。", "muted")


def _attitude(layout, tables, comments=None):
    events = tables.get("attitude_maneuvers", [])
    coverage = tables.get("attitude_coverage")
    has_angles = bool(coverage and coverage[0][0]) if coverage is not None else bool(tables.get("attitude_summary"))
    major = [row for row in events if row["major"]]
    source = tables.get("maneuver_event_source", [])
    supplied = bool(source and source[0]["source"] == "provided")
    settings = tables.get("maneuver_quality_settings", [])
    with layout.group(keep=True):
        layout.section("姿态机动")
        if supplied:
            counts = [f"{label} {sum(row.get('event_type')==kind for row in events)} 次"
                      for kind,label in EVENT_NAMES.items() if any(row.get('event_type')==kind for row in events)]
            layout.paragraph("采用用户事件列表：" + ("、".join(counts) or "当前时间窗无事件") + "。")
        elif events:
            layout.paragraph(f"根据 Roll、Pitch、Yaw 时序识别到 {len(events)} 段明显姿态变化，"
                             f"其中 {len(major)} 段幅度较大。")
        elif has_angles:
            layout.paragraph("分析时段内姿态总体平稳，未见明显机动。")
        else:
            layout.paragraph("分析时段内无有效姿态记录。")
        # 姿态时序与收星数两图采用相同宽度并共用观测时段 xlim，便于横向对齐时间轴。
        attitude_width = 0.8
        if has_angles:
            layout.image("attitude", "Roll、Pitch、Yaw 的姿态变化时序", 345, width_fraction=attitude_width)
        if settings:
            markers = []
            if settings[0].get("thrust_events"):
                markers.append("蓝色阴影为喷气时段")
            if settings[0].get("attitude_events"):
                markers.append("洋红线为姿态机动时刻")
            caption = "双频收星数与机动" if markers else "双频收星数时序"
            if markers:
                caption += "（" + "，".join(markers) + "）"
            layout.image("satellite_count_maneuvers", caption, 190, width_fraction=attitude_width)
        if isinstance(comments, dict):
            layout.comment(comments.get("姿态机动"))


def _orbits(layout, tables, comments=None):
    products = tables.get("orbit_comparison_products", [])
    summaries = tables.get("orbit_comparison_summary", [])
    unavailable = tables.get("orbit_comparison_inputs", [])
    if not (products or summaries or unavailable):
        return
    layout.section("定轨精度分析")
    layout.paragraph(f"产生{count(len(products))}组精密轨道如下表。对定轨精度进行内符合和外符合分析，"
                     "内符合为各组轨道两两比较，外符合为各组轨道分别与参考轨道比较。"
                     "三维差异为 ECEF 坐标系下位置差的模长，单位 m。")
    if products:
        layout.table(("轨道", "文件", "标识", "采样 (s)", "有效点"),
                     ((row["orbit"], Path(row["file"]).name, row["satellite"],
                       number(row["sample_interval_s"], 3), count(row["samples"])) for row in products),
                     (0.65, 2, 0.5, 0.6, 0.65))
    if unavailable:
        labels = {"no_matches": "无匹配文件", "invalid_solution": "无有效的单航天器轨道"}
        layout.table(("轨道", "模式", "状态"),
                     ((row["orbit"], row["pattern"], labels[row["status"]]) for row in unavailable))
    if not summaries:
        return
    layout.paragraph(f"每组按三维差值从大到小剔除对齐成功历元的 {summaries[0]['outlier_percent']:g}%，"
                     "剔除数向下取整。图和统计使用保留点。")
    labels = {"valid": "有效", "empty_window": "时间窗内无历元", "no_common_coverage": "无可对齐位置"}

    def display_time(value):
        if not value:
            return "—"
        instant = datetime.fromisoformat(value.removesuffix("Z")) + timedelta(microseconds=500)
        return instant.isoformat(sep=" ", timespec="milliseconds")

    for kind, title in (("internal", "内符合"), ("external", "外符合")):
        selected = [row for row in summaries if row["kind"] == kind]
        if not selected:
            continue
        with layout.group(keep=True):
            layout.paragraph(f"**{title}**")
            if kind == "internal":
                name_of = lambda row: f"{row['orbit']} vs {row['reference']}"
            else:
                name_of = lambda row: row["orbit"]
            layout.table(("比较", "保留 / 待比较历元", "剔除点数", "三维 RMS (m)", "平均差 (m)", "P95 (m)", "最大差 (m)"),
                         ((name_of(row), f"{row['count']:,} / {row['candidate_count']:,}",
                           count(row["outlier_count"]), number(row["rmse_3d_m"]), number(row["mean_3d_m"]),
                           number(row["p95_3d_m"]), number(row["max_3d_m"])) for row in selected), (1.6, 1.2, .7, 1, 1, 1, 1))
        if kind == "internal":
            layout.table(("比较", "状态", "首个有效历元 (UTC)", "末个有效历元 (UTC)", "参考轨道插值点"),
                         ((name_of(row), labels[row["status"]],
                           display_time(row["first_utc"]), display_time(row["last_utc"]),
                           count(row["reference_interpolated"])) for row in selected), (1.5, 0.8, 1.6, 1.6, 0.8))
        layout.image(f"orbit_{kind}_3d", f"{title}三维位置差异时序", 190)
    if isinstance(comments, dict):
        layout.comment(comments.get("定轨精度分析"))


COMMENT_CHAPTERS = ("GNSS 观测质量概述", "历元连续性", "收星质量", "组合诊断",
                    "观测精度", "PDOP分析", "姿态机动", "定轨精度分析")


def _chapter_comment(layout, metadata, chapter):
    """在匹配章节结尾写出对应备注；报告不跟踪已匹配项，由 _notes 统一兜底。"""
    comments = metadata.get("comments") if metadata else None
    if isinstance(comments, dict):
        layout.comment(comments.get(chapter))


def _notes(layout, metadata):
    """末尾“注”：仅放未匹配到任何章节的备注。"""
    comments = (metadata or {}).get("comments")
    if isinstance(comments, dict):
        lines = [str(value).strip() for key, value in comments.items()
                 if key not in COMMENT_CHAPTERS and str(value).strip()]
    else:
        if isinstance(comments, str):
            comments = [comments]
        lines = [str(item).strip() for item in (comments or []) if str(item).strip()]
    if not lines:
        return
    layout.section("注")
    for line in lines:
        layout.comment(line)


def _external_sections(layout, metadata):
    """渲染配置中的外部章节：按 title 建节，按 arrangement 顺序组织文本/图片/表格。"""
    sections = (metadata or {}).get("append") or []
    for section in sections:
        layout.section(section["title"])
        for key in section["arrangement"]:
            item = section[key]
            if key.startswith("img"):
                layout.image(item["name"], item.get("caption", ""))
            elif key.startswith("table"):
                header, rows = _parse_markdown_table(item)
                layout.table(header, rows)
            else:
                layout.comment(item)


def _compose(layout, metadata, tables, appendices=()):
    _overview(layout, metadata, tables)
    _fast(layout, tables, metadata.get("arc_missing_epochs", 5), metadata.get("comments"))
    _precision(layout, metadata, tables)
    _chapter_comment(layout, metadata, "观测精度")
    _geometry(layout, metadata, tables)
    _chapter_comment(layout, metadata, "PDOP分析")
    _attitude(layout, tables, metadata.get("comments"))
    _orbits(layout, tables, metadata.get("comments"))
    _notes(layout, metadata)
    _external_sections(layout, metadata)
    for index, name in enumerate(appendices, 1):
        layout.appendix(name, f"附录：核心算法与公式（{index}/{len(appendices)}）")


def write_reports(out, metadata):
    # These images are prepared separately; runtime never invokes a compiler.
    assets = sorted((Path(__file__).resolve().parents[1] / "tmp").glob("report_formula_appendix-[0-9][0-9].png"))
    if not assets:
        raise FileNotFoundError("缺少预制公式附录图片：tmp/report_formula_appendix-01.png。请随项目复制 tmp 中的附录图片。")
    appendices, appendix_paths = [], {}
    for asset in assets:
        name = asset.stem
        data = asset.read_bytes()
        if out.write_pdf:
            out.figures[name] = data
        if out.write_png:
            (out.directory / asset.name).write_bytes(data)
            out.saved_figures.add(name)
            appendix_paths[name] = f"./{asset.name}"
        else:
            try:
                appendix_paths[name] = Path(os.path.relpath(asset, out.directory)).as_posix()
            except ValueError:
                # Different Windows drives have no relative path between them.
                appendix_paths[name] = asset.as_posix()
        appendices.append(name)

    # 外部章节图片：注册到 figures（PDF）并复制到输出目录（Markdown 引用）。
    for index, section in enumerate(metadata.get("append") or []):
        for key in section["arrangement"]:
            if not key.startswith("img"):
                continue
            item = section[key]
            source = item["path"]
            data = source.read_bytes()
            name = f"append_{index + 1}_{key}"
            if out.write_pdf:
                out.figures[name] = data
            if out.write_png:
                target = out.directory / f"{name}.png"
                target.write_bytes(data)
                out.saved_figures.add(name)
                appendix_paths[name] = f"./{name}.png"
            else:
                try:
                    appendix_paths[name] = Path(os.path.relpath(source, out.directory)).as_posix()
                except ValueError:
                    appendix_paths[name] = source.as_posix()
            item["name"] = name

    markdown = MarkdownLayout(out.saved_figures, appendix_paths)
    _compose(markdown, metadata, out.summaries, appendices)
    (out.directory / "report.md").write_text(markdown.build(), encoding="utf-8")

    if not out.write_pdf:
        return
    pdf = PdfLayout(out.directory / "report.pdf", metadata["receiver"], out.figures)
    _compose(pdf, metadata, out.summaries, appendices)
    pdf.build()


def require_pdf_dependency():
    try:
        from reportlab import platypus  # noqa: F401
    except ImportError as error:
        raise ValueError("生成 PDF 需要 ReportLab，请在 GNSS 环境安装 requirements.txt。") from error
