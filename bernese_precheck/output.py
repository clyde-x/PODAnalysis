"""Write machine-readable tables and headless figures."""

import csv
import math
from collections import Counter
from contextlib import contextmanager
from io import BytesIO
from statistics import median

from .report import SUMMARY_TABLES

from .timebase import TICKS, utc_datetime, utc_text


class Output:
    def __init__(self, directory, write_csv, write_png, write_pdf=False):
        self.directory = directory
        self.write_csv = write_csv
        self.write_png = write_png
        self.write_pdf = write_pdf
        self.plots_enabled = write_png or write_pdf
        self.summaries = {}
        self.figures = {}
        self.saved_figures = set()
        self.cross_gaps = 0
        self.maneuver_monitor = None
        self.directory.mkdir(parents=True, exist_ok=True)

    def table(self, name, columns, rows):
        if name in SUMMARY_TABLES and name not in self.summaries:
            rows = list(rows)
            self.summaries[name] = rows
        if not self.write_csv:
            return
        target = self.directory / f"{name}.csv"
        with target.open("w", encoding="utf-8-sig", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(columns)
            writer.writerows(
                ("" if isinstance(value, float) and not math.isfinite(value) else value for value in row)
                for row in rows
            )

    def records(self, name, rows, prefix=()):
        if name in SUMMARY_TABLES:
            self.summaries[name] = rows
        if not self.write_csv:
            return
        columns = list(dict.fromkeys([*prefix, *(key for row in rows for key in row)]))
        self.table(name, columns, ([row.get(key) for key in columns] for row in rows))

    @contextmanager
    def figure(self, name, panels=1, panel_height=3.4):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.dates as mdates
        import matplotlib.pyplot as plt

        figure, axes = plt.subplots(panels, 1, squeeze=False, figsize=(12, panel_height * panels), layout="constrained")
        try:
            yield axes[:, 0]
            for axis in axes[:, 0]:
                axis.grid(alpha=0.22)
                if isinstance(axis.xaxis.get_major_locator(), mdates.AutoDateLocator):
                    axis.xaxis.set_major_formatter(mdates.ConciseDateFormatter(axis.xaxis.get_major_locator()))
                    axis.set_xlabel("Time (UTC)")
            if self.write_pdf:
                with BytesIO() as buffer:
                    figure.savefig(buffer, format="png", dpi=150)
                    self.figures[name] = buffer.getvalue()
                if self.write_png:
                    (self.directory / f"{name}.png").write_bytes(self.figures[name])
            elif self.write_png:
                figure.savefig(self.directory / f"{name}.png", dpi=150)
            if self.write_png:
                self.saved_figures.add(name)
        finally:
            plt.close(figure)


def time_series(axis, ticks, values, label=None, scatter=False, limit=15_000, color=None, size=4):
    step = max(1, math.ceil(len(ticks) / limit)) if limit else 1
    # Gaps in observation and orbit series are represented by points.
    x = [utc_datetime(tick) for tick in ticks[::step]]
    y = values[::step]
    if scatter:
        axis.scatter(x, y, label=label, s=size, linewidths=0, color=color)
    else:
        axis.plot(x, y, label=label, lw=0.9, color=color)


def empty_axes(axis):
    axis.text(0.5, 0.5, "No data", ha="center", va="center", transform=axis.transAxes)


def legend(axis):
    if axis.get_legend_handles_labels()[0]:
        axis.legend(loc="best", ncol=2, fontsize="small")


def continuity(observations, out, notes):
    raw = [
        (before, after, str(path), str(path), False)
        for path, times in observations.original.items()
        for before, after in zip(times, times[1:])
    ]
    ordered = list(observations.epochs)
    sources = observations.source_files
    file_labels = {tick: " | ".join(map(str, sorted(paths))) for tick, paths in sources.items()}
    merged = [
        (before, after, file_labels[before], file_labels[after], sources[before].isdisjoint(sources[after]))
        for before, after in zip(ordered, ordered[1:])
    ]
    sequences = {"original": raw, "merged": merged}
    counts = {name: Counter(after - before for before, after, *_ in intervals)
              for name, intervals in sequences.items()}
    out.table(
        "continuity_intervals",
        ("sequence", "previous_utc", "epoch_utc", "interval_seconds", "previous_file", "file", "cross_file"),
        ((name, utc_text(before), utc_text(after), (after - before) / TICKS, left, right, str(cross).lower())
         for name, intervals in sequences.items() for before, after, left, right, cross in intervals),
    )
    out.table(
        "continuity_histogram",
        ("sequence", "interval_seconds", "count", "fraction"),
        ((name, tick / TICKS, count, count / len(sequences[name]))
         for name, bins in counts.items() for tick, count in sorted(bins.items())),
    )
    raw_counts = counts["original"]
    cross_gaps = [(before, after, left, right) for before, after, left, right, cross in merged
                  if cross and after - before > max(observations.epoch_steps[before], observations.epoch_steps[after]) + 1000]
    def longest(name):
        return str(max(counts[name]) / TICKS) + " s" if counts[name] else "无"

    out.cross_gaps = len(cross_gaps)
    notes.extend([
        f"标称间隔 {observations.nominal / TICKS:g} s。原文件最长间隔 {longest('original')}，合并后最长间隔 {longest('merged')}。",
        f"原文件相邻重复 {raw_counts[0]} 次，倒序 {sum(n for dt, n in raw_counts.items() if dt < 0)} 次。",
        f"合并序列跨文件断点 {len(cross_gaps)} 处。",
    ])
    for before, after, left, right in cross_gaps:
        notes.append(f"跨文件断点 {utc_text(before)} → {utc_text(after)}，间隔 {(after-before)/TICKS:g} s。{left} → {right}。")
    if not out.plots_enabled:
        return
    unique_intervals = sorted(set(counts["original"]) | set(counts["merged"]))
    values_all = [interval / TICKS for interval in unique_intervals]
    span = values_all[-1] - values_all[0] if values_all else 0
    padding = 0.06 * span if span else max(0.05 * observations.nominal / TICKS, 1e-7)
    with out.figure("continuity_timeseries", 2) as axes:
        for axis, (name, intervals) in zip(axes, sequences.items()):
            axis.set(title=name.title(), ylabel="Interval (s)")
            if not intervals:
                empty_axes(axis)
                continue
            regular, other = [], []
            for before, after, *_ in intervals:
                target = regular if abs(after - before - observations.epoch_steps[after]) <= 1000 else other
                target.append((after, (after - before) / TICKS))
            for label, group in (("Nominal", regular), ("Other intervals", other)):
                if group:
                    times, seconds = zip(*group)
                    time_series(axis, times, seconds, label, scatter=True, limit=None,
                                size=20 if label == "Other intervals" else 4)
            axis.set_ylim(values_all[0] - padding, values_all[-1] + padding)
            legend(axis)
    spacing = min((b - a for a, b in zip(values_all, values_all[1:])), default=2 * padding)
    with out.figure("continuity_histogram", 2) as axes:
        for axis, (name, bins) in zip(axes, counts.items()):
            axis.set(title=name.title(), xlabel="Interval (s)", ylabel="Count")
            if not bins:
                empty_axes(axis)
                continue
            values, frequencies = zip(*sorted(bins.items()))
            values = [value / TICKS for value in values]
            if len(values_all) <= 30:
                axis.bar(values, frequencies, width=spacing * 0.75)
                if len(values_all) <= 12:
                    axis.set_xticks(values_all)
            else:
                axis.hist(values, bins=60, range=(values_all[0], values_all[-1]), weights=frequencies)
            margin = max(padding, spacing / 2)
            axis.set_xlim(values_all[0] - margin, values_all[-1] + margin)
            if max(frequencies) > 100 * min(frequencies):
                axis.set_yscale("log")


def attitude(records, out, notes, maneuvers=None, event_source=None, xlim=None):
    from .attitude_analysis import detect_maneuvers

    valid = [row for row in records.values() if row is not None]
    out.table("attitude_summary", ("angle", "count", "minimum", "median", "maximum"),
              ((key, len(values), min(values), median(values), max(values))
               for key, values in zip(("Roll", "Pitch", "Yaw"), zip(*valid))))
    notes.append(f"姿态有效历元 {sum(row is not None for row in records.values())} 个。")
    if maneuvers is None:
        maneuvers = detect_maneuvers(records)
        event_source = "detected"
    event_source = event_source or "provided"
    out.records("maneuver_event_source", [{"source": event_source, "events": len(maneuvers)}])
    out.records("attitude_maneuvers", maneuvers,
                ("start_utc", "end_utc", "duration_s", "dominant_axis", "motion", "description", "max_swing_deg",
                 "max_rate_deg_s", "major"))
    out.summaries["attitude_coverage"] = [(sum(row is not None for row in records.values()),)]
    if event_source == "detected":
        notes.append(f"识别姿态变化 {len(maneuvers)} 段，其中较大变化 {sum(row['major'] for row in maneuvers)} 段。"
                     "按展开后的姿态角识别：变化率至少 0.05°/s、角度跨度至少 3°，180 s 内的相邻动作合并，"
                     "前后各补充约 30 s；角度跨度至少 8° 计入报告的主要机动。")
    else:
        notes.append(f"使用用户列表中的 {len(maneuvers)} 个事件，不进行自动识别。")
    for row in maneuvers:
        duration = row.get('duration_s')
        notes.append(f"事件 {row.get('event_type','attitude')}：{row['start_utc']} 至 {row['end_utc']}，"
                     f"时长 {duration if duration is not None else '未提供（点事件）'} s。"
                     f"{row.get('description',row.get('note',''))}")
    out.table("attitude", ("epoch_utc", "roll_deg", "pitch_deg", "yaw_deg"),
              ((utc_text(tick), *(angles or (None,) * 3)) for tick, angles in records.items()))
    if not out.plots_enabled:
        return
    with out.figure("attitude", 3) as axes:
        ticks = list(records)
        for index, (axis, field) in enumerate(zip(axes, ("Roll", "Pitch", "Yaw"))):
            axis.set_ylabel(f"{field} (deg)")
            if records:
                values = [angles[index] if angles else math.nan for angles in records.values()]
                time_series(axis, ticks, values, scatter=True)
            else:
                empty_axes(axis)
            if xlim:
                axis.set_xlim(utc_datetime(xlim[0]), utc_datetime(xlim[1]))

