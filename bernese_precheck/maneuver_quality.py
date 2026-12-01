"""Compare quality in quiet-before, maneuver and quiet-after windows."""

from collections import defaultdict
from dataclasses import dataclass
from math import sqrt

import numpy as np

from .timebase import TICKS, config_ticks, utc_datetime, utc_text
from .maneuver_events import EVENT_NAMES

PHASES = ("before", "during", "after")
MATCHED = {"strength", "slips", "phase_noise", "multipath", "cmc", "iod"}
METRICS = {
    "satellites": "平均收星数", "strength": "信号强度", "slips": "周跳率",
    "phase_noise": "GF 相位噪声 RMS", "multipath": "多路径 RMS", "cmc": "CMC 差分 RMS",
    "iod": "IOD RMS",
    "pdop": "PDOP", "orbit_internal": "轨道内符合 RMS", "orbit_external": "轨道外符合 RMS",
    "orbit_availability": "轨道可用率",
}


@dataclass
class Moments:
    count: int = 0
    total: float = 0.0
    squares: float = 0.0

    def add(self, values):
        self.count += len(values)
        self.total += float(np.sum(values))
        self.squares += float(values @ values)


def statistic(metric, mean, square):
    if metric == "slips":
        return mean * 1000
    if metric in {"phase_noise", "multipath", "cmc", "iod", "orbit_internal", "orbit_external"}:
        return sqrt(max(0.0, square))
    return mean


def metric_label(metric, signal):
    return f"{METRICS[metric]} · {signal}"


class ManeuverQuality:
    def __init__(self, events, window_seconds=900, major_only=True, first=None, last=None, point_window_seconds=120):
        self.window_seconds = window_seconds
        self.major_only = major_only
        self.point_window_seconds = point_window_seconds
        self.axis_limits = (first, last) if first is not None and last is not None else None
        self.windows = []
        def interval(event):
            if event.get('point_event'):
                center = config_ticks(event['center_utc'])
                half = round(point_window_seconds*TICKS/2)
                return center-half, center+half
            return config_ticks(event['start_utc']), config_ticks(event['end_utc'])
        ordered = sorted(events, key=lambda row:interval(row)[0])
        for index, event in enumerate(ordered):
            if major_only and not event["major"]:
                continue
            start, end = interval(event)
            before = start-round(window_seconds*TICKS)
            after = end+round(window_seconds*TICKS)+1
            if index:
                before = max(before, interval(ordered[index-1])[1]+1)
            if index+1 < len(ordered):
                after = min(after, interval(ordered[index+1])[0])
            bounds = [(before, start), (start, end+1), (end+1, after)]
            if first is not None:
                bounds = [(max(a, first), b) for a, b in bounds]
            if last is not None:
                bounds = [(a, min(b, last+1)) for a, b in bounds]
            self.windows.append((event, [(a, max(a, b)) for a, b in bounds]))
        self.groups = defaultdict(lambda: defaultdict(Moments))
        self.availability = {}
        self.satellite_series = {}

    def add_orbit_availability(self, signal, step, ticks, values):
        if not len(ticks) or step <= 0:
            return
        ticks = np.asarray(ticks, dtype=np.int64)
        valid = np.isfinite(values)
        if valid.ndim > 1:
            valid = valid.all(axis=1)
        anchor = int(ticks[0])
        for index, (_, bounds) in enumerate(self.windows):
            for phase, (start, stop) in zip(PHASES, bounds):
                expected = max(0, (stop-1-anchor)//step-(start-anchor+step-1)//step+1)
                if not expected:
                    continue
                left, right = np.searchsorted(ticks, (start, stop))
                available = int(np.sum(valid[left:right]))
                fraction = min(100.0, 100.0*available/expected)
                self.groups[index, phase, "orbit_availability", signal, "%"][""].add(np.array([fraction]))
                self.availability[index, phase, signal] = (available, expected)

    def add_series(self, metric, signal, unit, member, ticks, values):
        if metric == "satellites":
            self.satellite_series[signal] = (list(ticks), list(values))
        if not self.windows or not len(ticks):
            return
        ticks = np.asarray(ticks, dtype=np.int64)
        values = np.asarray(values, dtype=float)
        if len(ticks) != len(values):
            raise ValueError("机动分析的时刻与数值长度不一致。")
        if np.any(np.diff(ticks) < 0):
            order = np.argsort(ticks)
            ticks, values = ticks[order], values[order]
        for event_index, (_, bounds) in enumerate(self.windows):
            for phase, (start, stop) in zip(PHASES, bounds):
                left, right = np.searchsorted(ticks, (start, stop))
                if right <= left:
                    continue
                samples = values[left:right]
                samples = samples[np.isfinite(samples)]
                if len(samples):
                    self.groups[event_index, phase, metric, signal, unit][member].add(samples)

    def results(self):
        rows, pooled = [], defaultdict(list)
        combinations = sorted({(index, metric, signal, unit)
                               for index, _, metric, signal, unit in self.groups})
        for index, metric, signal, unit in combinations:
            event, bounds = self.windows[index]
            phase_groups = [self.groups.get((index, phase, metric, signal, unit), {}) for phase in PHASES]
            common = set.intersection(*(set(group) for group in phase_groups))
            comparison = []
            for phase, (start, stop), groups in zip(PHASES, bounds, phase_groups):
                n = sum(item.count for item in groups.values())
                value = statistic(metric, sum(item.total for item in groups.values())/n,
                                  sum(item.squares for item in groups.values())/n) if n else None
                matched = None
                if common:
                    # Same satellites/signals, equal member weights in every phase.
                    mean = float(np.mean([groups[member].total/groups[member].count for member in common]))
                    square = float(np.mean([groups[member].squares/groups[member].count for member in common]))
                    matched = statistic(metric, mean, square)
                selected = matched if metric in MATCHED else value
                comparison.append(selected)
                rows.append({
                    "event_id": index+1, "start_utc": event["start_utc"], "end_utc": event["end_utc"],
                    "event_type": event.get("event_type","attitude"), "source": event.get("source","detected"),
                    "center_utc": event.get("center_utc"), "point_event": event.get("point_event",False),
                    "phase": phase, "window_start_utc": utc_text(start), "window_stop_exclusive_utc": utc_text(stop),
                    "window_seconds": (stop-start)/TICKS, "metric": metric, "signal": signal, "unit": unit,
                    "sample_count": n, "value": value, "comparison_value": selected,
                    "common_satellites": len(common) if metric in MATCHED else None,
                    "matched_samples": sum(groups[member].count for member in common),
                })
                if metric == "orbit_availability":
                    available, expected = self.availability.get((index, phase, signal), (0, 0))
                    rows[-1].update(available_positions=available, expected_positions=expected)
            if all(value is not None for value in comparison):
                pooled[metric, signal, unit, event.get("event_type","attitude")].append((index+1, *comparison))
        summaries = []
        for (metric, signal, unit, kind), values in sorted(pooled.items()):
            aggregate = np.mean if metric == "orbit_availability" else np.median
            stage = aggregate(np.array(values)[:, 1:], axis=0)
            before, during, after = map(float, stage)
            summaries.append({
                "metric": metric, "signal": signal, "unit": unit, "events": len(values),
                "event_type": kind,
                "aggregation": "mean" if metric == "orbit_availability" else "median",
                "before": before, "during": during, "after": after,
                "during_delta": during-before, "after_delta": after-before,
                "during_ratio": during/before if before else None,
                "after_ratio": after/before if before else None,
            })
        return rows, summaries

    def finish(self, out, notes):
        rows, summaries = self.results()
        out.records("maneuver_quality_windows", rows,
                    ("event_id", "start_utc", "end_utc", "phase", "metric", "signal", "unit"))
        out.records("maneuver_quality_summary", summaries,
                    ("metric", "signal", "unit", "events", "before", "during", "after"))
        info = {"events": len(self.windows), "window_seconds": self.window_seconds, "major_only": self.major_only,
                "point_window_seconds": self.point_window_seconds,
                "provided": any(event.get("source")=="provided" for event,_ in self.windows)}
        for kind in EVENT_NAMES:
            info[f"{kind}_events"] = sum(event.get("event_type","attitude")==kind for event,_ in self.windows)
        out.records("maneuver_quality_settings", [info])
        selection = "用户提供的事件" if info['provided'] else ("主要机动" if self.major_only else "全部机动")
        notes.append(f"事件前后各取 {self.window_seconds:g} s，分析 {len(self.windows)} 个{selection}；"
                     "基准窗口避开相邻事件，事件阶段包含首尾历元。")
        notes.append("强度、周跳和噪声使用三个阶段共有的卫星与信号，逐星等权比较。"
                     "周跳率按每千个合格观测计算，各次机动等权汇总；轨道可用率取均值，其他指标取中位数。")
        notes.append(f"喷气与姿态机动分别汇总，成像时刻归入姿态机动；仅提供时刻的点事件采用前后各 {self.point_window_seconds/2:g} s "
                     "的质量分析邻域，邻域不是实际机动时长。")
        notes.append("轨道可用性按每条解算轨道自身的有效位置计算，不依赖其他轨道或参考 CSV。"
                     "预期位置数按声明采样周期计算。收星数图以蓝色阴影标出喷气点火区间，"
                     "红色竖线标出姿态机动中心时刻，不标注起始时间文字。")
        for index, (event, bounds) in enumerate(self.windows, 1):
            notes.append(f"事件 {index}（{EVENT_NAMES.get(event.get('event_type','attitude'))}）："
                         f"{event['start_utc']} 至 {event['end_utc']}。")
            for phase, (start, stop) in zip(PHASES, bounds):
                notes.append(f"机动 {index} {phase} 窗口 [{utc_text(start)}, {utc_text(stop)})，"
                             f"实际 {(stop-start)/TICKS:g} s。")
        for row in summaries:
            notes.append(f"{EVENT_NAMES[row['event_type']]} {metric_label(row['metric'], row['signal'])}：前 {row['before']:.6g}，"
                         f"中 {row['during']:.6g}，后 {row['after']:.6g} {row['unit']}；{row['events']} 段。")
        for row in rows:
            notes.append(f"机动 {row['event_id']} {row['phase']} {metric_label(row['metric'], row['signal'])}："
                         f"比较值 {row['comparison_value']} {row['unit']}，全部样本值 {row['value']}，"
                         f"样本 {row['sample_count']}，共有卫星 {row['common_satellites']}，"
                         f"匹配样本 {row['matched_samples']}。"
                         + (f" 有效轨道位置 {row['available_positions']}/{row['expected_positions']}。"
                            if 'available_positions' in row else ''))
        if out.plots_enabled and self.satellite_series:
            self.plot_satellite_count(out)

    def plot_satellite_count(self, out):
        from .output import legend, time_series
        with out.figure("satellite_count_maneuvers") as (axis,):
            axis.set_ylabel("Dual-frequency satellites")
            for signal, (ticks, values) in self.satellite_series.items():
                time_series(axis, ticks, values, signal)
            labels = set()
            for event, _ in self.windows:
                if event.get('event_type') == 'thrust':
                    axis.axvspan(utc_datetime(config_ticks(event['start_utc'])),
                                 utc_datetime(config_ticks(event['end_utc'])),
                                 color='blue', alpha=.18, linewidth=0,
                                 label='Thrust interval' if 'thrust' not in labels else None, zorder=0)
                    labels.add('thrust')
                    continue
                tick = (config_ticks(event['center_utc']) if event.get('center_utc') else
                        (config_ticks(event['start_utc'])+config_ticks(event['end_utc']))//2)
                axis.axvline(utc_datetime(tick), color="#E83E8C", lw=2.2, alpha=1.0, zorder=3,
                             label="Attitude maneuver" if 'attitude' not in labels else None)
                labels.add('attitude')
            if self.axis_limits:
                axis.set_xlim(utc_datetime(self.axis_limits[0]), utc_datetime(self.axis_limits[1]))
            legend(axis)
