"""Satellite tracking arcs and constellation duration distributions."""

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from statistics import median
from typing import NamedTuple

from .timebase import TICKS, utc_text

BIN_LIMITS = (10, 30, 60, 100, 300, 500)
BIN_LABELS = ("(0,10]", "(10,30]", "(30,60]", "(60,100]", "(100,300]", "(300,500]", ">500")
PLOT_LABELS = ("0–10", "10–30", "30–60", "60–100", "100–300", "300–500", ">500")
SYSTEM_NAMES = {"G": "GPS", "C": "BDS", "R": "GLONASS", "E": "Galileo", "J": "QZSS", "S": "SBAS", "I": "NavIC"}


class TrackingArc(NamedTuple):
    satellite: str
    start: int
    end: int
    observations: int
    step: int

    @property
    def duration(self):
        return self.end - self.start + self.step


def continuous_arcs(satellite_epochs, epoch_steps, arc_breaks, missing_epochs, satellite_breaks=None):
    """Yield one arc per satellite, including the final sample interval.

    切弧条件包括全局事件断点、相邻历元间隔、采样步长变化，以及该卫星的
    周跳断点（satellite_breaks[satellite] 中的历元）。周跳会重置整周模糊度，
    因此每个周跳历元都是一条模糊度弧段的起点。
    """
    global_breaks = sorted(arc_breaks)
    satellite_breaks = satellite_breaks or {}
    for satellite, times in sorted(satellite_epochs.items()):
        if not times:
            continue
        local = satellite_breaks.get(satellite)
        breaks = sorted(set(global_breaks) | set(local)) if local else global_breaks
        start = previous = times[0]
        step = epoch_steps[start]
        observations = 1
        break_index = bisect_right(breaks, start)
        for tick in times[1:]:
            next_break = bisect_right(breaks, tick, lo=break_index)
            next_step = epoch_steps[tick]
            gap = tick - previous
            if next_break != break_index or next_step != step or gap >= step * (missing_epochs + 1 - 1e-7):
                yield TrackingArc(satellite, start, previous, observations, step)
                start, step, observations = tick, next_step, 0
            previous = tick
            observations += 1
            break_index = next_break
        yield TrackingArc(satellite, start, previous, observations, step)


def tracking_arcs(satellite_epochs, observations, missing_epochs, out, notes, satellite_breaks=None):
    arcs = list(continuous_arcs(satellite_epochs, observations.epoch_steps, observations.arc_breaks,
                                missing_epochs, satellite_breaks))
    out.table(
        "tracking_arcs", ("satellite", "system", "start_utc", "end_utc", "observations", "interval_seconds", "duration_seconds", "bin"),
        ((arc.satellite, arc.satellite[0], utc_text(arc.start), utc_text(arc.end), arc.observations,
          arc.step / TICKS, arc.duration / TICKS, BIN_LABELS[bisect_left(BIN_LIMITS, arc.duration / TICKS)])
         for arc in arcs),
    )
    durations = defaultdict(list)
    for arc in arcs:
        durations[arc.satellite[0]].append(arc.duration / TICKS)
    binned = {system: Counter(bisect_left(BIN_LIMITS, seconds) for seconds in values)
              for system, values in durations.items()}
    out.table("tracking_arc_distribution", ("system", "bin", "arcs", "fraction_of_all_arcs"),
              ((system, label, counts[index], counts[index] / len(arcs))
               for system, counts in binned.items() for index, label in enumerate(BIN_LABELS)))
    out.table("tracking_arc_summary", ("system", "arcs", "median_seconds", "longest_seconds"),
              ((system, len(values), median(values), max(values)) for system, values in durations.items()))
    slip_note = "，并按周跳切分（每条弧段对应一个模糊度参数）" if satellite_breaks else ""
    notes.append(f"跟踪弧段 {len(arcs)} 条：连续缺失至少 {missing_epochs} 个标称历元时切弧{slip_note}。")
    if out.plots_enabled and arcs:
        _plot_distribution(binned, len(arcs), out)


def _plot_distribution(binned, total, out):
    import numpy as np
    from matplotlib.ticker import MaxNLocator

    colors = {"G": "#0072b2", "C": "#cf5800", "R": "#00845e", "E": "#9a4ca2",
              "J": "#865729", "S": "#367183", "I": "#b82b52"}
    systems = sorted(binned, key=lambda system: (system not in ("G", "C"), system != "G", system))
    x = np.arange(len(PLOT_LABELS))
    width = 0.8 / len(systems)
    peak = max(count for counts in binned.values() for count in counts.values())
    with out.figure("tracking_arc_histogram", panel_height=5.0) as (axis,):
        for index, system in enumerate(systems):
            center = x + (index - (len(systems) - 1) / 2) * width
            counts = [binned[system][bucket] for bucket in range(len(x))]
            bars = axis.bar(center, counts, width * .9, color=colors.get(system, f"C{index % 10}"),
                            label=SYSTEM_NAMES.get(system, system), zorder=3)
            for bar, count in zip(bars, counts):
                if count:
                    axis.annotate(f"{count / total:.1%}", (bar.get_x() + bar.get_width() / 2, count),
                                  xytext=(0, 4), textcoords="offset points", ha="center", va="bottom",
                                  rotation=90 if len(systems) > 2 else 0, fontsize=9 if len(systems) <= 2 else 8)
        axis.set_xticks(x, PLOT_LABELS)
        axis.set(xlabel="Continuous tracking arc duration (s)", ylabel="Number of arcs")
        axis.set_ylim(0, peak * (1.28 if len(systems) > 2 else 1.18))
        axis.yaxis.set_major_locator(MaxNLocator(integer=True))
        if len(systems) == 1 and max(binned[systems[0]][0], binned[systems[0]][1]) < 0.8 * peak:
            axis.legend(title="Constellation", loc="upper left")
        else:
            axis.legend(title="Constellation", loc="lower left", bbox_to_anchor=(0, 1.02),
                        ncol=min(len(systems), 4), borderaxespad=0)

