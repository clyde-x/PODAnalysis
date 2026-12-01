"""FAST and ObsPrecision adapters for the shared observation stream."""

from collections import Counter, defaultdict
from itertools import chain
from math import isfinite, sqrt
from statistics import fmean, pstdev

import numpy as np

from .bands import band
from .inputs import obs_value
from .output import empty_axes, legend, time_series
from .timebase import TICKS, utc_datetime, utc_text
from .tracking_arcs import tracking_arcs
from .vendor.CMC import CMC
from .vendor.IOD import IOD
from .vendor.cycleSlip import turboedit
from .vendor.multipath import multipath
from .vendor.noise import phaseNoise
from .vendor.precision_direct import evaluate_direct
from .vendor.precision_reference import evaluate_reference, summarize_by_signal


def raw_strength_epochs(observations):
    return {
        tick: all(observations.raw_strength[path] for path in files)
        for tick, files in observations.source_files.items()
    }


def fast_quality(epochs, observations, out, notes, arc_missing_epochs=5):
    types = defaultdict(dict)
    satellite_epochs = defaultdict(list)
    visible = defaultdict(list)
    strengths = defaultdict(lambda: ([], []))
    by_system = defaultdict(Counter)
    for row in out.summaries.get("dual_frequency_summary", []):
        if row["system"] != "ALL":
            by_system[row["system"]]  # Retain zero counts for fully rejected systems.

    for tick, satellites in epochs.items():
        for sat, record in satellites.items():
            system = sat[0]
            if not any(obs_value(value) is not None for value in record.values()):
                continue
            satellite_epochs[sat].append(tick)
            by_system[system][tick] += 1
            for code, value in record.items():
                if obs_value(value) is None:
                    continue
                types[system][code] = None
                if code.startswith("L"):
                    visible[sat, code].append(tick)
                if code.startswith("S"):
                    unit = value[1] if isinstance(value, tuple) else "dB-Hz"
                    times, values = strengths[sat, code, unit]
                    times.append(tick)
                    values.append(obs_value(value))

    systems = sorted(by_system)
    counts = {system: [by_system[system][tick] for tick in epochs] for system in systems}
    counts["ALL"] = [sum(by_system[system][tick] for system in systems) for tick in epochs]
    monitor = out.maneuver_monitor
    if monitor is not None:
        for system, values in counts.items():
            monitor.add_series("satellites", system, "satellites", "", list(epochs), values)
        for (sat, code, unit), (times, values) in strengths.items():
            monitor.add_series("strength", f"{sat[0]} {code}", unit, sat, times, values)
    satellite_summary = [(system, fmean(series), min(series), max(series),
                          sum(1 for n in series if n > 5) / len(series))
                         for system, series in counts.items() if series]
    out.table("fast_satellite_count", ("epoch_utc", *counts),
              ((utc_text(tick), *values) for tick, values in zip(epochs, zip(*counts.values()))))
    out.table("fast_satellite_count_summary", ("system", "mean", "min", "max", "above_5"),
              satellite_summary)
    notes.extend(f"{system} 卫星数平均 {mean:.2f}，范围 {low}–{high}，>5 颗历元占比 {above5:.2%}。"
                 for system, mean, low, high, above5 in satellite_summary)
    out.table("fast_visibility", ("epoch_utc", "satellite", "observation"),
              ((utc_text(tick), sat, code) for (sat, code), ticks in sorted(visible.items()) for tick in ticks))
    out.table("fast_signal_strength", ("epoch_utc", "satellite", "observation", "unit", "value"),
              ((utc_text(tick), sat, code, unit, value)
               for (sat, code, unit), (times, values) in sorted(strengths.items()) for tick, value in zip(times, values)))
    out.table("fast_visibility_summary", ("satellite", "observation", "count"),
              ((sat, code, len(ticks)) for (sat, code), ticks in sorted(visible.items())))
    pooled_strength = defaultdict(list)
    for (sat, code, unit), (_, values) in strengths.items():
        pooled_strength[sat[0], code, unit].append(values)
    strength_rows = [
        (system, code, unit, sum(map(len, groups)), fmean(chain.from_iterable(groups)))
        for (system, code, unit), groups in sorted(pooled_strength.items())
    ]
    out.table("fast_signal_strength_summary", ("system", "observation", "unit", "count", "mean"), strength_rows)
    distribution = [
        (system, satellites, n, n / len(values))
        for system, values in counts.items()
        for satellites, n in sorted(Counter(values).items())
    ]
    out.table("satellite_count_distribution", ("system", "satellite_count", "epochs", "fraction"), distribution)

    matched_strength = _match_visible_strength(visible, strengths)
    out.table("visibility_strength_summary", ("system", "observation", "unit", "matched_satellite_epochs"),
              ((*key, sum(len(values) for _, values in series.values()))
               for key, series in sorted(matched_strength.items())))
    if out.plots_enabled:
        _plot_basic(epochs, counts, visible, pooled_strength, out)
        if distribution:
            _plot_count_distribution(distribution, out)
        if matched_strength:
            _plot_visible_strength(matched_strength, out)

    data = {
        tick: {sat: {code: obs_value(value) for code, value in record.items()}
               for sat, record in satellites.items()}
        for tick, satellites in epochs.items()
    }
    ordered_types = {}
    for system, codes in types.items():
        candidates = dict.fromkeys([*observations.obs_types.get(system, {}), *codes])
        ordered_types[system] = [code for code in candidates if code in codes]
    header = {"OBS TYPES": ordered_types, "prn": sorted(satellite_epochs)}
    steps = {tick: value / TICKS for tick, value in observations.epoch_steps.items()}
    args = (header, data, satellite_epochs, steps, observations.arc_breaks)
    slips, cause_data = turboedit(*args, with_cause=True)
    slip_summary = []
    slip_breaks = defaultdict(set)
    for satellites in slips.values():
        for sat, (times, flags) in sorted(satellites.items()):
            count = sum(flags)
            slip_summary.append((sat, len(times), count, len(times) / count if count else 0))
            # 每个周跳历元都是模糊度弧段的切分点。
            for tick, flag in zip(times, flags):
                if flag:
                    slip_breaks[sat].add(tick)
            if monitor is not None:
                monitor.add_series("slips", sat[0], "slips/1000", sat, times, flags)
    out.table("fast_cycle_slips", ("epoch_utc", "satellite", "cycle_slip"),
              ((utc_text(tick), sat, flag) for satellites in slips.values()
               for sat, (times, flags) in satellites.items() for tick, flag in zip(times, flags)))
    out.table("fast_cycle_slips_summary", ("satellite", "samples", "slips", "fast_csr"), slip_summary)
    cause_rows = []
    for system, tally in sorted(cause_data.items()):
        mw, gf = tally["MW"], tally["GF"]
        cause_rows.append((system, mw, gf, mw + gf,
                           mw / (mw + gf) if mw + gf else None))
    total_mw = sum(row[1] for row in cause_rows)
    total_gf = sum(row[2] for row in cause_rows)
    cause_rows.append(("ALL", total_mw, total_gf, total_mw + total_gf,
                       total_mw / (total_mw + total_gf) if total_mw + total_gf else None))
    out.table("cycle_slip_causes",
              ("系统", "MW 标记", "GF 标记", "合计", "MW 占比"), cause_rows)
    notes.append(f"周跳触发原因：MW {count_text(total_mw)} 次、GF {count_text(total_gf)} 次。")
    notes.append(f"FAST 周跳检测覆盖 {len(slip_summary)} 颗卫星，检测到 {sum(row[2] for row in slip_summary)} 次。")
    if not slip_summary:
        notes.append("周跳分析无有效的双频码和载波组合。")
    if out.plots_enabled:
        with out.figure("cycle_slips") as (axis,):
            axis.set_ylabel("Epochs per cycle slip")
            if slip_summary:
                axis.bar([row[0] for row in slip_summary], [row[3] for row in slip_summary])
                axis.tick_params(axis="x", labelrotation=45)
            else:
                empty_axes(axis)

    # 弧段按周跳切分：周跳重置整周模糊度，每条弧段对应一个模糊度参数。
    tracking_arcs(satellite_epochs, observations, arc_missing_epochs, out, notes, slip_breaks)

    metrics = (
        ("phase_noise", phaseNoise, "phaseNoise", "GF phase-noise estimate (m)"),
        ("multipath", multipath, "mp", "Multipath (m)"),
        ("cmc", CMC, "cmc", "CMC difference (m)"),
        ("iod", IOD, "iod", "Ionospheric variation (m/s)"),
    )
    for name, calculate, value_key, label in metrics:
        result = calculate(*args)
        series = {
            (sat, code): (data["epoch"], data[value_key])
            for satellites in result.values() for sat, bands in satellites.items()
            for code, data in bands.items() if data["epoch"]
        }
        summary = [(sat, code, len(values), sqrt(fmean(value * value for value in values)))
                   for (sat, code), (_, values) in sorted(series.items())]
        if monitor is not None:
            for (sat, code), (times, values) in series.items():
                monitor.add_series(name, f"{sat[0]} {code}", "m/s" if name == "iod" else "m", sat, times, values)
        out.table(f"fast_{name}_summary", ("satellite", "observation", "count", "rms"), summary)
        out.table(f"fast_{name}", ("epoch_utc", "satellite", "observation", "value"),
                  ((utc_text(tick), sat, code, value) for (sat, code), (times, values) in sorted(series.items())
                   for tick, value in zip(times, values)))
        notes.append(f"FAST {name} 有效卫星与信号组合 {len(summary)} 个。" if summary
                     else f"FAST {name} 无可用的双频信号或连续历元。")
        if out.plots_enabled:
            _plot_signals(name, label, series, out)


def phase_unwrap(observations, out, notes):
    """统计并剔除原始观测里载波相位被置为默认值 -1 的解包异常。

    -1 是接收机在相位解包失败时写入的占位值，数值上虽为 -1 cycle，
    并不代表真实观测。统计基于筛选前的原始观测，随后直接从观测记录
    中删除这些字段，使双频筛选、周跳、噪声、多路径、CMC、IOD、精度
    与 PDOP 全部不再使用它们。无异常时不写表、不绘图、不产出报告段落。
    """
    groups = defaultdict(lambda: [0, 0, set(), set()])  # (系统, 频段) -> [总数, -1 数, 卫星, 历元]
    per_sat = defaultdict(lambda: [0, set()])           # (卫星, 频段) -> [-1 数, 历元]
    per_epoch = defaultdict(lambda: defaultdict(int))   # 历元 -> 系统 -> -1 数
    discarded = []
    for tick, satellites in observations.epochs.items():
        for sat, record in satellites.items():
            system = sat[0]
            for code, value in list(record.items()):
                if not code.startswith("L"):
                    continue
                number = obs_value(value)
                if number is None or not isfinite(number):
                    continue
                label = band(system, code)
                group = groups[system, label]
                group[0] += 1
                if number != -1:
                    continue
                group[1] += 1
                group[2].add(sat)
                group[3].add(tick)
                per_sat[sat, label][0] += 1
                per_sat[sat, label][1].add(tick)
                per_epoch[tick][system] += 1
                discarded.append((tick, sat, system, label, code, number))

    total_bad = len(discarded)
    total_all = sum(group[0] for group in groups.values())
    fraction = total_bad / total_all if total_all else None
    satellites = len({sat for sat, _ in per_sat})

    if not total_bad:
        notes.append("原始观测未检出载波相位默认值 -1，无需剔除。")
        return

    for tick, sat, system, label, code, number in discarded:
        observations.epochs[tick][sat].pop(code, None)

    out.table("phase_unwrap_records",
              ("历元 (UTC)", "卫星", "系统", "频段", "观测码", "值"),
              ((utc_text(tick), sat, system, label, code, number)
               for tick, sat, system, label, code, number in discarded))

    summary = []
    for (system, label), (total, bad, sats, ticks) in sorted(groups.items()):
        if bad:
            summary.append((system, label, total, bad, bad / total if total else None,
                            len(sats), len(ticks)))
    out.table("phase_unwrap_summary",
              ("系统", "频段", "载波观测数", "默认值 -1 数", "占比", "涉及卫星", "涉及历元"), summary)
    out.table("phase_unwrap_status",
              ("载波观测总数", "默认值 -1 数", "占比", "涉及卫星", "涉及历元", "已剔除数"),
              [(total_all, total_bad, fraction, satellites, len(per_epoch), total_bad)])
    notes.append(f"原始观测检出 {count_text(total_bad)}/{count_text(total_all)} 个载波相位为默认值 -1"
                 f"（解包失败），占比 {fraction:.3%}，涉及 {satellites} 颗卫星、{len(per_epoch)} 个历元；"
                 "这些字段已从双频筛选及后续周跳、噪声、多路径、CMC、IOD、精度与 PDOP 指标中剔除。")
    if out.plots_enabled:
        _plot_phase_unwrap(per_epoch, per_sat, out)


def count_text(value):
    return f"{int(value):,}"


def _plot_phase_unwrap(per_epoch, per_sat, out):
    with out.figure("phase_unwrap", 2) as axes:
        axis = axes[0]
        axis.set_ylabel("-1 phase observations per epoch")
        ticks = sorted(per_epoch)
        systems = sorted({system for per in per_epoch.values() for system in per})
        for system in systems:
            time_series(axis, ticks, [per_epoch[tick].get(system, 0) for tick in ticks],
                        system, scatter=True, size=5)
        time_series(axis, ticks, [sum(per_epoch[tick].values()) for tick in ticks],
                    "ALL", scatter=True, size=5)
        legend(axis)
        axis = axes[1]
        entries = sorted(per_sat.items(), key=lambda item: -item[1][0])
        labels = [f"{sat} {label}" for (sat, label), _ in entries]
        axis.bar(range(len(labels)), [info[0] for _, info in entries])
        axis.set_xticks(range(len(labels)), labels, rotation=90, fontsize="small")
        axis.set_ylabel("-1 phase observations")


def _match_visible_strength(visible, strengths):
    """Pair carrier and strength records by satellite, signal suffix and epoch."""
    matched = defaultdict(dict)
    for (sat, strength_code, unit), (times, values) in strengths.items():
        phase_code = "L" + strength_code[1:]
        phase_times = visible.get((sat, phase_code))
        if not phase_times:
            continue
        epochs, _, strength_indices = np.intersect1d(phase_times, times, assume_unique=True, return_indices=True)
        if len(epochs):
            matched[sat[0], phase_code, unit][sat] = (epochs, np.asarray(values)[strength_indices])
    return matched


def _plot_count_distribution(distribution, out):
    from matplotlib.ticker import MaxNLocator, PercentFormatter

    frequencies = defaultdict(dict)
    for system, satellites, _, fraction in distribution:
        frequencies[system][satellites] = fraction
    total = frequencies.pop("ALL")
    largest = max(total)
    with out.figure("satellite_count_histogram") as (axis,):
        axis.bar(list(total), list(total.values()), width=0.85, color="#087f82", label="ALL")
        # One constellation has the same distribution as the all-system total.
        if len(frequencies) > 1:
            for system, values in frequencies.items():
                axis.stairs([values.get(n, 0.0) for n in range(largest + 1)],
                            np.arange(largest + 2) - 0.5, label=system, linewidth=1.4)
        axis.set(xlabel="Dual-frequency satellites", ylabel="Share of epochs")
        axis.set_ylim(bottom=0)
        axis.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
        axis.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=16))
        legend(axis)


def _plot_visible_strength(matched, out):
    from matplotlib.colors import Normalize

    bounds = defaultdict(lambda: [float("inf"), float("-inf")])
    timestamps = {}
    for (_, _, unit), series in matched.items():
        low, high = bounds[unit]
        for times, values in series.values():
            low, high = min(low, float(values.min())), max(high, float(values.max()))
            timestamps.update(dict.fromkeys(times))
        bounds[unit] = [low, high]
    timestamps = {tick: utc_datetime(tick) for tick in timestamps}

    with out.figure("visibility_signal_strength", len(matched), panel_height=4.25) as axes:
        for axis, ((system, code, unit), series) in zip(axes, sorted(matched.items())):
            low, high = bounds[unit]
            norm = Normalize(low, high) if low != high else Normalize(low - 0.5, high + 0.5)
            satellites = sorted(series)
            for index, sat in enumerate(satellites):
                ticks, values = series[sat]
                artist = axis.scatter([timestamps[tick] for tick in ticks], np.full(len(ticks), index),
                                      c=values, s=5, cmap="viridis", norm=norm, marker="s", linewidths=0)
            axis.set(title=f"{system} {band(system, code)}", ylabel="Satellite")
            axis.set_yticks(range(len(satellites)), satellites, fontsize=6 if len(satellites) > 24 else 8)
            axis.set_ylim(-0.6, len(satellites) - 0.4)
            label = "Signal strength (source dB)" if unit == "source_dB" else f"Signal strength ({unit})"
            axis.figure.colorbar(artist, ax=axis, pad=0.025, label=label)


def _plot_basic(epochs, counts, visible, pooled_strength, out):
    with out.figure("satellite_count") as (axis,):
        axis.set_ylabel("Dual-frequency satellites")
        if epochs:
            for system, values in counts.items():
                time_series(axis, list(epochs), values, system)
            legend(axis)
        else:
            empty_axes(axis)
    with out.figure("visibility") as (axis,):
        satellites = sorted({key[0] for key in visible})
        rows = {sat: index for index, sat in enumerate(satellites)}
        signals = sorted({(sat[0], code) for sat, code in visible})
        colors = {key: index for index, key in enumerate(signals)}
        labeled = set()
        for (sat, code), ticks in sorted(visible.items()):
            signal = (sat[0], code)
            index = colors[signal]
            label = f"{sat[0]}_{band(sat[0], code)}" if signal not in labeled else None
            offset = (index + 0.5) / max(len(signals), 1) - 0.5
            time_series(axis, ticks, [rows[sat] + 0.65 * offset] * len(ticks), label=label,
                        scatter=True, color=f"C{index % 10}")
            labeled.add(signal)
        axis.set_yticks(range(len(satellites)), satellites, fontsize="small")
        axis.set_ylabel("Satellite")
        if not visible:
            empty_axes(axis)
        legend(axis)
    units = sorted({key[2] for key in pooled_strength})
    with out.figure("signal_strength", max(len(units), 1)) as axes:
        if not units:
            empty_axes(axes[0])
        for unit, axis in zip(units, axes):
            groups = [(f"{system}_{band(system, code)}", list(chain.from_iterable(values)))
                      for (system, code, series_unit), values in sorted(pooled_strength.items()) if unit == series_unit]
            labels, values = zip(*groups)
            axis.boxplot(values, showfliers=False)
            axis.set_xticks(range(1, len(labels) + 1), labels, rotation=45)
            axis.set_ylabel(f"Signal strength ({unit})")


def _plot_signals(name, label, series, out):
    codes = sorted({key[1] for key in series})
    with out.figure(name, max(len(codes), 1)) as axes:
        if not series:
            empty_axes(axes[0])
        for code, axis in zip(codes, axes):
            title = " / ".join(sorted({band(sat[0], code) for (sat, series_code) in series
                                       if series_code == code}))
            axis.set(title=title, ylabel=label)
            for (sat, series_code), (ticks, values) in sorted(series.items()):
                if series_code == code:
                    time_series(axis, ticks, values, scatter=True)


def precision(epochs, observations, out, notes, label, cn0, apply_filters, use_lli=True):
    ticks = list(epochs)
    strength_unit = raw_strength_epochs(observations)
    if any(observations.raw_strength.values()):
        notes.append("头部声明为接收机原始强度的历元跳过 dB-Hz 门限，按原始单位绘图。")
    notes.append(f"观测精度 LLI 筛选{'开启' if apply_filters and use_lli else '关闭'}，"
                 f"强度/MAD 筛选{'开启' if apply_filters else '关闭'}。标准 dB-Hz 门限 {cn0:g}。")

    def records():
        for tick, satellites in epochs.items():
            epoch_data = {}
            for sat, record in satellites.items():
                values = {code: obs_value(value) for code, value in record.items() if obs_value(value) is not None}
                values["__lli__"] = {code: value[1] for code, value in record.items()
                                     if code.startswith("L") and isinstance(value, tuple)}
                values["__raw_strength__"] = strength_unit[tick]
                values["__raw_codes__"] = {code for code, value in record.items()
                                           if code.startswith("S") and isinstance(value, tuple)}
                epoch_data[sat] = values
            yield ((tick - ticks[0]) / TICKS, epoch_data, tick in observations.arc_breaks,
                   observations.epoch_steps[tick] / TICKS)

    for method, evaluate in (("direct", evaluate_direct), ("reference", evaluate_reference)):
        _, rows, samples, indices, metadata = evaluate(records(), label, cn0, apply_filters)
        stats = summarize_by_signal(rows, samples)
        out.records(f"precision_{method}_satellites", rows, ("file", "satellite", "observation", "std"))
        out.records(f"precision_{method}_signals", stats, ("file", "signal", "kind", "pooled_std"))
        if method == "reference":
            for row in metadata:
                row["start_utc"] = utc_text(ticks[row.pop("start_epoch") - 1])
                row["end_utc"] = utc_text(ticks[row.pop("end_epoch") - 1])
                del row["start_seconds"], row["end_seconds"]
            out.records("precision_reference_intervals", metadata,
                        ("system", "observation", "reference_satellite", "start_utc", "end_utc"))
        else:
            out.table("precision_direct_common_mode", ("kind", "signal", "count", "std"),
                      ((kind, signal, len(values), pstdev(values))
                       for (kind, signal), values in sorted(metadata.items())))
        if not stats:
            notes.append(f"{method} 三次差无有效残差。")
        for row in stats:
            notes.append(f"{method} {row['signal']} {row['kind']} 总体 STD {row['pooled_std']:.6g} "
                         f"{row['unit']}，残差 {row['residual_count']} 个。")
        if out.plots_enabled:
            with out.figure(f"precision_{method}_residuals", 2) as axes:
                for prefix, name, axis in zip(("C", "L"), ("Pseudorange (m)", "Carrier phase (cycles)"), axes):
                    axis.set_ylabel(name)
                    matching = [key for key in sorted(samples) if key[1].startswith(prefix) and samples[key]]
                    for key in matching:
                        time_series(axis, [ticks[index - 1] for index in indices[key]], samples[key], scatter=True)
                    if not matching:
                        empty_axes(axis)

