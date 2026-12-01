"""以同系统同信号基准星构造三次差精度评估。

对目标星 i 与自动选择的基准星 r，计算：
    z[k] = x_i[k] - x_r[k]
    residual[k] = (z[k] - 3z[k-1] + 3z[k-2] - z[k-3]) / sqrt(40)

sqrt(40) 仅在目标与基准的单历元白噪声相当且不相关时，才把结果
换算为单颗星的等效噪声。该口径会消去两星共有的接收机公共项。
"""

from __future__ import annotations

import math
from collections import defaultdict
from statistics import fmean, pstdev

from .precision_direct import robust_jump_flags, signal_name


def evaluate_reference(records, label, cn0_threshold, apply_filters=True):
    """先建立合格观测弧，再按连续弧段自动选择同信号参考星。"""
    series: dict[tuple[str, str], dict[int, tuple[float, float]]] = defaultdict(dict)
    phase_count: dict[tuple[str, str], int] = defaultdict(int)
    lli_count: dict[tuple[str, str], int] = defaultdict(int)
    total_epochs = 0

    arc_break_indices = set()
    intervals = {}
    for current_time, satellites, break_arc, interval in records:
        total_epochs += 1
        intervals[total_epochs] = interval
        if break_arc:
            arc_break_indices.add(total_epochs)
        for satellite, record in satellites.items():
            lli = record["__lli__"]
            for observation, value in record.items():
                if observation[:1] not in {"C", "L"}:
                    continue
                paired_phase = "L" + observation[1:]
                key = (satellite, observation)
                if observation.startswith("L"):
                    phase_count[key] += 1
                if lli.get(paired_phase, 0) != 0:
                    if observation.startswith("L"):
                        lli_count[key] += 1
                    if apply_filters:
                        continue
                snr = record.get("S" + observation[1:])
                if (apply_filters and not record["__raw_strength__"]
                        and "S" + observation[1:] not in record["__raw_codes__"]
                        and (snr is None or snr < cn0_threshold)):
                    continue
                series[key][total_epochs] = (current_time, value)

    # 每个“系统 × 信号后缀”（例如 G/1C、C/2I）逐历元选择当前可用的参考星。
    # C/L 共用同一参考星；选择仅用于构成当历元的星间差，不把参考星视为固定物理量。
    reference_groups: dict[tuple[str, str], set[str]] = defaultdict(set)
    groups: dict[tuple[str, str], list[str]] = defaultdict(list)
    for satellite, observation in series:
        reference_groups[(satellite[0], observation[1:])].add(satellite)
        groups[(satellite[0], observation)].append(satellite)

    index_times = {index: value[0] for values in series.values() for index, value in values.items()}
    reference_by_index: dict[tuple[str, str], dict[int, str]] = {}
    reference_segments: list[dict] = []
    for group, satellites in sorted(reference_groups.items()):
        system, signal = group
        availability = {}
        for satellite in satellites:
            c_epochs = set(series.get((satellite, "C" + signal), {}))
            l_epochs = set(series.get((satellite, "L" + signal), {}))
            # 同时有码和载波时只使用二者都有的历元，以保证 C/L 的参考星一致。
            availability[satellite] = c_epochs & l_epochs if c_epochs and l_epochs else c_epochs | l_epochs
        all_epochs = sorted(set().union(*availability.values())) if availability else []
        # 当前历元可用星中，优先选全文件合格覆盖多的星；同分时按卫星号稳定取舍。
        schedule = {
            index: max((satellite for satellite in satellites if index in availability[satellite]),
                       key=lambda satellite: (len(availability[satellite]), satellite))
            for index in all_epochs
        }
        # 报告中仅将相邻且参考星相同的历元合并展示；实际计算仍是逐历元参考。
        start = previous = all_epochs[0] if all_epochs else None
        previous_reference = schedule.get(start) if start is not None else None
        for index in all_epochs[1:] + ([None] if all_epochs else []):
            reference = schedule.get(index) if index is not None else None
            if (index is not None and reference == previous_reference and index == previous + 1
                    and index not in arc_break_indices
                    and math.isclose(index_times[index] - index_times[previous], intervals[index], abs_tol=1e-4)):
                previous = index
                continue
            if previous_reference is not None:
                reference_segments.append({
                    "file": label, "system": system, "observation": signal,
                    "signal": signal_name(previous_reference, "C" + signal), "reference_satellite": previous_reference,
                    "start_epoch": start, "end_epoch": previous,
                    "start_seconds": index_times.get(start, math.nan), "end_seconds": index_times.get(previous, math.nan),
                })
            start = previous = index
            previous_reference = reference
        reference_by_index[group] = schedule

    rows, samples, sample_epochs = [], {}, {}
    for (system, observation), satellites in sorted(groups.items()):
        schedule = reference_by_index[(system, observation[1:])]
        for satellite in sorted(satellites):
            target_values = series[(satellite, observation)]
            raw_values, raw_epochs, used_references = [], [], []
            for index in sorted(target_values):
                indices = range(index - 3, index + 1)
                if any(item in arc_break_indices for item in range(index - 2, index + 1)):
                    continue
                references_in_window = [schedule.get(item) for item in indices]
                if None in references_in_window or satellite in references_in_window:
                    continue
                # A reference change changes the geometric/ambiguity datum.
                # Third differencing across it creates artificial noise spikes.
                if len(set(references_in_window)) != 1:
                    continue
                if not all(item in target_values and item in series.get((reference, observation), {})
                           for item, reference in zip(indices, references_in_window)):
                    continue
                target_window = [target_values[item] for item in indices]
                reference_window = [series[(reference, observation)][item]
                                    for item, reference in zip(indices, references_in_window)]
                times = [item[0] for item in target_window]
                if any(not math.isclose(times[j] - times[j - 1], intervals[indices[j]], abs_tol=1e-4) for j in range(1, 4)):
                    continue
                reference_times = [item[0] for item in reference_window]
                if any(not math.isclose(reference_times[j] - reference_times[j - 1], interval, abs_tol=1e-4) for j in range(1, 4)):
                    continue
                differences = [target_window[j][1] - reference_window[j][1] for j in range(4)]
                raw_values.append((differences[3] - 3 * differences[2] + 3 * differences[1] - differences[0]) / math.sqrt(40.0))
                raw_epochs.append(index)
                used_references.extend(references_in_window)
            if not raw_values:
                continue
            kind = "pseudorange" if observation.startswith("C") else "carrier_phase"
            if apply_filters:
                jump_count, jump_threshold, jump_centre = robust_jump_flags(raw_values, kind)
                kept = [(epoch_index, value) for epoch_index, value in zip(raw_epochs, raw_values)
                        if math.isnan(jump_threshold) or abs(value - jump_centre) <= jump_threshold]
            else:
                jump_count, jump_threshold = 0, math.nan
                kept = list(zip(raw_epochs, raw_values))
            key = (satellite, observation)
            samples[key] = [value for _, value in kept]
            sample_epochs[key] = [epoch_index for epoch_index, _ in kept]
            phase_key = (satellite, "L" + observation[1:])
            rows.append({
                "file": label, "satellite": satellite,
                "reference_satellite": "动态: " + "/".join(dict.fromkeys(used_references)),
                "observation": observation, "signal": signal_name(satellite, observation),
                "kind": kind, "unit": "m" if kind == "pseudorange" else "cycle",
                "raw_triple_difference_count": len(raw_values),
                "triple_difference_count": len(kept), "mean": fmean(samples[key]),
                "raw_std": pstdev(raw_values), "std": pstdev(samples[key]),
                "jump_count": jump_count, "jump_rate": jump_count / len(raw_values),
                "jump_threshold": jump_threshold,
                "lli_count": lli_count[phase_key] if kind == "carrier_phase" else 0,
                "phase_observation_count": phase_count[phase_key] if kind == "carrier_phase" else 0,
                "lli_rate": (lli_count[phase_key] / phase_count[phase_key]
                             if kind == "carrier_phase" and phase_count[phase_key] else 0.0),
            })
    return total_epochs, rows, samples, sample_epochs, reference_segments


def summarize_by_signal(rows: list[dict], samples: dict) -> list[dict]:
    """按频段和观测类型直接汇集所有目标星残差点，不平均逐星 STD。"""
    summary = []
    for signal, kind in sorted({(row["signal"], row["kind"]) for row in rows}):
        selected = [row for row in rows if row["signal"] == signal and row["kind"] == kind]
        values = [value for row in selected for value in samples[(row["satellite"], row["observation"])]]
        if not values:
            continue
        unit = selected[0]["unit"]
        expected = 0.2 if kind == "pseudorange" else 0.01
        std = pstdev(values) if len(values) > 1 else math.nan
        summary.append({
            "file": selected[0]["file"], "signal": signal, "kind": kind, "unit": unit,
            "satellite_series_count": len(selected), "residual_count": len(values),
            "pooled_std": std, "expected_max": expected,
            "result": "符合" if std <= expected else "不符合",
        })
    return summary
