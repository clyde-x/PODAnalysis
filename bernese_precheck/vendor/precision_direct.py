"""RINEX 观测值三次差精度评估。

统计规则：对同一卫星、同一观测类型在四个连续历元的观测值计算
    d3 = x[k] - 3*x[k-1] + 3*x[k-2] - x[k-3]
并将 d3 / sqrt(20) 的总体标准差作为测量精度。

仅使用每个参与历元对应 Sxx >= 41 dB-Hz 的观测；C 为伪距（m），
L 为载波相位（cycle，即“波长”）。
"""

from __future__ import annotations

import math
from collections import defaultdict, deque
from statistics import fmean, median, pstdev

from ..bands import band_label


def signal_name(satellite: str, observation: str) -> str:
    """Label a series by its GNSS frequency band, not its RINEX signal code."""
    return band_label(satellite[0], observation, full_system=True)


def robust_jump_flags(values: list[float], kind: str) -> tuple[int, float, float]:
    """以逐星 MAD 自适应阈值标记三次差残差的突变离群点。

    最低阈值防止把正常伪距/相位噪声本身误判为跳变；若序列噪声更大，
    则采用 6 倍稳健标准差的自适应阈值。
    """
    if len(values) < 5:
        return 0, math.nan, math.nan
    centre = median(values)
    robust_sigma = 1.4826 * median(abs(value - centre) for value in values)
    floor = 10.0 if kind == "pseudorange" else 0.5
    threshold = max(floor, 6.0 * robust_sigma)
    return sum(abs(value - centre) > threshold for value in values), threshold, centre


def evaluate_direct(records, label, cn0_threshold, apply_filters=True):
    # key: (satellite, observation_type), value: [(epoch_seconds, value), ...]
    windows: dict[tuple[str, str], deque] = defaultdict(lambda: deque(maxlen=4))
    samples: dict[tuple[str, str], list[float]] = defaultdict(list)
    sample_epochs: dict[tuple[str, str], list[int]] = defaultdict(list)
    common_mode_samples: dict[tuple[str, str], list[float]] = defaultdict(list)
    phase_observation_count: dict[tuple[str, str], int] = defaultdict(int)
    lli_event_count: dict[tuple[str, str], int] = defaultdict(int)
    total_epochs = 0

    for current_time, satellites, break_arc, interval in records:
        total_epochs += 1
        if break_arc:
            windows.clear()
        epoch_residuals: dict[tuple[str, str], list[float]] = defaultdict(list)
        for satellite, record in satellites.items():
            lli = record["__lli__"]
            for obs_type, value in record.items():
                if obs_type[:1] not in {"C", "L"}:
                    continue
                snr = record.get("S" + obs_type[1:])
                if (apply_filters and not record["__raw_strength__"]
                        and "S" + obs_type[1:] not in record["__raw_codes__"]
                        and (snr is None or snr < cn0_threshold)):
                    continue
                key = (satellite, obs_type)
                window = windows[key]
                # 相位 LLI 非零代表失锁/半周等不连续事件。伪距使用同频相位
                # 的 LLI 切弧，避免把观测弧之间的跳变计入测量噪声。
                paired_phase = "L" + obs_type[1:]
                if obs_type.startswith("L"):
                    phase_observation_count[key] += 1
                if lli.get(paired_phase, 0) != 0:
                    if obs_type.startswith("L"):
                        lli_event_count[key] += 1
                    if apply_filters:
                        window.clear()
                        continue
                if window and not math.isclose(current_time - window[-1][0], interval, abs_tol=1e-4):
                    window.clear()
                window.append((current_time, value))
                if len(window) == 4:
                    _, v0 = window[0]
                    _, v1 = window[1]
                    _, v2 = window[2]
                    _, v3 = window[3]
                    residual = (v3 - 3 * v2 + 3 * v1 - v0) / math.sqrt(20.0)
                    samples[key].append(residual)
                    sample_epochs[key].append(total_epochs)
                    kind = "pseudorange" if obs_type.startswith("C") else "carrier_phase"
                    epoch_residuals[(kind, signal_name(satellite, obs_type))].append(residual)
        # 同一时刻同一信号至少四颗卫星共同可见时，跨星中位数近似共模残差。
        for group, values in epoch_residuals.items():
            if len(values) >= 4:
                common_mode_samples[group].append(median(values))

    rows = []
    for (satellite, obs_type), values in sorted(samples.items()):
        if not values:
            continue
        kind = "pseudorange" if obs_type.startswith("C") else "carrier_phase"
        raw_values = values
        raw_epochs = sample_epochs[(satellite, obs_type)]
        jump_count, jump_threshold, jump_centre = robust_jump_flags(values, kind) if apply_filters else (0, math.nan, math.nan)
        screened_pairs = [
            (epoch, value) for epoch, value in zip(raw_epochs, raw_values)
            if math.isnan(jump_threshold) or abs(value - jump_centre) <= jump_threshold
        ]
        screened_epochs = [epoch for epoch, _ in screened_pairs]
        screened_values = [value for _, value in screened_pairs]
        # 后续统计与图件只使用连续、去跳变后的残差；原始值仍由 raw_* 字段保留。
        samples[(satellite, obs_type)] = screened_values
        sample_epochs[(satellite, obs_type)] = screened_epochs
        phase_key = (satellite, "L" + obs_type[1:])
        rows.append(
            {
                "file": label,
                "satellite": satellite,
                "observation": obs_type,
                "signal": signal_name(satellite, obs_type),
                "kind": kind,
                "unit": "m" if kind == "pseudorange" else "cycle",
                "raw_triple_difference_count": len(raw_values),
                "triple_difference_count": len(screened_values),
                "mean": fmean(screened_values),
                "raw_std": pstdev(raw_values),
                "std": pstdev(screened_values),
                "screened_std": pstdev(screened_values),
                "screened_count": len(screened_values),
                "jump_count": jump_count,
                "jump_rate": jump_count / len(raw_values),
                "jump_threshold": jump_threshold,
                "lli_count": lli_event_count[phase_key] if kind == "carrier_phase" else 0,
                "phase_observation_count": phase_observation_count[phase_key] if kind == "carrier_phase" else 0,
                "lli_rate": (lli_event_count[phase_key] / phase_observation_count[phase_key]) if kind == "carrier_phase" and phase_observation_count[phase_key] else 0.0,
            }
        )
    return total_epochs, rows, samples, sample_epochs, common_mode_samples
