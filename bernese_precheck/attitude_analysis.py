"""Identify and describe observable Euler-angle maneuver intervals."""

import numpy as np

from .timebase import TICKS, utc_text

AXES = ("Roll", "Pitch", "Yaw")


def _description(angles, spans):
    dominant = int(np.argmax(spans))
    values = angles[:, dominant]
    first, last = float(values[0]), float(values[-1])
    high, low = float(np.max(values)), float(np.min(values))
    positive, negative = high-first, first-low
    peak = high if positive >= negative else low
    name = AXES[dominant]
    returned = abs(last-first) <= max(1.0, .25*spans[dominant])
    def angle_path(*values):
        return "→".join(f"{0.0 if abs(value)<.05 else value:.1f}°" for value in values)

    if min(positive, negative) >= .3*spans[dominant]:
        if np.argmin(values) < np.argmax(values):
            motion = "先负向再正向摆动"
            path = angle_path(first, low, high, last)
        else:
            motion = "先正向再负向摆动"
            path = angle_path(first, high, low, last)
    elif returned:
        motion = "正向偏转后回落" if positive >= negative else "负向偏转后回升"
        path = angle_path(first, peak, last)
    elif abs(last-first) >= .6*spans[dominant]:
        motion = "正向转动" if last > first else "负向转动"
        path = angle_path(first, last)
    else:
        motion = "正向偏转并部分回落" if positive >= negative else "负向偏转并部分回升"
        path = angle_path(first, peak, last)
    involved = [AXES[i] for i in range(3) if i != dominant and spans[i] >= max(2, .25*spans[dominant])]
    description = f"{name} {motion}（{path}）"
    if involved:
        description += f"，伴随 {'、'.join(involved)} 联动"
    return name, motion, description + "。"


def detect_maneuvers(records, rate_min_deg_s=.05, swing_min_deg=3, merge_seconds=180, padding_seconds=30):
    """Detect rate-active intervals, merge nearby legs and reject small swings.

    Times are integer GPS ticks. Angles are unwrapped inside each continuous
    segment; missing records and sampling gaps split detection and padding.
    """
    ordered = sorted(records.items())
    if len(ordered) < 2:
        return []
    deltas = [b-a for (a, va), (b, vb) in zip(ordered, ordered[1:]) if va is not None and vb is not None]
    nominal = float(np.median(deltas)) if deltas else TICKS
    gap_limit = max(30*TICKS, 3*nominal)
    segments, current = [], []
    for tick, angles in ordered:
        valid = angles is not None and np.isfinite(angles).all()
        if current and (not valid or tick-current[-1][0] > gap_limit):
            segments.append(current)
            current = []
        if valid:
            current.append((tick, angles))
    if current:
        segments.append(current)

    events = []
    for segment in segments:
        if len(segment) < 2:
            continue
        ticks = np.array([tick for tick, _ in segment], dtype=np.int64)
        angles = np.rad2deg(np.unwrap(np.deg2rad([row for _, row in segment]), axis=0))
        rates = np.diff(angles, axis=0)/(np.diff(ticks)/TICKS)[:, None]
        active = np.flatnonzero(np.max(np.abs(rates), axis=1) >= rate_min_deg_s)
        groups = []
        for index in active:
            if not groups or ticks[index]-ticks[groups[-1][-1]+1] > merge_seconds*TICKS:
                groups.append([index])
            else:
                groups[-1].append(index)
        for group_index, group in enumerate(groups):
            # Preserve chronological, non-overlapping windows after padding.
            left_limit = (ticks[groups[group_index-1][-1]+1]+ticks[group[0]])//2 if group_index else ticks[0]
            right_limit = ((ticks[group[-1]+1]+ticks[groups[group_index+1][0]])//2
                           if group_index+1 < len(groups) else ticks[-1])
            first = max(0, int(np.searchsorted(ticks, max(left_limit, ticks[group[0]]-padding_seconds*TICKS))))
            last = min(len(ticks)-1, int(np.searchsorted(ticks, min(right_limit, ticks[group[-1]+1]+padding_seconds*TICKS))))
            values = angles[first:last+1]
            spans = np.ptp(values, axis=0)
            if np.max(spans) < swing_min_deg:
                continue
            dominant, motion, description = _description(values, spans)
            row = {
                "start_utc": utc_text(ticks[first]), "end_utc": utc_text(ticks[last]),
                "duration_s": float((ticks[last]-ticks[first])/TICKS),
                "dominant_axis": dominant, "motion": motion, "description": description,
                "max_swing_deg": float(np.max(spans)),
                "max_rate_deg_s": float(np.max(np.abs(rates[first:last]))) if last > first else 0.0,
                "major": bool(np.max(spans) >= 8),
            }
            for column, name in enumerate(("roll", "pitch", "yaw")):
                vector = values[:, column]
                peak_index = int(np.argmax(abs(vector-vector[0])))
                row.update({f"{name}_start_deg": float(vector[0]), f"{name}_peak_deg": float(vector[peak_index]),
                            f"{name}_end_deg": float(vector[-1]), f"{name}_swing_deg": float(spans[column])})
            events.append(row)
    return events


def maneuver_caption(row):
    """Compact UTC interval for the narrative report."""
    start = row["start_utc"]
    end = row["end_utc"]
    first = start[5:19].replace("T", " ")
    last = end[11:19] if end[:10] == start[:10] else end[5:19].replace("T", " ")
    return f"{first} 至 {last}"
