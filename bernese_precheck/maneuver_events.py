"""User-supplied thrust, attitude and imaging event lists (CSV, UTC)."""

import csv
import json
from datetime import datetime
from decimal import Decimal, InvalidOperation
from math import isfinite

from .attitude_analysis import detect_maneuvers
from .timebase import TICKS, config_ticks, utc_text

EVENT_NAMES = {"thrust": "喷气", "attitude": "姿态机动", "imaging": "成像时刻"}


def _time(value):
    value = value.strip().replace(" ", "T")
    parsed = datetime.fromisoformat(value.removesuffix("Z") + ("+00:00" if value.endswith("Z") else ""))
    return config_ticks(value + "Z" if parsed.utcoffset() is None else value)


def _number(value, name):
    try:
        result = Decimal(value)
    except InvalidOperation as error:
        raise ValueError(f"{name} 不是有效数字") from error
    if not result.is_finite() or result < 0:
        raise ValueError(f"{name} 必须为有限非负数")
    return result


def _direction(value):
    if not value:
        return None
    try:
        vector = json.loads(value)
    except json.JSONDecodeError as error:
        raise ValueError('direction 使用三维向量，例如 [1, 0, 0]') from error
    if (not isinstance(vector, list) or len(vector) != 3
            or any(type(component) not in (int, float) or not isfinite(component) for component in vector)
            or not any(vector)):
        raise ValueError('direction 必须为包含三个有限数字的非零向量')
    return vector


def load_events(paths, notes, start=None, end=None):
    events, seen = [], {}
    aliases = {"喷气": "thrust", "姿态机动": "attitude", "成像": "imaging"}
    for path in paths:
        with path.open(encoding="utf-8-sig", newline="") as stream:
            reader = csv.DictReader(stream)
            if not reader.fieldnames or "event_type" not in reader.fieldnames:
                raise ValueError(f"{path} 缺少 event_type 列。")
            for line, raw in enumerate(reader, 2):
                row = {key: (value or "").strip() for key, value in raw.items() if key is not None}
                if not any(row.values()):
                    continue
                try:
                    kind = row["event_type"].lower()
                    kind = aliases.get(kind, kind)
                    if kind == "imaging":
                        kind = "attitude"
                    if kind not in EVENT_NAMES:
                        raise ValueError("event_type 使用 thrust、attitude 或 imaging")
                    duration = _number(row["duration_s"], "duration_s") if row.get("duration_s") else None
                    if row.get("start_utc") or row.get("end_utc"):
                        left, right = _time(row["start_utc"]), _time(row["end_utc"])
                        if right < left:
                            raise ValueError("end_utc 早于 start_utc")
                        center = (left+right)//2
                        actual = Decimal(right-left)/TICKS
                        if duration is not None and abs(duration-actual) > Decimal(1)/TICKS:
                            raise ValueError("duration_s 与起止时间不一致")
                        duration = actual
                        if row.get("center_utc") and abs(_time(row["center_utc"])-center) > 1:
                            raise ValueError("center_utc 与起止时间中点不一致")
                    else:
                        center = _time(row["center_utc"])
                        half = round(duration*TICKS/2) if duration is not None else 0
                        left, right = center-half, center+half
                    point = duration is None or duration == 0
                    if kind == "thrust" and point:
                        raise ValueError("喷气事件必须提供正的点火时长或起止时间")
                    direction = _direction(row.get("direction", ""))
                    thrust = _number(row["thrust_mN"], "thrust_mN") if row.get("thrust_mN") else None
                    if kind == "thrust" and (direction is None or thrust is None or thrust <= 0):
                        raise ValueError("喷气事件需要 direction 三维向量和正的 thrust_mN")
                    key = (kind, center)
                    identity = (left, right, duration, tuple(direction) if direction is not None else None, thrust)
                    if key in seen:
                        if seen[key] != identity:
                            raise ValueError("同类同一中心时刻的用户事件存在冲突")
                        continue
                    seen[key] = identity
                    notes.append(f"用户{EVENT_NAMES[kind]} {utc_text(center)}："
                                 f"起止 {utc_text(left)} 至 {utc_text(right)}，"
                                 f"时长 {duration if duration is not None else '未提供（点事件）'} s，"
                                 f"方向 {direction or '未提供'}，推力 {thrust if thrust is not None else '未提供'} mN。")
                    if (start is not None and right < start) or (end is not None and left > end):
                        continue
                    events.append({
                        "event_type": kind, "source": "provided", "source_file": str(path),
                        "center_utc": utc_text(center), "start_utc": utc_text(left), "end_utc": utc_text(right),
                        "duration_s": float(duration) if duration is not None else None,
                        "point_event": point, "direction": direction,
                        "thrust_mN": float(thrust) if thrust is not None else None,
                        "impulse_Ns": float(thrust*duration/1000) if thrust is not None and duration is not None else None,
                        "major": True,
                    })
                except (KeyError, ValueError, InvalidOperation) as error:
                    raise ValueError(f"{path.name} 第 {line} 行：{error}") from error
    return sorted(events, key=lambda event:(event["start_utc"],event["event_type"]))


def resolve_events(records, paths, notes, start=None, end=None):
    """Even an empty supplied file overrides automatic recognition."""
    if paths:
        notes.append("采用用户机动列表；本次不执行自动姿态机动识别。")
        return load_events(paths, notes, start, end), "provided"
    return detect_maneuvers(records), "detected"
