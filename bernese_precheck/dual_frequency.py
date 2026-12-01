"""Select satellite epochs with complete code/carrier observations on two frequencies."""

from collections import Counter
from functools import lru_cache
from math import isfinite

from .inputs import obs_value
from .vendor.gnssParameter import getBandFreq, obsCodes


def _valid(value):
    value = obs_value(value)
    return value is not None and isfinite(value) and value != 0


@lru_cache(maxsize=None)
def _frequency(system, code):
    if system in obsCodes:
        return getBandFreq(system, code)
    # GLONASS band numbers identify distinct carriers on the same satellite;
    # the FDMA channel is unnecessary for a two-frequency presence check.
    if system == "R" and code[1] in "12346":
        return "R" + code[1]
    return None


def has_dual_frequency(satellite, record):
    frequencies = set()
    for code, value in record.items():
        if not code.startswith("L") or len(code) < 3 or not _valid(value):
            continue
        suffix = code[1:]
        if not any(_valid(record.get(prefix + suffix)) for prefix in ("C", "P")):
            continue
        frequency = _frequency(satellite[0], code)
        if frequency is not None:
            frequencies.add(frequency)
            if len(frequencies) >= 2:
                return True
    return False


def filter_dual_frequency(epochs, out, notes):
    """Keep all epoch timestamps, filtering satellites after configured signal selection."""
    totals, retained = Counter(), Counter()
    selected = {}
    for tick, satellites in epochs.items():
        accepted = {}
        for satellite, record in satellites.items():
            if not any(_valid(value) for value in record.values()):
                continue
            system = satellite[0]
            totals[system] += 1
            if has_dual_frequency(satellite, record):
                accepted[satellite] = record
                retained[system] += 1
        selected[tick] = accepted
    totals["ALL"] = sum(totals.values())
    retained["ALL"] = sum(retained.values())
    rows = [dict(system=system, satellite_epochs=totals[system], dual_satellite_epochs=retained[system],
                 rejected_satellite_epochs=totals[system] - retained[system],
                 fraction=retained[system] / totals[system] if totals[system] else None)
            for system in [*sorted(set(totals) - {"ALL"}), "ALL"]]
    out.records("dual_frequency_summary", rows)
    notes.append("双频预筛选在系统、排除卫星和信号筛选后执行：同星同历元至少两个不同载波频率，"
                 "每频均有同信号的有效伪距和载波相位；同频不同跟踪码不重复计频。"
                 "保留合格卫星的全部选中字段，供收星数、可见性、弧长、质量、精度及 PDOP 共用。"
                 "强度门限、LLI、周跳和各指标的伪距一致性门限在后续各自应用。")
    notes.append("比例按卫星历元加权：双频合格卫星历元数 / 预筛选前至少一项有效观测的卫星历元数。"
                 "所有历元时间戳保留，筛选后无卫星的历元记零收星，原始和合并连续性不受双频筛选影响。")
    for row in rows:
        ratio = f"{row['fraction']:.4%}" if row['fraction'] is not None else "无候选观测"
        notes.append(f"{row['system']} 双频卫星历元 {row['dual_satellite_epochs']} / "
                     f"{row['satellite_epochs']}，比例 {ratio}，排除 {row['rejected_satellite_epochs']}。")
    return selected
