"""Compare single-spacecraft SP3 solutions with each other and UTC reference CSVs.

The 3D-error norm follows MyTools/plot/orbit.py. SP3 time/units and adaptive
Neville interpolation use the project's bundled readers and MathTool port.
"""

from dataclasses import dataclass
from itertools import combinations
from collections import Counter
from math import floor
from pathlib import PurePosixPath
import re

import numpy as np

from .output import empty_axes, legend, time_series
from .products import OrbitSeries, read_sp3
from .timebase import TICKS, utc_text


DEFAULT_OUTLIER_PERCENT = 0.5


@dataclass
class Solution:
    name: str
    pattern: str
    satellite: str
    series: OrbitSeries


def match_orbits(root, paths, patterns):
    """One pattern is one solution, recursively matched relative to input."""
    relative = [(path, path.relative_to(root).as_posix().casefold()) for path in paths]
    groups = []
    names = set()
    for index, pattern in enumerate(patterns, 1):
        normalized = pattern.replace("\\", "/")
        while normalized.startswith("./"):
            normalized = normalized[2:]
        parts = PurePosixPath(normalized)
        raw_name = parts.parent.name if parts.parent != PurePosixPath(".") else parts.stem
        name = re.sub(r"[?*\[\]]", "", raw_name).strip(" ._-") or f"Orbit {index}"
        if name.casefold() in names:
            name = f"{name} ({index})"
        names.add(name.casefold())
        matched = [path for path, value in relative if PurePosixPath(value).match(normalized.casefold())]
        groups.append((name, pattern, matched))
    return groups


def load_solution(name, pattern, paths, notes, sources):
    by_satellite, origins, steps = {}, {}, []
    for path in paths:
        try:
            (frame, agency, step), positions = read_sp3(path, reject_conflicts=True)
        except (OSError, EOFError, ValueError, IndexError) as error:
            notes.append(f"轨道 {name} 无法读取 {path}：{error}。")
            continue
        if step > 0:
            steps.append(step)
        for satellite, records in positions.items():
            combined = by_satellite.setdefault(satellite, {})
            sources.append({
                "orbit": name, "pattern": pattern, "file": str(path), "satellite": satellite,
                "frame": frame.decode("ascii", "replace"), "agency": agency.decode("ascii", "replace"),
                "sample_interval_s": step / TICKS, "samples": sum(x is not None for x in records.values()),
                "first_utc": utc_text(min(records)), "last_utc": utc_text(max(records)),
            })
            for tick, xyz in records.items():
                key = (satellite, tick)
                if xyz is None or (tick in combined and combined[tick] != xyz):
                    notes.append(f"轨道 {name} {satellite} {utc_text(tick)} 位置冲突，排除此点。"
                                 f"来源 {origins.get(key, path)} 与 {path}。")
                    combined[tick] = None
                else:
                    combined.setdefault(tick, xyz)
                    origins.setdefault(key, path)
    if len(by_satellite) != 1:
        notes.append(f"轨道 {name} 需要一台航天器的位置，读取到标识 {sorted(by_satellite)}。")
        return None
    satellite, records = next(iter(by_satellite.items()))
    if not any(x is not None for x in records.values()):
        notes.append(f"轨道 {name} 没有有效位置。")
        return None
    # Keep declared cadence when gaps occur in a kinematic solution.
    series = OrbitSeries(records, min(steps, default=0), precise=True)
    notes.append(f"轨道 {name}：{len(paths)} 个分片，标识 {satellite}，"
                 f"有效位置 {sum(x is not None for x in records.values())} 个，"
                 f"采样 {series.step / TICKS:g} s，范围 {utc_text(series.ticks[0])} 至 {utc_text(series.ticks[-1])}。")
    return Solution(name, pattern, satellite, series)


def compare(target, reference, kind, reference_name, start=None, end=None, *,
            outlier_percent=DEFAULT_OUTLIER_PERCENT):
    """Evaluate reference at target's native epochs; retain unavailable rows."""
    ticks = target.series.ticks
    mask = np.ones(len(ticks), dtype=bool)
    if start is not None:
        mask &= ticks >= start
    if end is not None:
        mask &= ticks <= end
    ticks = ticks[mask]
    tested = target.series.values[mask]
    matched, point_counts = reference.sample(ticks)
    target_valid = np.isfinite(tested).all(axis=1)
    reference_valid = np.isfinite(matched).all(axis=1)
    valid = target_valid & reference_valid
    distances = np.full(len(ticks), np.nan)
    distances[valid] = np.linalg.norm(tested[valid] - matched[valid], axis=1)
    comparable = np.flatnonzero(np.isfinite(distances))
    drop_count = floor(len(comparable) * outlier_percent / 100)
    dropped = np.zeros(len(ticks), dtype=bool)
    if drop_count:
        # Stable ranking keeps the earlier epochs when differences tie.
        order = np.argsort(distances[comparable], kind="stable")
        dropped[comparable[order[-drop_count:]]] = True
    retained = np.isfinite(distances) & ~dropped
    values = distances[retained]
    summary = {
        "kind": kind, "orbit": target.name, "reference": reference_name,
        "satellite": target.satellite, "candidate_count": len(ticks), "count": len(values),
        "outlier_percent": outlier_percent,
        "outlier_count": drop_count,
        "reference_interpolated": int(np.sum(retained & (point_counts > 1))),
        "target_unavailable": int(np.sum(~target_valid)),
        "reference_unavailable": int(np.sum(target_valid & ~reference_valid)),
        "status": "valid" if len(values) else "empty_window" if not len(ticks) else "no_common_coverage",
        "mean_3d_m": float(np.mean(values)) if len(values) else None,
        "std_3d_m": float(np.std(values)) if len(values) else None,
        "rmse_3d_m": float(np.sqrt(np.mean(values ** 2))) if len(values) else None,
        "p95_3d_m": float(np.percentile(values, 95)) if len(values) else None,
        "max_3d_m": float(np.max(values)) if len(values) else None,
        "first_utc": utc_text(ticks[retained][0]) if len(values) else None,
        "last_utc": utc_text(ticks[retained][-1]) if len(values) else None,
    }
    rows = [
        (kind, target.name, reference_name, utc_text(tick),
         "target_unavailable" if not tv else "reference_unavailable" if not rv else
         "outlier_dropped" if drop else "valid",
         value if tv and rv else None, int(points))
        for tick, tv, rv, value, points, drop in zip(ticks, target_valid, reference_valid, distances, point_counts, dropped)
    ]
    distances[dropped] = np.nan
    return summary, rows, ticks, distances


def orbit_comparison(groups, orbit, out, notes, start=None, end=None, *,
                     outlier_percent=DEFAULT_OUTLIER_PERCENT, reference_name="posvel.csv"):
    if not groups:
        return
    sources, solutions, unavailable = [], [], []
    for name, pattern, paths in groups:
        notes.append(f"轨道匹配 {name}，模式 {pattern}：{'、'.join(map(str, paths)) or '无匹配文件'}。")
        solution = load_solution(name, pattern, paths, notes, sources)
        if solution is not None:
            solutions.append(solution)
            if out.maneuver_monitor is not None:
                out.maneuver_monitor.add_orbit_availability(solution.name, solution.series.step,
                                                            solution.series.ticks, solution.series.values)
        else:
            unavailable.append({"orbit": name, "pattern": pattern,
                                "status": "no_matches" if not paths else "invalid_solution"})
    out.records("orbit_comparison_products", sources,
                ("orbit", "pattern", "file", "satellite", "frame", "agency", "sample_interval_s", "samples",
                 "first_utc", "last_utc"))
    out.records("orbit_comparison_inputs", unavailable, ("orbit", "pattern", "status"))
    summaries, rows, interpolation_rows = [], [], []
    curves = {"internal": [], "external": []}

    def collect(target, reference, kind, reference_name):
        summary, entries, ticks, distances = compare(target, reference, kind, reference_name, start, end,
                                                     outlier_percent=outlier_percent)
        summaries.append(summary)
        if out.write_csv:
            rows.extend(entries)
            positions, point_counts, details = reference.sample(ticks, details=True)
            for tick, position, points, detail in zip(ticks, positions, point_counts, details):
                nodes = detail['nodes']
                interpolation_rows.append((kind, target.name, reference_name, utc_text(tick), detail['method'],
                    detail['reason'], int(points), reference.step / TICKS,
                    ' | '.join(utc_text(node) for node in nodes),
                    *(float(value) if np.isfinite(value) else None for value in position)))
        counts = Counter(("exact" if row[6] == 1 else "linear" if row[6] == 2
                          else "lagrange_neville" if row[6] > 2 else "unavailable", row[6]) for row in entries)
        notes.append(f"{kind} {target.name} vs {reference_name} 参考轨道对齐方法及点数（含未参与最终统计的历元）："
                     + "，".join(f"{method}/{points} 点 {count} 历元" for (method, points), count in sorted(counts.items())))
        curves[kind].append((f"{target.name} vs {reference_name}", ticks, distances))
        if out.maneuver_monitor is not None:
            out.maneuver_monitor.add_series(f"orbit_{kind}", f"{target.name} vs {reference_name}",
                                            "m", "", ticks, distances)
        notes.append(f"{'内符合' if kind == 'internal' else '外符合'} {target.name} vs {reference_name}："
                     f"保留 {summary['count']}/{summary['candidate_count']} 个历元，剔除 {summary['outlier_count']} 个离群点，"
                     f"参考轨道插值 {summary['reference_interpolated']} 点，三维 RMS {summary['rmse_3d_m']} m。")

    for target, reference in combinations(solutions, 2):
        collect(target, reference.series, "internal", reference.name)
    reference = OrbitSeries(orbit, 0, precise=False)
    for solution in solutions:
        collect(solution, reference, "external", reference_name)
    out.records("orbit_comparison_summary", summaries,
                ("kind", "orbit", "reference", "satellite", "candidate_count", "count", "outlier_percent", "outlier_count", "status",
                 "rmse_3d_m", "mean_3d_m", "std_3d_m", "p95_3d_m", "max_3d_m"))
    out.table("orbit_comparison_epochs",
              ("kind", "orbit", "reference", "epoch_utc", "status", "difference_3d_m", "reference_points"), rows)
    out.table("orbit_interpolation_details",
              ("kind", "orbit", "reference", "epoch_utc", "method", "unavailable_reason", "point_count",
               "nominal_interval_s", "node_epochs_utc", "reference_x_m", "reference_y_m", "reference_z_m"),
              interpolation_rows)
    notes.append(f"三维差异为 ECEF 位置差的模长，单位 m。每组对齐成功的历元中按差值从大到小剔除 {outlier_percent:g}%，"
                 "剔除数向下取整。图和统计使用保留点，逐历元 CSV 以 outlier_dropped 保留剔除点及其差值。"
                 "内符合按配置中靠前轨道的原始历元采样，外符合按各解算轨道原始历元采样。"
                 "SP3 参考轨道采用最多八点的自适应 Lagrange/Neville 插值，posvel.csv 采用线性插值，"
                 "均只在双侧覆盖且相邻节点不超过两个标称周期时插值。")
    if out.plots_enabled:
        for kind, series in curves.items():
            if not series:
                continue
            with out.figure(f"orbit_{kind}_3d") as (axis,):
                axis.set(title="Orbit internal consistency" if kind == "internal" else "Orbit external agreement",
                         ylabel="3D position difference (m)")
                for label, ticks, distances in series:
                    time_series(axis, ticks, distances, label, scatter=True, limit=None, size=5)
                if not any(np.isfinite(values).any() for _, _, values in series):
                    empty_axes(axis)
                legend(axis)
