"""Resolve GNSS positions and calculate observed-satellite PDOP."""

from collections import Counter, defaultdict
from dataclasses import dataclass

import numpy as np

from .broadcast import broadcast_positions, nav_series, read_nav
from .inputs import obs_value
from .output import empty_axes, legend, time_series
from .products import OrbitSeries, ProductCache, read_sp3, sp3_series
from .timebase import DAY, TICKS, gps_date, utc_text
from .vendor.dop_geometry import calculate_dop

SOURCES = ("local_precise", "code_final", "code_rapid", "local_broadcast", "downloaded_broadcast")


@dataclass
class SatellitePositions:
    epochs: np.ndarray
    xyz: np.ndarray
    source: np.ndarray
    point_count: np.ndarray


def _apply_precise(products, positions, ticks, source_id):
    for satellite, series in products.items():
        data = positions[satellite]
        for product in series:
            missing = np.flatnonzero(data.source == 0)
            if not len(missing):
                break
            xyz, points = product.sample(ticks[data.epochs[missing]])
            valid = points > 0
            matched = missing[valid]
            data.xyz[matched] = xyz[valid]
            data.source[matched] = source_id
            data.point_count[matched] = points[valid]


def _apply_broadcast(products, positions, ticks, source_id):
    for satellite, records in products.items():
        if satellite not in positions:
            continue
        data = positions[satellite]
        missing = np.flatnonzero(data.source == 0)
        xyz = broadcast_positions(satellite, records, ticks[data.epochs[missing]])
        valid = np.isfinite(xyz).all(axis=1)
        matched = missing[valid]
        data.xyz[matched] = xyz[valid]
        data.source[matched] = source_id


def _missing(positions, ticks, boundary=0, system=None):
    day_indices = set()
    offset = boundary * TICKS
    for satellite, data in positions.items():
        if system and satellite[0] != system:
            continue
        targets = ticks[data.epochs[data.source == 0]]
        for shift in (-offset, offset) if offset else (0,):
            day_indices.update(np.unique((targets + shift) // DAY))
    return [gps_date(day * DAY) for day in sorted(day_indices)]


def _download_paths(cache, key, days, validate):
    return [path for day in days if (path := cache.get(key, day, validate)) is not None]


def pdop(epochs, orbit, files, out, notes, options, requested_systems):
    ticks = np.array(list(epochs), dtype=np.int64)
    receiver, receiver_points = OrbitSeries(orbit, 0, precise=False).sample(ticks)
    observed = []
    queries = defaultdict(list)
    for index, satellites in enumerate(epochs.values()):
        seen = sorted(sat for sat, record in satellites.items() if any(obs_value(value) is not None for value in record.values()))
        observed.append(seen)
        if receiver_points[index]:
            for sat in seen:
                queries[sat].append(index)
    positions = {
        sat: SatellitePositions(np.array(indices), np.full((len(indices), 3), np.nan),
                                np.zeros(len(indices), dtype=np.int8), np.zeros(len(indices), dtype=np.int8))
        for sat, indices in queries.items()
    }
    cache = ProductCache(out.directory / "ephemeris_cache", options["download"], options["timeout_seconds"], notes)
    satellites = set(positions)
    local_coverage = []
    _apply_precise(sp3_series(files["sp3"], satellites, notes, coverage=local_coverage), positions, ticks, 1)
    for key, source_id in (("GCRE_COD_F_sp3", 2), ("GRE_COD_R_sp3", 3)):
        if options["download"] or cache.directory.is_dir():
            days = _missing(positions, ticks, boundary=15 * 60)
            downloaded = _download_paths(cache, key, days, read_sp3)
            _apply_precise(sp3_series(downloaded, satellites, notes), positions, ticks, source_id)

    if any((data.source == 0).any() for data in positions.values()):
        _apply_broadcast(nav_series(files["nav"], notes), positions, ticks, 4)
        if options["download"] or cache.directory.is_dir():
            for key, system in (("GCRE_brdc", None), ("GCRE_CNAV_brdm", None), ("GPS_brdc", "G")):
                days = _missing(positions, ticks, boundary=2 * 3600, system=system)
                downloaded = _download_paths(cache, key, days, read_nav)
                _apply_broadcast(nav_series(downloaded, notes), positions, ticks, 5)

    systems = sorted(requested_systems or
                     ({sat[0] for sats in observed for sat in sats} |
                      {row['system'] for row in out.summaries.get('dual_frequency_summary', [])
                       if row['system'] != 'ALL'}))
    groups = [*systems, "ALL"]
    cursor = dict.fromkeys(positions, 0)
    columns = ("epoch_utc", "system", "observed_satellites", "usable_satellites", "status", "pdop", "gdop", "tdop",
               "receiver_interpolation_points", *SOURCES, "precise_interpolated", "source_mix", "used_prns")
    rows = []
    status, used_sources, interpolated, mixed = Counter(), Counter(), Counter(), Counter()
    source_spans = {}
    valid_series = defaultdict(lambda: ([], []))
    for index, (tick, seen) in enumerate(zip(ticks, observed)):
        per_system = defaultdict(list)
        for sat in seen:
            per_system[sat[0]].append(sat)
        available = {}
        if receiver_points[index]:
            for sat in seen:
                offset = cursor[sat]
                data = positions[sat]
                cursor[sat] += 1
                source = data.source[offset]
                if source:
                    points = data.point_count[offset]
                    available[sat] = (data.xyz[offset], source, points)
                    source_name = SOURCES[source - 1]
                    if points:
                        interpolated[source_name, points] += 1
                else:
                    source_name = "unavailable"
                used_sources[source_name] += 1
                source_spans.setdefault(source_name, [tick, tick])[1] = tick
        calculated = {}
        for system in groups:
            members = seen if system == "ALL" else per_system[system]
            usable = tuple(sat for sat in members if sat in available)
            counts = Counter(available[sat][1] for sat in usable)
            if not receiver_points[index]:
                result, reason = None, "reference_orbit_unavailable"
            elif len(usable) < 4:
                result, reason = None, "fewer_than_4_satellites"
            else:
                if usable not in calculated:
                    calculated[usable] = calculate_dop(receiver[index], [available[sat][0] for sat in usable])
                result = calculated[usable]
                reason = "valid" if result else "rank_deficient"
            status[system, reason] += 1
            if result:
                x, y = valid_series[system]
                x.append(tick)
                y.append(result["pdop"])
            mix = any(source <= 3 for source in counts) and any(source > 3 for source in counts)
            if mix:
                mixed[system] += 1
            if out.write_csv:
                dop = tuple(result[key] for key in ("pdop", "gdop", "tdop")) if result else (None,) * 3
                rows.append((utc_text(tick), system, len(members), len(usable), reason, *dop, receiver_points[index],
                             *(counts[source_id] for source_id in range(1, 6)),
                             sum(available[sat][2] > 1 for sat in usable), "precise+broadcast" if mix else "",
                             " ".join(usable)))

    out.table("pdop_epochs", columns, rows)
    out.table("pdop_status", ("system", "status", "epoch_count"),
              ((system, reason, count) for (system, reason), count in sorted(status.items())))
    out.table("pdop_sources", ("source", "satellite_epoch_count"), sorted(used_sources.items()))
    coverage_rows = [(source, count, *(utc_text(tick) for tick in source_spans[source]))
                     for source, count in sorted(used_sources.items())]
    out.table("pdop_source_coverage", ("source", "satellite_epoch_count", "first_utc", "last_utc"), coverage_rows)
    out.table("pdop_local_precise_products", ("file", "first_sample_utc", "last_sample_utc"),
              ((name, utc_text(first), utc_text(last)) for name, first, last in local_coverage))
    out.table("pdop_interpolation", ("source", "points", "count"),
              [(source, points, count) for (source, points), count in sorted(interpolated.items())]
              + [("receiver", points, count) for points, count in sorted(Counter(receiver_points).items())])
    summary = [(system, len(values), float(np.mean(values)), float(np.median(values)), float(np.percentile(values, 95)))
               for system, (_, values) in sorted(valid_series.items())]
    out.table("pdop_summary", ("system", "count", "mean", "median", "p95"), summary)
    if out.maneuver_monitor is not None:
        for system, (times, values) in valid_series.items():
            out.maneuver_monitor.add_series("pdop", system, "PDOP", "", times, values)
    notes.extend([
        "接收机和卫星位置以各自地固坐标直接计算，未进行惯性系与 ECEF 转换。采用与原 DOPTool 一致的单接收机钟差列。",
        "精密星历采用自适应 Lagrange/Neville 内插（前后各至多四点），接收机参考轨道采用分量线性内插。"
        "精确命中使用原始样本，双侧覆盖内插，间隔上限为两个标称采样周期。",
        f"自动下载{'开启' if options['download'] else '关闭'}。星历来源按卫星×历元去重计数。",
    ])
    for name, first, last in local_coverage:
        notes.append(f"本地精密产品 {name} 的观测卫星样本范围 {utc_text(first)} 至 {utc_text(last)}。")
    for source, count, first, last in coverage_rows:
        notes.append(f"{source} 使用 {count} 个卫星历元。时间范围 {first} 至 {last}。")
    for (source, points), count in sorted(interpolated.items()):
        notes.append(f"{source} 采用 {points} 点的位置有 {count} 个卫星历元。")
    for points, count in sorted(Counter(receiver_points).items()):
        notes.append(f"接收机位置 {points} 点（0 表示缺测）共 {count} 个历元。")
    for system in groups:
        notes.append(f"PDOP {system} 精密与广播星历混用 {mixed[system]} 个历元。")
    for (system, reason), count in sorted(status.items()):
        notes.append(f"PDOP {system} {reason} 共 {count} 个历元。")
    for system, count, mean, median, p95 in summary:
        notes.append(f"PDOP {system} 有效 {count} 个历元，均值 {mean:.3f}，中位数 {median:.3f}，P95 {p95:.3f}。")
    if out.plots_enabled:
        with out.figure("pdop_timeseries") as (axis,):
            axis.set_ylabel("PDOP")
            if valid_series:
                lowest = min(min(values) for _, values in valid_series.values())
                highest = max(max(values) for _, values in valid_series.values())
                if lowest > 0 and highest / lowest > 100:
                    axis.set_yscale("log")
                    axis.set_ylabel("PDOP (log scale)")
                for system, (x, y) in sorted(valid_series.items()):
                    time_series(axis, x, y, system, scatter=True, limit=None)
                combined = next((row for row in summary if row[0] == "ALL"), None)
                if combined is not None:
                    axis.axhline(combined[-1], label="ALL P95", color="#536979", linewidth=0.8, linestyle="--")
                legend(axis)
            else:
                empty_axes(axis)

