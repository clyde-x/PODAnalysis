"""Local GNSS products, FAST download sources, and orbit interpolation."""

from collections import defaultdict
from datetime import datetime, time
from functools import lru_cache
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import NamedTemporaryFile
from urllib.parse import urlsplit

import numpy as np

from .inputs import load_orbit, nominal_step, open_product
from .timebase import TICKS, calendar_ticks
from .vendor.fast_download_sources import FTP_S
from .vendor.fast_download_time import ReplaceTimeWildcard
from .vendor.interpolation import window_interpolate


class ProductCache:
    def __init__(self, directory, download, timeout, notes):
        self.directory = directory
        self.enabled = download
        self.timeout = timeout
        self.notes = notes
        self.curl = shutil.which("curl") or shutil.which("curl.exe")
        self.attempted = {}

    def get(self, product, day, validate):
        key = (product, day)
        if key not in self.attempted:
            self.attempted[key] = self._get(product, day, validate)
        return self.attempted[key]

    def _get(self, product, day, validate):
        for template in FTP_S[product]:
            expanded = ReplaceTimeWildcard(template, datetime.combine(day, time()))
            url_match = re.search(r"(?:https?|ftps?)://\S+", expanded)
            if not url_match:
                continue
            url = url_match.group()
            name = Path(urlsplit(url).path).name
            target = self.directory / name
            if target.is_file():
                try:
                    validate(target)
                    self.notes.append(f"{product} {day} 缓存命中 {name}。")
                    return target
                except (OSError, EOFError, ValueError) as error:
                    self.notes.append(f"{product} 缓存 {name} 无效：{error}。")
            if not self.enabled:
                continue
            if not self.curl:
                self.notes.append("找不到 curl，跳过自动星历下载。")
                return None
            self.directory.mkdir(parents=True, exist_ok=True)
            with NamedTemporaryFile(dir=self.directory, prefix=".download-", suffix="".join(target.suffixes),
                                    delete=False) as temp:
                staging = Path(temp.name)
            try:
                command = [self.curl, "--fail", "--silent", "--show-error", "--location",
                           "--connect-timeout", str(min(5, self.timeout)), "--max-time", str(self.timeout),
                           "--output", str(staging)]
                if "--ftp-user anonymous" in expanded:
                    command.extend(["--user", "anonymous:fast@whu.edu.com"])
                result = subprocess.run([*command, url], capture_output=True, text=True,
                                        timeout=self.timeout + 2, check=False)
                if result.returncode:
                    self.notes.append(f"{product} {day} 下载失败 {url}。{result.stderr.strip()}")
                    continue
                validate(staging)
                staging.replace(target)
                self.notes.append(f"{product} {day} 下载成功 {url}。")
                return target
            except (OSError, EOFError, ValueError, subprocess.TimeoutExpired) as error:
                self.notes.append(f"{product} {day} 下载或校验失败 {url}。{error}")
            finally:
                staging.unlink(missing_ok=True)
        return None


def product_lines(path):
    with open_product(path) as stream:
        yield from stream


@lru_cache(maxsize=8)
def read_sp3(path, reject_conflicts=False):
    """Read SP3/PRE positions in metres, preserving the declared time scale."""
    positions = defaultdict(dict)
    scale, step = "GPS", 0
    lines = product_lines(path)
    first = next(lines, b"")
    if not re.match(rb"^#[a-d][PV]", first, re.IGNORECASE):
        raise ValueError("无有效 SP3/PRE 文件头")
    frame, agency = first[46:51].strip(), first[56:60].strip()
    if frame.upper().startswith((b"J2000", b"EME20", b"ICRF", b"GCRF", b"ECI")):
        raise ValueError(f"星历 {frame.decode('ascii', 'replace')} 为惯性坐标，输入需要 ECEF")
    tick = None
    for line in lines:
        if line.startswith(b"##"):
            header = line.split()
            if len(header) < 4:
                raise ValueError("SP3 采样间隔头部截断")
            step = round(float(header[3]) * TICKS)
        elif line.startswith(b"%c"):
            declared = line[9:12].strip().decode("ascii")
            if declared and declared.lower() != "ccc":
                scale = declared
        elif line.startswith(b"*"):
            parts = line[1:].split()
            if len(parts) < 6:
                raise ValueError("SP3 历元记录截断")
            tick = calendar_ticks(*(item.decode("ascii") for item in parts[:6]), scale)
        elif tick is not None and re.match(rb"^P[A-Z]\d\d", line):
            if len(line) < 46:
                continue
            sat = line[1:4].decode("ascii")
            xyz = tuple(float(line[start:start + 14]) * 1_000 for start in (4, 18, 32))
            if all(np.isfinite(xyz)) and max(map(abs, xyz)) < 9e8 and any(xyz):
                records = positions[sat]
                if reject_conflicts and tick in records and records[tick] != xyz:
                    records[tick] = None
                else:
                    records.setdefault(tick, xyz)
    if not positions:
        raise ValueError("SP3/PRE 中无有效位置")
    return (frame, agency, step), positions



class OrbitSeries:
    def __init__(self, records, step, precise):
        self.ticks = np.array(sorted(records), dtype=np.int64)
        self.values = np.array([records[tick][:3] if records[tick] is not None else (np.nan,) * 3
                                for tick in self.ticks])
        self.step = step or nominal_step(self.ticks)
        self.precise = precise

    def sample(self, queries, *, details=False):
        indices = np.searchsorted(self.ticks, queries)
        size = len(self.ticks)
        xyz = np.full((len(queries), 3), np.nan)
        points = np.zeros(len(queries), dtype=np.int8)
        info = [dict(method="unavailable", reason="outside_coverage", nodes=()) for _ in queries] if details else None
        if not size:
            return (xyz, points, info) if details else (xyz, points)
        safe = np.minimum(indices, size - 1)
        exact = self.ticks[safe] == queries
        valid_exact = exact & np.isfinite(self.values[safe, 0])
        xyz[valid_exact], points[valid_exact] = self.values[safe[valid_exact]], 1
        if details:
            for row in np.flatnonzero(exact):
                info[row] = dict(method="exact" if valid_exact[row] else "unavailable",
                                 reason="" if valid_exact[row] else "invalid_exact_point",
                                 nodes=(int(self.ticks[safe[row]]),))
        for row in np.flatnonzero(~exact & (indices > 0) & (indices < size)):
            tick, index = queries[row], indices[row]
            left, right = self.ticks[index - 1:index + 1]
            if right - left > 2 * self.step or not np.isfinite(self.values[index - 1:index + 1, 0]).all():
                if details:
                    reason = "gap_exceeds_two_steps" if right - left > 2 * self.step else "invalid_bracketing_point"
                    info[row] = dict(method="unavailable", reason=reason, nodes=(int(left), int(right)))
                continue
            half = min(4, index, size - index) if self.precise else 1
            while half > 1:
                window = slice(index - half, index + half)
                if (np.diff(self.ticks[window]) <= 2 * self.step).all() and np.isfinite(self.values[window, 0]).all():
                    break
                half -= 1
            start, stop = index - half, index + half
            if half == 1:
                fraction = (tick - left) / (right - left)
                xyz[row] = (1 - fraction) * self.values[index - 1] + fraction * self.values[index]
            else:
                origin = self.ticks[start]
                offsets = tuple(map(int, self.ticks[start:stop] - origin))
                weights = neville_weights(offsets, int(tick - origin))
                xyz[row] = weights @ self.values[start:stop]
            points[row] = 2 * half
            if details:
                info[row] = dict(method="linear" if half == 1 else "lagrange_neville", reason="",
                                 nodes=tuple(map(int, self.ticks[start:stop])))
        return (xyz, points, info) if details else (xyz, points)


@lru_cache(maxsize=24_000)
def neville_weights(offsets, target):
    weights, _ = window_interpolate(offsets, np.eye(len(offsets)), target)
    return weights


def sp3_series(paths, satellites, notes, coverage=None):
    groups = defaultdict(lambda: defaultdict(dict))
    origins = defaultdict(list)
    for path in sorted(set(paths)):
        try:
            group, positions = read_sp3(path)
        except (OSError, EOFError, ValueError, IndexError) as error:
            notes.append(f"无法读取精密产品 {path}：{error}。")
            continue
        usable = satellites.intersection(positions)
        if not usable:
            notes.append(f"{path.name} 不含本次观测的 GNSS PRN。")
            continue
        if coverage is not None:
            first = min(min(positions[satellite]) for satellite in usable)
            last = max(max(positions[satellite]) for satellite in usable)
            coverage.append((path.name, first, last))
        origins[group].append(path.name)
        for satellite in usable:
            combined = groups[group][satellite]
            differences = sum(tick in combined and combined[tick] != xyz
                              for tick, xyz in positions[satellite].items())
            if differences:
                notes.append(f"{path.name} {satellite} 与同组精密产品有 {differences} 个不同的重叠点，沿用先读取值。")
            for tick, xyz in positions[satellite].items():
                combined.setdefault(tick, xyz)
    products = defaultdict(list)
    for group, satellites_in_group in groups.items():
        frame, agency, step = group
        notes.append(f"精密星历 {agency.decode(errors='replace')} 坐标系 {frame.decode(errors='replace')}，"
                     f"采样 {step / TICKS:g} s。文件 {'、'.join(origins[group])}。")
        for satellite, records in satellites_in_group.items():
            products[satellite].append(OrbitSeries(records, step, precise=True))
    return products


SP3_SUFFIXES = (".sp3", ".pre", ".eph_m")


def _is_sp3(path):
    name = path.name.lower()
    for suffix in (".gz", ".z"):
        if name.endswith(suffix):
            name = name[:-len(suffix)]
    return name.endswith(SP3_SUFFIXES)


def load_reference_orbit(paths, notes):
    """读取接收机参考轨道：CSV 与 SP3/PRE 均可，返回 {tick: xyz}。

    CSV 沿用 load_orbit 的时间列解析；SP3 读取其中全部卫星的位置点，
    星载参考轨道文件通常只含一个航天器 PRN（如 L88）。SP3 位置为 ECEF 米。
    """
    paths = sorted(set(paths))
    csv_paths = [path for path in paths if path.suffix.lower() == ".csv"]
    sp3_paths = [path for path in paths if _is_sp3(path)]
    skipped = [path for path in paths if path not in csv_paths and path not in sp3_paths]

    records = {}
    if csv_paths:
        records.update(load_orbit(csv_paths, notes))
    for path in sp3_paths:
        try:
            group, positions = read_sp3(path)
        except (OSError, EOFError, ValueError, IndexError) as error:
            notes.append(f"参考轨道 {path.name} 读取失败：{error}。")
            continue
        count = 0
        for samples in positions.values():
            for tick, xyz in samples.items():
                if xyz is None or any(not np.isfinite(value) for value in xyz):
                    continue
                if tick in records and records[tick][:3] != xyz:
                    notes.append(f"参考轨道 {path.name} {tick} 与已有位置冲突，沿用先读取值。")
                    continue
                records[tick] = xyz
                count += 1
        notes.append(f"参考轨道 {path.name}（SP3，{group[0].decode(errors='replace')}）读取 {count} 个位置点。")
    for path in skipped:
        notes.append(f"参考轨道 {path.name} 类型不受支持，已跳过。")
    return dict(sorted(records.items()))

