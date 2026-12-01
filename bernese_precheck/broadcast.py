"""RINEX NAV 2/3 position fallback based on FAST and RTKLIB."""

from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
import re

import numpy as np

from .products import product_lines
from .timebase import TICKS, calendar_ticks
from .vendor.nav2posclk import getEarthRot, getGME, kepler_position

HALF_WEEK = 302400
MAX_AGE = {"G": 7200, "J": 7200, "E": 14400, "C": 21600, "I": 7200, "R": 1800, "S": 360}


@dataclass(frozen=True)
class Ephemeris:
    toe: int
    parameters: tuple


def _fields(line, begin):
    return tuple(float(field.replace(b"D", b"E").replace(b"d", b"e")) if field.strip() else np.nan
                 for field in (line[index:index + 19] for index in range(begin, begin + 76, 19)))


@lru_cache(maxsize=8)
def read_nav(path):
    """Read healthy broadcast ephemerides, including GLONASS 3.05 records."""
    lines = product_lines(path)
    first = next(lines, b"")
    if first[60:80].strip() != b"RINEX VERSION / TYPE":
        raise ValueError("缺少 RINEX NAV 文件头")
    version = float(first[:9])
    if not 2 <= version < 4 or first[20:21] not in (b"N", b"G", b"H", b"J", b"L"):
        raise ValueError(f"广播产品需要 RINEX 2/3 NAV，实际版本 {version:g}")
    if not any(line[60:80].strip() == b"END OF HEADER" for line in lines):
        raise ValueError("广播星历缺少 END OF HEADER")
    results = defaultdict(dict)
    for line in lines:
        if not line.strip():
            continue
        if version >= 3:
            if not re.match(rb"^[A-Z]\d{2} ", line):
                continue
            prn = line[:3].decode("ascii")
            offset = 4
        else:
            system = {"G": "R", "H": "S", "J": "J", "L": "E"}.get(chr(first[20]), "G")
            if not line[:2].strip().isdigit():
                continue
            prn = f"{system}{int(line[:2]):02}"
            offset = 3
        system = prn[0]
        if system not in MAX_AGE:
            continue
        count = 4 if system == "R" and version >= 3.05 else 3 if system in {"R", "S"} else 7
        body = [next(lines, b"") for _ in range(count)]
        if any(not record for record in body):
            raise ValueError(f"{prn} 导航记录截断")
        time = line[offset:offset + 19].decode("ascii").split()
        if len(time) != 6:
            raise ValueError(f"{prn} 导航记录时刻截断")
        if version < 3:
            year = int(time[0])
            time[0] = 1900 + year if year >= 80 else 2000 + year
        scale = {"C": "BDT", "R": "UTC", "E": "GAL", "J": "QZS", "I": "IRN"}.get(system, "GPS")
        toc = calendar_ticks(*time, scale)
        fields = tuple(_fields(record, offset) for record in body)
        if system in {"R", "S"}:
            if fields[0][3] != 0 or not np.isfinite([item[:3] for item in fields[:3]]).all():
                continue
            values = tuple(tuple(fields[axis][index] * 1_000 for axis in range(3)) for index in range(3))
            if any(values[0]):
                results[prn].setdefault(toc, Ephemeris(toc, values))
            continue
        _, crs, delta_n, m0 = fields[0]
        cuc, eccentricity, cus, sqrt_a = fields[1]
        toe, cic, right_ascension, cis = fields[2]
        inclination, crc, argument, right_ascension_rate = fields[3]
        inclination_rate = fields[4][0]
        health = fields[5][1]
        parameters = (sqrt_a, delta_n, m0, eccentricity, argument, cuc, cus, crc, crs, cic, cis,
                      inclination, inclination_rate, right_ascension_rate, toe, right_ascension)
        if health != 0 or not np.isfinite(parameters).all() or not (0 <= eccentricity < 1 and sqrt_a > 0):
            continue
        # Resolve seconds of week against the nearby clock epoch, including week rollover.
        origin = 14 * TICKS if system == "C" else 0
        week = 2 * HALF_WEEK * TICKS
        toe_ticks = round(toe * TICKS)
        delta = (toe_ticks - (toc - origin) % week + week // 2) % week - week // 2
        epoch = toc + delta
        results[prn].setdefault(epoch, Ephemeris(epoch, parameters))
    if not results:
        raise ValueError("广播星历无健康且可用的记录")
    return results


def nav_series(paths, notes):
    records = defaultdict(dict)
    for path in sorted(set(paths)):
        try:
            navigation = read_nav(path)
        except (OSError, EOFError, ValueError) as error:
            notes.append(f"无法读取广播产品 {path}：{error}。")
            continue
        for satellite, product in navigation.items():
            for tick, record in product.items():
                records[satellite].setdefault(tick, record)
        notes.append(f"广播产品 {path.name} 含 {len(navigation)} 颗卫星的健康星历。")
    return {sat: [records[sat][tick] for tick in sorted(records[sat])] for sat in records}


def broadcast_positions(satellite, records, queries):
    positions = np.full((len(queries), 3), np.nan)
    if not records or not len(queries):
        return positions
    system = satellite[0]
    toes = np.array([record.toe for record in records], dtype=np.int64)
    after = np.searchsorted(toes, queries)
    left = np.maximum(after - 1, 0)
    right = np.minimum(after, len(toes) - 1)
    index = np.where(abs(queries - toes[left]) <= abs(queries - toes[right]), left, right)
    delta = (queries - toes[index]) / TICKS
    for selected in np.unique(index):
        match = (index == selected) & (abs(delta) <= MAX_AGE[system])
        if not match.any():
            continue
        elapsed = delta[match]
        p = records[selected].parameters
        if system == "R":
            calculated = _glonass(p, elapsed)
        elif system == "S":
            position, velocity, acceleration = map(np.asarray, p)
            calculated = position + elapsed[:, None] * velocity + 0.5 * elapsed[:, None]**2 * acceleration
        else:
            geo = system == "C" and (int(satellite[1:]) <= 5 or int(satellite[1:]) >= 59)
            calculated = kepler_position(p[0], getGME(system), p[1], elapsed, *p[2:14],
                                         getEarthRot(system), *p[14:], geo=geo)
        calculated[np.linalg.norm(calculated, axis=1) < 1e6] = np.nan
        positions[match] = calculated
    return positions


def _glonass(parameters, elapsed):
    """GLONASS broadcast integration, following RTKLIB ephemeris.c (RK4)."""
    position, velocity, acceleration = map(np.asarray, parameters)
    state = np.tile(np.r_[position, velocity], (len(elapsed), 1))
    steps = np.maximum(1, np.ceil(abs(elapsed) / 60)).astype(int)
    step = (elapsed / steps)[:, None]
    omega, gm = 7.292115e-5, 3.9860044e14

    def derivative(x):
        xyz = x[:, :3]
        radius2 = np.sum(xyz * xyz, axis=1)
        f = gm / radius2**1.5
        j2 = 1.5 * 1.0826257e-3 * f * 6378136.0**2 / radius2
        c = -f - j2 * (1 - 5 * x[:, 2]**2 / radius2)
        out = x.copy()
        out[:, :3] = x[:, 3:]
        out[:, 3] = (c + omega**2) * x[:, 0] + 2 * omega * x[:, 4] + acceleration[0]
        out[:, 4] = (c + omega**2) * x[:, 1] - 2 * omega * x[:, 3] + acceleration[1]
        out[:, 5] = (c - 2 * j2) * x[:, 2] + acceleration[2]
        return out

    for index in range(max(steps)):
        h = np.where(index < steps[:, None], step, 0)
        k1 = derivative(state)
        k2 = derivative(state + h * k1 / 2)
        k3 = derivative(state + h * k2 / 2)
        k4 = derivative(state + h * k3)
        state += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return state[:, :3]

