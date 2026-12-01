"""Discover and merge the input files for one spacecraft receiver."""

import csv
import gzip
import re
from datetime import datetime, timedelta
from decimal import Decimal, InvalidOperation
from io import BytesIO
from itertools import chain
import shutil
import subprocess
from collections import Counter, defaultdict
from dataclasses import dataclass
from math import isfinite
from statistics import median

from .timebase import TICKS, calendar_ticks, config_ticks, csv_utc_ticks, utc_text
from .vendor.rinex_records import data_lines, read_header


@dataclass
class Observations:
    epochs: dict
    source_files: dict
    original: dict
    nominal: int
    epoch_steps: dict
    obs_types: dict
    raw_strength: dict
    comments: list
    arc_breaks: set
    duplicates: int
    conflicts: int


def open_product(path):
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rb")
    if path.suffix.lower() == ".z":
        gzip_exe = shutil.which("gzip") or shutil.which("gzip.exe")
        if not gzip_exe:
            raise ValueError("读取 .Z 产品需要 PATH 上的 gzip")
        result = subprocess.run([gzip_exe, "-dc", "--", str(path)], capture_output=True, check=False)
        if result.returncode:
            raise ValueError(f".Z 解压失败：{result.stderr.decode(errors='replace').strip()}")
        return BytesIO(result.stdout)
    return path.open("rb")


def discover(root, excluded=()):
    files = defaultdict(list)
    for path in sorted(root.rglob("*")):
        if not path.is_file() or any(path.is_relative_to(folder) for folder in excluded):
            continue
        name = path.name.lower()
        uncompressed = name.removesuffix(".gz").removesuffix(".z")
        observation_suffix = uncompressed.endswith('.rnx') or bool(re.search(r'\.\d{2}o$', uncompressed))
        if name in {"maneuvers.csv", "maneuver_events.csv"}:
            files["maneuvers"].append(path)
        elif name.endswith("posvel.csv"):
            files["orbit"].append(path)
        elif name.endswith("att.csv"):
            files["attitude"].append(path)
        elif uncompressed.endswith((".sp3", ".pre", ".eph_m")):
            files["sp3"].append(path)
        elif observation_suffix or uncompressed.endswith(".nav") or (
            len(uncompressed.rsplit(".", 1)[-1]) == 3
            and uncompressed[-1:] in "ngplq"
            and uncompressed[-3:-1].isdigit()
        ):
            try:
                with open_product(path) as stream:
                    first = stream.readline(256)
            except (OSError, EOFError, ValueError) as error:
                files["invalid"].append((path, str(error)))
                continue
            if first[60:80].strip() != b"RINEX VERSION / TYPE":
                files["invalid"].append((path, "缺少 RINEX 文件头"))
            elif first[20:21] == b"O" and observation_suffix:
                files["observation"].append(path)
            elif first[20:21] in (b"N", b"G", b"H", b"J", b"L"):
                files["nav"].append(path)
    return files


def _read_epochs(stream, types, width, scale, strength_unit, use_lli=True):
    tick = flag = None
    observations = {}
    for line, record_epoch, sat, fields in data_lines(stream, types, width):
        if line.startswith(b">"):
            if tick is not None:
                yield tick, observations, flag
            tick, observations = None, {}
            if record_epoch is not None:
                tick = calendar_ticks(*(part.decode("ascii") for part in line[1:31].split()), scale)
                flag = int(line[31:32])
        if tick is None or sat is None:
            continue
        record = observations.setdefault(sat, {})
        body = line.rstrip(b"\r\n")
        for code, start in fields:
            raw = body[start:start + 14].strip()
            value = float(raw) if raw else None
            if value is not None and (not isfinite(value) or value == 0 or value <= -999999999):
                value = None
            lli = body[start + 14:start + 15].strip() if use_lli and code.startswith("L") and width == 16 else b""
            if lli and lli != b"0":
                record[code] = (value, int(lli))
            elif value is not None:
                record[code] = (value, strength_unit) if code.startswith("S") and strength_unit != "dB-Hz" else value
    if tick is not None:
        yield tick, observations, flag


def load_observations(paths, in_window, notes, *, use_lli=True):
    epochs, sources, original = {}, defaultdict(set), {}
    file_steps, obs_types = {}, defaultdict(dict)
    marker_names, receiver_ids = set(), set()
    comments, raw_strength, arc_breaks = [], {}, set()
    duplicate_count, conflicts = 0, 0
    for path in paths:
        with open_product(path) as stream:
            header, types, width = read_header(stream)
            for system, codes in types.items():
                obs_types[system].update(dict.fromkeys(codes))
            fields = defaultdict(list)
            for line in header:
                fields[line[60:80].strip()].append(line[:60])
            file_comments = [value.decode("ascii", "replace").strip() for value in fields[b"COMMENT"]]
            comments.extend(file_comments)
            signal_units = [unit.decode("ascii", "replace").strip().upper()
                            for unit in fields[b"SIGNAL STRENGTH UNIT"]]
            strength_unit = next((unit for unit in signal_units if unit and unit.replace("-", "") != "DBHZ"), "dB-Hz")
            if any("NOT DBHZ" in comment.upper().replace("-", "") or "S UNIT IS SOURCE" in comment.upper()
                   for comment in file_comments):
                strength_unit = "source_dB"
            raw_strength[path] = strength_unit != "dB-Hz"
            marker = fields[b"MARKER NAME"]
            receiver = fields[b"REC # / TYPE / VERS"]
            if marker and marker[0].strip():
                marker_names.add(marker[0].strip().upper())
            if receiver and receiver[0][:20].strip():
                receiver_ids.add(receiver[0][:20].strip().upper())
            if len(marker_names) > 1 or len(receiver_ids) > 1:
                raise ValueError(f"发现不同接收机，请分开运行。MARKER NAME={sorted(marker_names)}，REC #={sorted(receiver_ids)}")
            if fields[b"INTERVAL"]:
                interval = round(float(fields[b"INTERVAL"][0][:10]) * TICKS)
                if interval > 0:
                    file_steps[path] = interval
            first_time = fields[b"TIME OF FIRST OBS"]
            declared = first_time[0][48:51].strip() if first_time else b""
            system = header[0][40:41]
            assumed = {b"R": "GLO", b"E": "GAL", b"C": "BDT", b"J": "QZS", b"I": "IRN"}.get(system, "GPS")
            scale = declared.decode("ascii") or assumed
            if not declared:
                notes.append(f"{path.name} 未声明观测时标，按 {scale} 读取。")
            original[path] = []
            for tick, records, flag in _read_epochs(stream, types, width, scale, strength_unit, use_lli):
                if not in_window(tick):
                    continue
                original[path].append(tick)
                if flag == 1:
                    arc_breaks.add(tick)
                if tick not in epochs:
                    epochs[tick] = records
                else:
                    duplicate_count += 1
                    existing = epochs[tick]
                    previous = ", ".join(str(item) for item in sorted(sources[tick]))
                    for sat, values in records.items():
                        merged = existing.setdefault(sat, {})
                        for code, value in values.items():
                            if code not in merged:
                                merged[code] = value
                            elif merged[code] is not None and merged[code] != value:
                                old = merged[code]
                                old_value, new_value = obs_value(old), obs_value(value)
                                if code.startswith("L") and (old_value is None or new_value is None):
                                    lli = (old[1] if isinstance(old, tuple) else 0) | (
                                        value[1] if isinstance(value, tuple) else 0
                                    )
                                    merged[code] = (new_value if old_value is None else old_value, lli)
                                else:
                                    merged[code] = None
                                    conflicts += 1
                                    notes.append(f"{utc_text(tick)} {sat}/{code} 冲突。已有来源 {previous}，新增来源 {path}。")
                sources[tick].add(path)
    ordered = dict(sorted(epochs.items()))
    for path, times in original.items():
        if path not in file_steps:
            gaps = Counter(after - before for before, after in zip(times, times[1:]) if after > before)
            if gaps:
                file_steps[path] = gaps.most_common(1)[0][0]
    nominal = Counter(file_steps.values()).most_common(1)[0][0] if file_steps else TICKS
    epoch_steps = {tick: min(file_steps.get(path, nominal) for path in sources[tick]) for tick in ordered}
    for before, after in zip(ordered, list(ordered)[1:]):
        if epoch_steps[before] != epoch_steps[after]:
            arc_breaks.add(after)
    if len(set(file_steps.values())) > 1:
        notes.append("不同观测文件的采样步长不同。差分按文件步长计算并在变更处切弧，重叠区采用较短步长。")
        for path, step in file_steps.items():
            notes.append(f"{path.name} 标称间隔 {step / TICKS:g} s。")
    notes.append(f"合并识别重复历元 {duplicate_count} 条，排除冲突观测字段 {conflicts} 个。")
    return Observations(ordered, sources, original, nominal, epoch_steps, obs_types, raw_strength,
                        list(dict.fromkeys(comments)), arc_breaks, duplicate_count, conflicts)


def filtered_epochs(observations, systems, excluded, frequencies):
    if not systems and not excluded and not frequencies:
        return observations.epochs
    return {
        tick: {
            sat: {code: value for code, value in record.items()
                  if not frequencies or f"{sat[0]}_{code[1:]}" in frequencies}
            for sat, record in satellites.items()
            if sat not in excluded and (not systems or sat[0] in systems)
        }
        for tick, satellites in observations.epochs.items()
    }


def _merge_csv(paths, in_window, notes, parse, skip_comments=False):
    records = {}
    origins = {}
    for path in paths:
        encoding = "utf-8-sig"
        try:
            with path.open(encoding=encoding) as stream:
                stream.readline()
        except UnicodeDecodeError:
            encoding = "gb18030"
        with path.open(encoding=encoding, newline="") as stream:
            if skip_comments:
                comments = []
                for line in stream:
                    if line.startswith("#"):
                        comments.append(line)
                    elif line.strip():
                        # The samples put the CSV column names in the last comment.
                        header = next((item[1:].strip() for item in reversed(comments)
                                       if item[1:].lstrip().startswith("UTC,")), None)
                        stream = chain([header, line], stream) if header and not line.startswith("UTC,") else chain([line], stream)
                        break
            for index, row in enumerate(csv.DictReader(stream), start=2):
                try:
                    tick, value = parse(row)
                except (KeyError, ValueError, TypeError) as error:
                    raise ValueError(f"{path.name} 记录 {index} 格式错误: {error}") from error
                if not in_window(tick):
                    continue
                if tick not in records:
                    records[tick] = value
                    origins[tick] = path
                elif records[tick] is not None and records[tick] != value:
                    notes.append(f"{utc_text(tick)} CSV 记录冲突，排除此点。来源 {origins[tick]} 与 {path}。")
                    records[tick] = None
    return dict(sorted(records.items()))


def load_orbit(paths, notes):
    def parse(row):
        columns = {key.strip().lower(): value for key, value in row.items() if key is not None}
        values = []
        for name in ('x', 'y', 'z', 'vx', 'vy', 'vz'):
            unit_name = name + ('(m/s)' if name.startswith('v') else '(m)')
            matches = [key for key in (name, unit_name) if key in columns]
            if len(matches) != 1:
                raise ValueError(f"轨道列 {name} 缺失或重复")
            values.append(float(columns[matches[0]]))

        week = next((key for key in columns if re.fullmatch(r'gps[_ ]?week', key)), None)
        second = next((key for key in columns if re.fullmatch(r'gps[_ ]?seconds?', key)), None)
        utc = next((key for key in columns if 'utc' in key), None)
        gpst = next((key for key in columns if 'gpst' in key or key in ('gps', 'gps_time', 'gps time')), None)
        unix = next((key for key in columns if 'unix' in key), None)
        excluded = {'x', 'y', 'z', 'vx', 'vy', 'vz', 'x(m)', 'y(m)', 'z(m)',
                    'vx(m/s)', 'vy(m/s)', 'vz(m/s)', week, second}
        generic = next((key for key in columns if key not in excluded), None)
        if utc:
            text = columns[utc].strip()
            tick = config_ticks(text) if re.search(r'(?:z|[+-]\d\d:\d\d)$', text, re.I) else csv_utc_ticks(text)
        elif gpst:
            text = columns[gpst].strip().replace('T', ' ')
            if re.search(r'(?:z|[+-]\d\d:\d\d)$', text, re.I):
                raise ValueError('GPST 时间不应带 UTC 时区标记')
            day, clock = text.split()
            tick = calendar_ticks(*day.split('-'), *clock.split(':'), 'GPS')
        elif unix:
            seconds = Decimal(columns[unix])
            if not seconds.is_finite():
                raise ValueError('unix 秒必须为有限数值')
            whole = int(seconds // 1)
            instant = datetime(1970, 1, 1) + timedelta(seconds=whole)
            tick = csv_utc_ticks(instant.isoformat()) + round((seconds - whole) * TICKS)
        elif week and second:
            week_value = Decimal(columns[week])
            seconds = Decimal(columns[second])
            if not week_value.is_finite() or week_value < 0 or week_value != int(week_value):
                raise ValueError('gps_week 必须为非负整数')
            if not seconds.is_finite() or not 0 <= seconds < 604800:
                raise ValueError('gps_second 必须在 [0, 604800) 内')
            tick = int(week_value) * 604800 * TICKS + round(seconds * TICKS)
        elif generic:
            text = columns[generic].strip()
            tick = config_ticks(text) if re.search(r'(?:z|[+-]\d\d:\d\d)$', text, re.I) else csv_utc_ticks(text)
        else:
            raise ValueError('缺少轨道时间列或完整的 gps_week/gps_second')
        value = tuple(values)
        return tick, value if all(map(isfinite, value)) else None

    try:
        return _merge_csv(paths, lambda _: True, notes, parse)
    except InvalidOperation as error:
        raise ValueError('轨道时间数值无效') from error


def load_attitude(paths, in_window, notes):
    mismatched = Counter()

    def parse(row):
        tick = csv_utc_ticks(row["UTC"])
        delta = abs(tick / TICKS - float(row["gps_seconds"]))
        if delta > 0.001:
            mismatched["count"] += 1
            mismatched["max"] = max(delta, mismatched["max"])
        angles = tuple(float(row[key]) for key in ("roll_deg", "pitch_deg", "yaw_deg"))
        return tick, angles if all(map(isfinite, angles)) else None

    result = _merge_csv(paths, in_window, notes, parse, skip_comments=True)
    if mismatched:
        notes.append(f"姿态 UTC 与 gps_seconds 不一致 {mismatched['count']} 条，最大偏差 {mismatched['max']:.6g} s，使用 UTC。")
    return result


def nominal_step(times):
    values = list(times)
    return median(after - before for before, after in zip(values, values[1:])) if len(values) >= 2 else 0


def obs_value(value):
    return value[0] if isinstance(value, tuple) else value

