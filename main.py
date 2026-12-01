"""Run the single-receiver RINEX analysis from a JSON configuration."""

import argparse
import json
from math import isfinite
from pathlib import Path
import re
import sys

from bernese_precheck.inputs import discover, filtered_epochs, load_attitude, load_observations
from bernese_precheck.products import load_reference_orbit
from bernese_precheck.dual_frequency import filter_dual_frequency
from bernese_precheck.output import Output, attitude, continuity
from bernese_precheck.orbit_comparison import DEFAULT_OUTLIER_PERCENT, match_orbits, orbit_comparison
from bernese_precheck.maneuver_events import resolve_events
from bernese_precheck.maneuver_quality import ManeuverQuality
from bernese_precheck.pdop import pdop
from bernese_precheck.quality import fast_quality, phase_unwrap, precision
from bernese_precheck.report import require_pdf_dependency, write_reports
from bernese_precheck.timebase import TICKS, config_ticks, utc_text


def object_fields(data, name, allowed, required=()):
    if not isinstance(data, dict):
        raise ValueError(f"{name} 必须为 JSON 对象。")
    unknown = set(data).difference(allowed)
    missing = set(required).difference(data)
    if unknown or missing:
        raise ValueError(f"{name} 未知字段 {sorted(unknown)}，必填项缺失 {sorted(missing)}。")
    return data


def string_set(data, key, pattern):
    values = data.get(key, [])
    if not isinstance(values, list) or any(
        not isinstance(value, str) or not re.fullmatch(pattern, value.upper()) for value in values
    ):
        raise ValueError(f"analysis.{key} 必须是格式匹配 {pattern} 的字符串数组。")
    return {value.upper() for value in values}


def boolean(data, key, default):
    value = data.get(key, default)
    if not isinstance(value, bool):
        raise ValueError(f"{key} 必须为 true 或 false。")
    return value


def _parse_append(value, base):
    """解析外部章节：校验结构、兼容 arrangement 拼写、把图片路径解析为绝对路径。"""
    if value is None:
        return []
    if not isinstance(value, list):
        raise ValueError("append 必须为章节对象数组。")
    sections = []
    for index, section in enumerate(value):
        if not isinstance(section, dict):
            raise ValueError(f"append[{index}] 必须为对象。")
        title = section.get("title")
        if not isinstance(title, str) or not title.strip():
            raise ValueError(f"append[{index}].title 必须为非空字符串。")
        # 兼容 arrangement / arangement 两种拼写。
        order = section.get("arrangement", section.get("arangement"))
        if not isinstance(order, list) or any(not isinstance(key, str) or not key.strip() for key in order):
            raise ValueError(f"append[{index}].arrangement 必须为非空字符串数组。")
        if len(order) != len(set(order)):
            raise ValueError(f"append[{index}].arrangement 中存在重复元素。")
        prepared = {"title": title.strip(), "arrangement": [key.strip() for key in order]}
        for key in order:
            if key not in section:
                raise ValueError(f"append[{index}] 缺少 {key} 的定义。")
            item = section[key]
            if key.startswith("img"):
                if not isinstance(item, dict):
                    raise ValueError(f"append[{index}].{key} 必须为含 path/caption 的对象。")
                raw = item.get("path")
                if not isinstance(raw, str) or not raw.strip():
                    raise ValueError(f"append[{index}].{key}.path 必须为非空字符串。")
                image_path = (base / raw).resolve()
                # 路径容错：../out/ 与 ../output/ 都指向输出目录。
                if not image_path.exists():
                    parts = raw.replace("\\", "/").split("/")
                    fixed = ["output" if part == "out" else part for part in parts]
                    if fixed != parts:
                        retry = (base / Path(*fixed)).resolve()
                        if retry.exists():
                            image_path = retry
                if not image_path.is_file():
                    raise ValueError(f"append[{index}].{key}.path 文件不存在：{image_path}")
                prepared[key] = {"path": image_path, "caption": item.get("caption", "")}
            else:
                prepared[key] = item
        sections.append(prepared)
    return sections


def _parse_reference_orbit(value, base):
    """解析参考轨道配置：{path, pattern}；path 可为文件或目录（递归匹配）。

    未配置时返回 None，由调用方回退到输入目录的 *posvel.csv。
    """
    if value is None:
        return None
    if not isinstance(value, dict):
        raise ValueError("reference_orbit 必须为含 path/pattern 的对象。")
    raw_path = value.get("path")
    if not isinstance(raw_path, str) or not raw_path.strip():
        raise ValueError("reference_orbit.path 必须为非空字符串。")
    source = (base / raw_path).resolve()
    if not source.exists():
        raise ValueError(f"reference_orbit.path 不存在：{source}")
    pattern = value.get("pattern", "*")
    if not isinstance(pattern, str) or not pattern.strip():
        raise ValueError("reference_orbit.pattern 必须为非空字符串。")
    return {"path": source, "pattern": pattern.strip()}


def resolve_reference_paths(spec, input_path):
    """由参考轨道配置解析出文件列表；未配置时默认输入目录的 *posvel.csv。"""
    if spec is None:
        return sorted(input_path.rglob("*posvel.csv"))
    source, pattern = spec["path"], spec["pattern"]
    if source.is_file():
        paths = [source]
    else:
        paths = sorted(p for p in source.rglob(pattern) if p.is_file())
    if not paths:
        raise ValueError(f"参考轨道未匹配到文件：{source} / {pattern}")
    return paths


def read_config(path):
    path = path.resolve()
    config = object_fields(json.loads(path.read_text(encoding="utf-8-sig")), "config",
                           {"input", "analysis", "precision", "ephemeris", "output", "orbit", "orbit_outlier_percent",
                            "maneuver_analysis", "comments", "name", "append", "reference_orbit", "lli"},
                           {"input", "output"})
    patterns = config.get("orbit", [])
    if (not isinstance(patterns, list)
            or any(not isinstance(pattern, str) or not pattern.strip() for pattern in patterns)):
        raise ValueError("orbit 必须为匹配模式字符串数组，例如 [\"KIN*.PRE\", \"RED*.PRE\"]。")
    if any(Path(pattern).is_absolute() or ".." in pattern.replace("\\", "/").split("/") for pattern in patterns):
        raise ValueError("orbit 模式必须相对于 input 目录。")
    outlier_percent = config.get("orbit_outlier_percent", DEFAULT_OUTLIER_PERCENT)
    if type(outlier_percent) not in (int, float) or not 0 <= outlier_percent < 100:
        raise ValueError("orbit_outlier_percent 必须是大于等于 0 且小于 100 的百分比数值。")
    analysis = object_fields(config.get("analysis", {}), "analysis",
                             {"system", "exclude_sat", "freq", "timestart", "timeend", "arc_missing_epochs"})
    settings = object_fields(config.get("precision", {}), "precision", {"cn0_min_dbhz", "apply_filters"})
    ephemeris = object_fields(config.get("ephemeris", {}), "ephemeris", {"download", "timeout_seconds"})
    maneuver = object_fields(config.get("maneuver_analysis", {}), "maneuver_analysis",
                             {"enabled", "window_seconds", "major_only", "events_file", "point_window_seconds"})
    maneuver_window = maneuver.get("window_seconds", 900)
    if type(maneuver_window) not in (int, float) or not isfinite(maneuver_window) or maneuver_window <= 0:
        raise ValueError("maneuver_analysis.window_seconds 必须为正数。")
    point_window = maneuver.get("point_window_seconds", 120)
    if type(point_window) not in (int, float) or not isfinite(point_window) or point_window <= 0:
        raise ValueError("maneuver_analysis.point_window_seconds 必须为正数。")
    events_file = maneuver.get("events_file")
    if events_file is not None:
        if not isinstance(events_file, str) or not events_file.strip():
            raise ValueError("maneuver_analysis.events_file 必须为 CSV 路径或 null。")
        events_file = (path.parent / events_file).resolve()
        if not events_file.is_file():
            raise ValueError(f"用户机动列表不存在：{events_file}")
    output = object_fields(config["output"], "output", {"dir", "write_csv", "write_png", "write_pdf"}, {"dir"})
    start, end = (config_ticks(analysis[key]) if analysis.get(key) is not None else None
                  for key in ("timestart", "timeend"))
    if start is not None and end is not None and start > end:
        raise ValueError("timestart 晚于 timeend。")
    cn0 = settings.get("cn0_min_dbhz", 41)
    if type(cn0) not in (int, float) or not isfinite(cn0) or cn0 < 0:
        raise ValueError("cn0_min_dbhz 必须为非负数。")
    arc_missing_epochs = analysis.get("arc_missing_epochs", 5)
    if type(arc_missing_epochs) is not int or arc_missing_epochs < 1:
        raise ValueError("analysis.arc_missing_epochs 必须为正整数。")
    timeout = ephemeris.get("timeout_seconds", 15)
    if type(timeout) is not int or timeout < 1:
        raise ValueError("timeout_seconds 必须为正整数。")
    comments = config.get("comments", [])
    if isinstance(comments, str):
        comments = [comments]
    if isinstance(comments, list):
        comments = [item.strip() for item in comments if isinstance(item, str) and item.strip()]
    elif isinstance(comments, dict):
        cleaned = {}
        for key, value in comments.items():
            if not isinstance(key, str) or not key.strip():
                raise ValueError("comments 对象的键必须为非空字符串（章节名）。")
            if isinstance(value, str):
                text = value.strip()
            elif isinstance(value, list) and all(isinstance(item, str) for item in value):
                text = "\n".join(item.strip() for item in value if item.strip())
            else:
                raise ValueError(f"comments.{key} 必须为字符串或字符串数组。")
            if text:
                cleaned[key.strip()] = text
        comments = cleaned
    else:
        raise ValueError("comments 必须为字符串、字符串数组或章节名到内容的对象。")
    append = _parse_append(config.get("append", []), path.parent)
    reference_orbit = _parse_reference_orbit(config.get("reference_orbit"), path.parent)
    input_path = (path.parent / config["input"]).resolve()
    if not input_path.is_dir():
        raise ValueError(f"输入目录不存在：{input_path}")
    output_path = (path.parent / output["dir"]).resolve()
    return {
        "input": input_path,
        "lli": boolean(config, "lli", True),
        "orbit": patterns,
        "orbit_outlier_percent": outlier_percent,
        "output": output_path,
        "comments": comments,
        "append": append,
        "reference_orbit": reference_orbit,
        "start": start, "end": end,
        "systems": string_set(analysis, "system", "[A-Z]"),
        "excluded": string_set(analysis, "exclude_sat", "[A-Z][0-9]{2}"),
        "frequencies": string_set(analysis, "freq", "[A-Z]_[0-9][A-Z]"),
        "arc_missing_epochs": arc_missing_epochs,
        "cn0": cn0,
        "apply_filters": boolean(settings, "apply_filters", True),
        "write_csv": boolean(output, "write_csv", True),
        "write_png": boolean(output, "write_png", True),
        "write_pdf": boolean(output, "write_pdf", True),
        "ephemeris": {"download": boolean(ephemeris, "download", True), "timeout_seconds": timeout},
        "maneuver_analysis": {"enabled": boolean(maneuver, "enabled", True),
                              "window_seconds": maneuver_window, "major_only": boolean(maneuver, "major_only", True),
                              "events_file": events_file, "point_window_seconds": point_window},
    }


def run(config):
    root, directory = config["input"], config["output"]
    if directory == root:
        excluded = (directory / "ephemeris_cache",)
    else:
        excluded = (directory,) if directory.is_relative_to(root) else ()
    files = discover(root, excluded)
    reference_paths = resolve_reference_paths(config.get("reference_orbit"), root)
    orbit_groups = match_orbits(root, files["sp3"], config.get("orbit", []))
    solution_files = {path for _, _, matched in orbit_groups for path in matched}
    # Spacecraft POD solutions and the reference orbit must not become GNSS ephemerides for PDOP.
    excluded_orbits = solution_files | set(reference_paths)
    files["sp3"] = [path for path in files["sp3"] if path not in excluded_orbits]
    out = Output(directory, config["write_csv"], config["write_png"], config["write_pdf"])
    sections = {
        "输入与筛选": [],
        "观测历元连续性": [],
        "FAST 观测质量": [],
        "载波相位解包异常": [],
        "ObsPrecision 单站观测精度": [],
        "姿态": [],
        "PDOP 和星历": [],
    }
    input_notes = sections["输入与筛选"]
    start, end = config["start"], config["end"]

    def in_window(tick):
        return (start is None or start <= tick) and (end is None or tick <= end)

    def selected(field):
        return "、".join(sorted(config[field])) or "无筛选"

    input_notes.extend([
        f"输入目录 {root}。",
        f"时间范围 {utc_text(start) if start is not None else '起始'} 至 "
        f"{utc_text(end) if end is not None else '结束'}，时标 UTC。",
        f"系统 {selected('systems')}。排除卫星 {selected('excluded')}。信号 {selected('frequencies')}。",
    ])
    for kind in ("observation", "orbit", "attitude", "sp3", "nav", "maneuvers"):
        names = "、".join(str(path.relative_to(root)) for path in files[kind]) or "无"
        input_notes.append(f"{kind} 文件 {names}。")
    for path, reason in files["invalid"]:
        input_notes.append(f"未读取 {path.relative_to(root)}：{reason}。")

    try:
        if out.write_pdf:
            require_pdf_dependency()
        if not files["observation"]:
            raise ValueError("输入目录内没有可识别的 *.rnx 或 *.YYo 观测文件。")
        print("读取 RINEX 并合并历元", flush=True)
        input_notes.append("LLI 标记已保留。" if config.get("lli", True) else
                           "已按配置忽略所有载波 LLI 标记；原始观测文件未修改。")
        observations = load_observations(files["observation"], in_window, input_notes,
                                         use_lli=config.get("lli", True))
        input_notes.append(f"时间窗中共有 {len(observations.epochs)} 个唯一观测历元。")
        first, last = next(iter(observations.epochs), None), next(reversed(observations.epochs), None)
        if first is not None:
            input_notes.append(f"实际历元范围 {utc_text(first)} 至 {utc_text(last)}。")
        for comment in observations.comments:
            input_notes.append(f"RINEX COMMENT {comment}。")
        continuity(observations, out, sections["观测历元连续性"])
        phase_unwrap(observations, out, sections["载波相位解包异常"])
        epochs = filtered_epochs(observations, config["systems"], config["excluded"], config["frequencies"])
        sections["双频观测筛选"] = []
        epochs = filter_dual_frequency(epochs, out, sections["双频观测筛选"])
        records = load_attitude(files["attitude"], in_window, sections["姿态"])
        maneuver_options = config.get("maneuver_analysis", {"enabled": True, "window_seconds": 900, "major_only": True})
        events_file = maneuver_options.get("events_file")
        events, event_source = resolve_events(records, [events_file] if events_file else files["maneuvers"],
                                              sections["姿态"], start, end)
        if maneuver_options["enabled"]:
            out.maneuver_monitor = ManeuverQuality(events, maneuver_options["window_seconds"],
                                                  maneuver_options["major_only"], first, last,
                                                  maneuver_options.get("point_window_seconds",120))

        print("运行 FAST 和 ObsPrecision 质量分析", flush=True)
        fast_quality(epochs, observations, out, sections["FAST 观测质量"], config["arc_missing_epochs"])
        precision(epochs, observations, out, sections["ObsPrecision 单站观测精度"], root.name,
                  config["cn0"], config["apply_filters"], use_lli=config.get("lli", True))
        section = sections["姿态"]
        attitude(records, out, section, events, event_source, xlim=(first, last))

        print("匹配星历并计算 PDOP", flush=True)
        section = sections["PDOP 和星历"]
        orbit = load_reference_orbit(reference_paths, section)
        section.append(f"接收机参考轨道来源：{'、'.join(path.name for path in reference_paths)}，"
                       f"有效历元 {sum(row is not None for row in orbit.values())} 个。")
        pdop(epochs, orbit, files, out, section, config["ephemeris"], config["systems"])
        if orbit_groups:
            print("计算轨道内符合与外符合", flush=True)
            sections["轨道符合性"] = []
            reference_name = "、".join(path.name for path in reference_paths)
            orbit_comparison(orbit_groups, orbit, out, sections["轨道符合性"], start, end,
                             outlier_percent=config.get("orbit_outlier_percent", DEFAULT_OUTLIER_PERCENT),
                             reference_name=reference_name)
        if out.maneuver_monitor is not None:
            print("汇总机动前、中、后的观测质量", flush=True)
            sections["机动质量变化"] = []
            out.maneuver_monitor.finish(out, sections["机动质量变化"])
        print("生成最终报告", flush=True)
        metadata = {
            "receiver": root.name or str(root),
            "name": config.get("name") or root.name or str(root),
            "first": utc_text(first) if first is not None else None,
            "last": utc_text(last) if last is not None else None,
            "epochs": len(epochs), "observation_files": len(files["observation"]),
            "systems": selected("systems"), "excluded": selected("excluded"), "frequencies": selected("frequencies"),
            "nominal": observations.nominal / TICKS, "cross_gaps": out.cross_gaps,
            "duplicates": observations.duplicates, "conflicts": observations.conflicts,
            "orbit_points": sum(row is not None for row in orbit.values()),
            "raw_strength": any(observations.raw_strength.values()),
            "apply_filters": config["apply_filters"], "cn0": config["cn0"],
            "download": config["ephemeris"]["download"],
            "download_failures": any("下载失败" in line or "下载或校验失败" in line for line in section),
            "arc_missing_epochs": config["arc_missing_epochs"],
            "assumed_time_origin": any("CONFIRM BEFORE POD" in comment for comment in observations.comments),
            "comments": config.get("comments", []),
            "append": config.get("append", []),
        }
        write_reports(out, metadata)
    except Exception as error:
        sections["处理错误"] = [str(error)]
        raise
    finally:
        log = ["单接收机定轨前观测分析日志"]
        for heading, entries in sections.items():
            log.extend(["", f"[{heading}]", *(f"- {entry}" for entry in entries or ["无结果。"])])
        (directory / "run.log").write_text("\n".join(log) + "\n", encoding="utf-8")
    result = "report.pdf" if out.write_pdf else "report.md"
    print(f"完成 {directory / result}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--config", required=True, type=Path, help="JSON configuration path")
    args = parser.parse_args()
    try:
        run(read_config(args.config))
    except (OSError, ValueError, TypeError) as error:
        print(f"分析失败：{error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

