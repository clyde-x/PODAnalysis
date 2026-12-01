"""Numerical and integration checks for POD orbit consistency."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from main import read_config
from bernese_precheck.orbit_comparison import Solution, compare, load_solution, match_orbits, orbit_comparison
from bernese_precheck.output import Output
from bernese_precheck.products import OrbitSeries, read_sp3
from bernese_precheck.report import MarkdownLayout, _orbits
from bernese_precheck.timebase import TICKS, calendar_ticks


BASE = calendar_ticks(2026, 9, 27, 10, 0, 0, "GPS")


def position(second):
    return np.array((7_000_000 + 2 * second ** 2, 5_000 * second, 200_000 - second ** 2), dtype=float)


def sp3(path, seconds, offset=(0, 0, 0), satellite="L88"):
    lines = ["#cP2026  9 27 10  0  0.00000000", "## 2438 36000 10.00000000", "%c L  cc GPS"]
    for second in seconds:
        minute, value = divmod(second, 60)
        lines.append(f"*  2026  9 27 10 {minute:2d} {value:11.8f}")
        xyz = (position(second) + offset) / 1000
        lines.append(f"P{satellite}{xyz[0]:14.6f}{xyz[1]:14.6f}{xyz[2]:14.6f}{0:14.6f}")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join([*lines, "EOF"]) + "\n", encoding="ascii")


class OrbitComparisonTests(unittest.TestCase):
    def test_three_dimensional_norm_and_neville_at_offset_epochs(self):
        reference = OrbitSeries({BASE + s*TICKS: position(s) for s in range(0, 81, 10)}, 10*TICKS, True)
        target = Solution("KIN", "KIN*.PRE", "L88", OrbitSeries(
            {BASE+s*TICKS: position(s)+(3, 4, 12) for s in (25, 35, 45, 55)}, 10*TICKS, True))
        summary, rows, _, distances = compare(target, reference, "internal", "RED")
        np.testing.assert_allclose(distances, 13, atol=1e-8)
        self.assertEqual(summary["count"], 4)
        self.assertEqual(summary["reference_interpolated"], 4)
        self.assertAlmostEqual(summary["rmse_3d_m"], 13)
        self.assertEqual([row[-1] for row in rows], [6, 8, 8, 6])

    def test_linear_reference_and_sub_microsecond_offset(self):
        seconds = (0, 10, 20)
        reference = OrbitSeries({BASE+s*TICKS: (7e6+2*s, 3*s, 4*s) for s in seconds}, 10*TICKS, False)
        queries = [BASE+10*TICKS-2, BASE+15*TICKS]
        records = {t: (7e6+2*((t-BASE)/TICKS), 3*((t-BASE)/TICKS)+4, 4*((t-BASE)/TICKS)) for t in queries}
        target = Solution("KIN", "", "L88", OrbitSeries(records, 10*TICKS, True))
        summary, _, _, distances = compare(target, reference, "external", "posvel.csv")
        np.testing.assert_allclose(distances, 4, atol=1e-8)
        self.assertEqual(summary["reference_interpolated"], 2)

    def test_gaps_missing_reference_and_time_window(self):
        reference = OrbitSeries({BASE: position(0), BASE+100*TICKS: position(100)}, 10*TICKS, True)
        target = Solution("KIN", "", "L88", OrbitSeries(
            {BASE-TICKS: position(-1), BASE: position(0), BASE+50*TICKS: position(50)}, TICKS, True))
        summary, rows, _, _ = compare(target, reference, "internal", "RED")
        self.assertEqual(summary["count"], 1)
        self.assertEqual([row[4] for row in rows], ["reference_unavailable", "valid", "reference_unavailable"])
        empty, rows, _, _ = compare(target, reference, "external", "CSV", BASE+200*TICKS)
        self.assertEqual(empty["status"], "empty_window")
        self.assertEqual(rows, [])
        empty, _, _, _ = compare(target, OrbitSeries({}, 0, False), "external", "CSV")
        self.assertEqual(empty["status"], "no_common_coverage")

    def test_recursive_case_insensitive_patterns(self):
        root = Path("input")
        paths = [root/"nested"/"KINa.pre", root/"RED"/"day.PRE", root/"gnss.SP3"]
        groups = match_orbits(root, paths, ["KIN*.PRE", "RED\\*.pre"])
        self.assertEqual([row[2] for row in groups], [[paths[0]], [paths[1]]])
        self.assertEqual([row[0] for row in groups], ["KIN", "RED"])

    def test_merge_fragments_conflicts_and_distinct_product_ids(self):
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            sp3(root/"KIN1.PRE", [0, 10, 20])
            sp3(root/"KIN2.PRE", [20, 30], offset=(3, 0, 0))
            notes, sources = [], []
            solution = load_solution("KIN", "KIN*.PRE", sorted(root.glob("*")), notes, sources)
            self.assertEqual(len(solution.series.ticks), 4)
            xyz, points = solution.series.sample(np.array([BASE+20*TICKS, BASE+25*TICKS]))
            self.assertFalse(points.any())
            self.assertTrue(np.isnan(xyz).all())
            self.assertTrue(any("冲突" in note for note in notes))
            # Both products select their sole spacecraft; IDs need not be equal.
            sp3(root/"RED.PRE", [0, 10, 20, 30], satellite="L02")
            other = load_solution("RED", "RED.PRE", [root/"RED.PRE"], [], [])
            self.assertEqual(compare(solution, other.series, "internal", "RED")[0]["count"], 3)

    def test_conflicting_duplicate_within_one_sp3(self):
        with TemporaryDirectory() as temporary:
            path = Path(temporary)/"dup.PRE"
            sp3(path, [0, 10])
            body = path.read_text(encoding="ascii").replace("EOF\n", "")
            body += "*  2026  9 27 10  0 10.00000000\n"
            body += f"PL88{9999:14.6f}{2:14.6f}{3:14.6f}{0:14.6f}\nEOF\n"
            path.write_text(body, encoding="ascii")
            self.assertIsNone(read_sp3(path, reject_conflicts=True)[1]["L88"][BASE+10*TICKS])

    def test_interpolation_details_match_actual_window_and_failures(self):
        times = [BASE + second*TICKS for second in range(0, 80, 10)]
        series = OrbitSeries({tick: position(index*10) for index, tick in enumerate(times)}, 10*TICKS, precise=True)
        queries = np.array([times[0], times[0]+5*TICKS, times[3]+5*TICKS, times[-1]+TICKS])
        positions, counts, details = series.sample(queries, details=True)
        self.assertEqual(list(counts), [1, 2, 8, 0])
        self.assertEqual([item['method'] for item in details], ['exact','linear','lagrange_neville','unavailable'])
        self.assertEqual(details[2]['nodes'], tuple(times))
        self.assertEqual(details[3]['reason'], 'outside_coverage')
        self.assertTrue(np.isfinite(positions[:3]).all())
        self.assertTrue(np.isnan(positions[3]).all())

    def test_output_switches_and_report_without_csv_or_png(self):
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            sp3(root/"KIN.PRE", [0, 10, 20])
            sp3(root/"RED.PRE", [0, 10, 20], offset=(3, 4, 0), satellite="L02")
            groups = match_orbits(root, sorted(root.glob("*.PRE")), ["KIN*.PRE", "RED*.PRE"])
            out = Output(root/"out", False, False, False)
            orbit = {BASE+s*TICKS: position(s) for s in range(0, 21)}
            orbit_comparison(groups, orbit, out, [])
            self.assertEqual(len(out.summaries["orbit_comparison_summary"]), 3)
            self.assertEqual(list(out.directory.iterdir()), [])
            md = MarkdownLayout(set())
            _orbits(md, out.summaries)
            text = md.build()
            self.assertIn("KIN vs RED", text)
            self.assertIn("5.000", text)
            self.assertNotIn("FAST", text)
            out_csv = Output(root/"csv", True, False, False)
            orbit_comparison(groups, orbit, out_csv, [])
            self.assertTrue((out_csv.directory/"orbit_comparison_epochs.csv").is_file())
            self.assertFalse(list(out_csv.directory.glob("*.png")))

    def test_outlier_cut_uses_aligned_epochs_and_keeps_original_difference(self):
        ticks = [BASE + second * TICKS for second in range(202)]
        reference = OrbitSeries({tick: position(0) for tick in ticks[:-1]}, TICKS, precise=False)
        target_positions = {tick: position(0) + (1, 0, 0) for tick in ticks}
        target_positions[ticks[-2]] = position(0) + (100, 0, 0)
        target = Solution("KIN", "KIN*.PRE", "L88", OrbitSeries(target_positions, TICKS, precise=True))

        for kind in ("internal", "external"):
            with self.subTest(kind=kind):
                summary, entries, _, distances = compare(target, reference, kind, "reference")
                self.assertEqual(summary["outlier_count"], 1)
                self.assertEqual(summary["count"], 200)
                self.assertEqual(summary["rmse_3d_m"], 1)
                self.assertEqual(entries[-2][4:], ("outlier_dropped", 100, 1))
                self.assertEqual(entries[-1][4:], ("reference_unavailable", None, 0))
                self.assertTrue(np.isnan(distances[-2:]).all())

        summary, _, _, distances = compare(target, reference, "external", "reference", outlier_percent=0)
        self.assertEqual(summary["count"], 201)
        self.assertEqual(summary["max_3d_m"], 100)
        self.assertEqual(distances[-2], 100)

    def test_missing_pattern_and_empty_window_are_reported(self):
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            sp3(root/"KIN.PRE", [0, 10])
            groups = match_orbits(root, [root/"KIN.PRE"], ["KIN*.PRE", "RED*.PRE"])
            out = Output(root/"out", False, False)
            orbit_comparison(groups, {}, out, [], start=BASE+100*TICKS)
            self.assertEqual(out.summaries["orbit_comparison_inputs"][0]["status"], "no_matches")
            self.assertEqual(out.summaries["orbit_comparison_summary"][0]["status"], "empty_window")

    def test_three_groups_generate_all_pairs_and_pdf_only_images(self):
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            for name, offset in (("KIN", (0, 0, 0)), ("RED", (3, 4, 0)), ("ALT", (3, 4, 12))):
                sp3(root/f"{name}.PRE", [0, 10, 20], offset=offset)
            groups = match_orbits(root, sorted(root.glob("*.PRE")), ["KIN*.PRE", "RED*.PRE", "ALT*.PRE"])
            out = Output(root/"out", False, False, True)
            orbit_comparison(groups, {BASE+s*TICKS: position(s) for s in (0, 10, 20)}, out, [])
            summaries = out.summaries["orbit_comparison_summary"]
            self.assertEqual(len(summaries), 6)
            self.assertEqual([row["rmse_3d_m"] for row in summaries[:3]], [5, 13, 12])
            self.assertEqual(set(out.figures), {"orbit_internal_3d", "orbit_external_3d"})
            self.assertFalse(out.saved_figures)
            self.assertEqual(list(out.directory.iterdir()), [])

    def test_json_orbit_option_and_validation(self):
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            path = root/"config.json"
            config = {"input": ".", "output": {"dir": "out"}, "orbit": ["KIN*.PRE", "RED*.PRE"]}
            path.write_text(json.dumps(config), encoding="utf-8")
            self.assertEqual(read_config(path)["orbit"], config["orbit"])
            self.assertEqual(read_config(path)["orbit_outlier_percent"], 0.5)
            for percent in (0, 2.5):
                config["orbit_outlier_percent"] = percent
                path.write_text(json.dumps(config), encoding="utf-8")
                self.assertEqual(read_config(path)["orbit_outlier_percent"], percent)
            for percent in (-0.1, 100, True, "0.5%", float("nan")):
                config["orbit_outlier_percent"] = percent
                path.write_text(json.dumps(config), encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "orbit_outlier_percent"):
                    read_config(path)
            del config["orbit_outlier_percent"]
            for invalid in ("KIN*.PRE", [7], ["../KIN*.PRE"], [""]):
                config["orbit"] = invalid
                path.write_text(json.dumps(config), encoding="utf-8")
                with self.assertRaises(ValueError):
                    read_config(path)

    def test_own_orbit_availability_is_independent_of_missing_reference(self):
        from bernese_precheck.maneuver_quality import ManeuverQuality
        from bernese_precheck.timebase import utc_text
        with TemporaryDirectory() as temporary:
            root=Path(temporary)
            sp3(root/'KIN.PRE',range(0,301,10))
            groups=match_orbits(root,[root/'KIN.PRE'],['KIN*.PRE'])
            out=Output(root/'out',False,False)
            out.maneuver_monitor=ManeuverQuality([dict(start_utc=utc_text(BASE+100*TICKS),
                end_utc=utc_text(BASE+200*TICKS),major=True)],50)
            orbit_comparison(groups,{},out,[])
            _,rows=out.maneuver_monitor.results()
            availability=next(row for row in rows if row['metric']=='orbit_availability')
            self.assertEqual(availability['signal'],'KIN')
            self.assertEqual([availability[p] for p in ('before','during','after')],[100,100,100])
            self.assertFalse(any(row['metric']=='orbit_external' for row in rows))


if __name__ == "__main__":
    unittest.main()
