"""Tracking arcs are split at cycle slips (ambiguity-parameter arcs)."""

from types import SimpleNamespace
import unittest

from bernese_precheck.timebase import TICKS, config_ticks
from bernese_precheck.tracking_arcs import continuous_arcs


BASE = config_ticks('2026-11-08T12:00:00Z')


class TrackingArcTests(unittest.TestCase):
    def test_cycle_slip_splits_arc(self):
        times = [BASE + i * TICKS for i in range(5)]
        satellite_epochs = {'G01': times}
        epoch_steps = {tick: TICKS for tick in times}
        slip = BASE + 2 * TICKS

        merged = list(continuous_arcs(satellite_epochs, epoch_steps, set(), 5))
        self.assertEqual(len(merged), 1)
        self.assertEqual(merged[0].observations, 5)

        split = list(continuous_arcs(satellite_epochs, epoch_steps, set(), 5,
                                     {'G01': {slip}}))
        self.assertEqual(len(split), 2)
        self.assertEqual([arc.observations for arc in split], [2, 3])
        self.assertEqual(split[1].start, slip)

    def test_slip_at_first_epoch_does_not_create_empty_arc(self):
        times = [BASE + i * TICKS for i in range(3)]
        satellite_epochs = {'G01': times}
        epoch_steps = {tick: TICKS for tick in times}
        split = list(continuous_arcs(satellite_epochs, epoch_steps, set(), 5,
                                     {'G01': {times[0]}}))
        self.assertEqual(len(split), 1)
        self.assertEqual(split[0].start, times[0])

    def test_slip_is_satellite_specific(self):
        times = [BASE + i * TICKS for i in range(4)]
        satellite_epochs = {'G01': times, 'G02': times}
        epoch_steps = {tick: TICKS for tick in times}
        split = list(continuous_arcs(satellite_epochs, epoch_steps, set(), 5,
                                     {'G01': {times[1]}}))
        g01 = [arc for arc in split if arc.satellite == 'G01']
        g02 = [arc for arc in split if arc.satellite == 'G02']
        self.assertEqual(len(g01), 2)  # G01 在 times[1] 处被周跳切开
        self.assertEqual(len(g02), 1)  # G02 无周跳，仍是一整段


if __name__ == '__main__':
    unittest.main()
