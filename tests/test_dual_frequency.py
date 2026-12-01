"""Dual-frequency selection, weighted coverage and shared count/PDOP populations."""

from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch
import unittest

import numpy as np

from bernese_precheck.dual_frequency import filter_dual_frequency, has_dual_frequency
from bernese_precheck.inputs import filtered_epochs
from bernese_precheck.output import Output
from bernese_precheck.pdop import pdop
from bernese_precheck.products import OrbitSeries
from bernese_precheck.quality import fast_quality
from bernese_precheck.report import MarkdownLayout, _fast
from bernese_precheck.timebase import TICKS, config_ticks


BASE = config_ticks('2026-11-08T12:00:00Z')


def complete(first='1C', second='2X'):
    return {'C'+first: 20_000_000., 'L'+first: 100_000_000.,
            'C'+second: 20_000_001., 'L'+second: 80_000_000.}


def observation_container(epochs):
    types = defaultdict(dict)
    for satellites in epochs.values():
        for sat, record in satellites.items():
            types[sat[0]].update(dict.fromkeys(record))
    return SimpleNamespace(epochs=epochs, epoch_steps=dict.fromkeys(epochs,TICKS),
                           arc_breaks=set(), obs_types=types)


class DualFrequencyTests(unittest.TestCase):
    def test_two_complete_distinct_frequencies_and_lli(self):
        for satellite, pair in [('G01',('1C','2X')), ('C01',('2I','6I')),
                                ('E01',('1C','5Q')), ('R01',('1C','2C'))]:
            with self.subTest(satellite=satellite):
                record = complete(*pair)
                record['L'+pair[0]] = (100_000_000.,1)
                self.assertTrue(has_dual_frequency(satellite,record))
        record = complete()
        record['P2X'] = record.pop('C2X')
        self.assertTrue(has_dual_frequency('G01',record))
        self.assertFalse(has_dual_frequency('G01',complete('1C','1W')))

    def test_missing_conflicting_mismatched_and_invalid_fields(self):
        for replacement in (None, (None,1), 0., float('nan'), float('inf')):
            with self.subTest(replacement=replacement):
                record=complete();record['L2X']=replacement
                self.assertFalse(has_dual_frequency('G01',record))
        record=complete();record['C2W']=record.pop('C2X')
        self.assertFalse(has_dual_frequency('G01',record))
        self.assertFalse(has_dual_frequency('G01',{'L1C':1.,'L2X':2.,'S1C':45.,'S2X':46.}))
        self.assertFalse(has_dual_frequency('G01',complete('1C','9A')))

    def test_weighted_ratio_and_empty_epochs_are_preserved(self):
        epochs={BASE:{'G01':complete(),'G02':{'L1C':1.},'C01':complete('2I','6I'),'G03':{}},
                BASE+TICKS:{'G01':{'S1C':40.}}, BASE+2*TICKS:{}}
        with TemporaryDirectory() as temporary:
            out=Output(Path(temporary),False,False)
            selected=filter_dual_frequency(epochs,out,[])
            self.assertEqual(list(selected),list(epochs))
            self.assertEqual(set(selected[BASE]),{'G01','C01'})
            self.assertEqual(selected[BASE+TICKS],{})
            self.assertEqual(len(epochs[BASE]),4)
            rows={row['system']:row for row in out.summaries['dual_frequency_summary']}
            self.assertEqual(rows['G']['fraction'],1/3)
            self.assertEqual(rows['C']['fraction'],1.)
            self.assertEqual(rows['ALL']['fraction'],.5)
            self.assertEqual(rows['ALL']['rejected_satellite_epochs'],2)

    def test_configured_signal_selection_precedes_dual_filter(self):
        epochs={BASE:{'G01':complete(),'C01':complete('2I','6I')}}
        observations=observation_container(epochs)
        candidates=filtered_epochs(observations,{'G'},set(),{'G_1C'})
        with TemporaryDirectory() as temporary:
            out=Output(Path(temporary),False,False)
            self.assertEqual(filter_dual_frequency(candidates,out,[]),{BASE:{}})
            total=out.summaries['dual_frequency_summary'][-1]
            self.assertEqual(total['satellite_epochs'],1)
            self.assertEqual(total['fraction'],0.)
            empty=filter_dual_frequency({},out,[])
            self.assertEqual(empty,{})
            self.assertIsNone(out.summaries['dual_frequency_summary'][-1]['fraction'])

    def test_counts_and_pdop_share_selection_and_rejected_system_remains_zero(self):
        epochs={BASE:{**{f'G{index:02}':complete() for index in range(1,5)},
                      'G05':{'L1C':1.},'C01':{'L2I':1.}}}
        observations=observation_container(epochs)
        receiver=np.array([7_000_000.,0.,0.])
        directions=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
        products={f'G{index:02}':[OrbitSeries({BASE:receiver+20_000_000.*direction},TICKS,precise=True)]
                  for index,direction in enumerate(directions,1)}
        with TemporaryDirectory() as temporary:
            out=Output(Path(temporary),False,False)
            selected=filter_dual_frequency(epochs,out,[])
            fast_quality(selected,observations,out,[])
            rows={row[0]:row for row in out.summaries['fast_satellite_count_summary']}
            self.assertEqual({key:row[1] for key,row in rows.items()},{'C':0.,'G':4.,'ALL':4.})
            self.assertEqual(len(rows['ALL']),5)
            self.assertEqual(rows['ALL'][4],0.)  # 4 satellites, none above 5.
            with patch('bernese_precheck.pdop.sp3_series',return_value=products):
                pdop(selected,{BASE:tuple(receiver)},defaultdict(list),out,[],
                     {'download':False,'timeout_seconds':1},set())
            states={(system,state):n for system,state,n in out.summaries['pdop_status']}
            self.assertEqual(states['C','fewer_than_4_satellites'],1)
            combined=next(row for row in out.summaries['pdop_summary'] if row[0]=='ALL')
            self.assertAlmostEqual(combined[2],1.5)
            markdown=MarkdownLayout(set());_fast(markdown,out.summaries,5)
            text=markdown.build()
            self.assertIn('66.67%',text)
            self.assertIn('CMC',text)
            self.assertIn('电离层延迟变化率 IOD',text)
            self.assertNotIn('FAST',text)
            self.assertIn('>5 颗历元占比',text)
            self.assertEqual(list(Path(temporary).iterdir()),[])

    def test_above_five_epoch_fraction_in_satellite_summary(self):
        from bernese_precheck.timebase import TICKS
        later = BASE + TICKS
        six = {f'G{index:02}': complete() for index in range(1, 7)}
        four = {f'G{index:02}': complete() for index in range(1, 5)}
        epochs = {BASE: six, later: four}
        observations = observation_container(epochs)
        with TemporaryDirectory() as temporary:
            out = Output(Path(temporary), False, False)
            fast_quality(epochs, observations, out, [])
            rows = {row[0]: row for row in out.summaries['fast_satellite_count_summary']}
            self.assertAlmostEqual(rows['ALL'][4], 0.5)
            markdown = MarkdownLayout(set())
            _fast(markdown, out.summaries, 5)
            self.assertIn('50.00%', markdown.build())


if __name__=='__main__':
    unittest.main()
