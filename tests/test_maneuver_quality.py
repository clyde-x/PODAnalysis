"""Window boundaries, matched-member statistics and configuration checks."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from main import read_config
from bernese_precheck.maneuver_quality import ManeuverQuality
from bernese_precheck.output import Output
from bernese_precheck.report import MarkdownLayout, _attitude
from bernese_precheck.timebase import TICKS, calendar_ticks, config_ticks, utc_text

BASE = calendar_ticks(2026,9,27,12,0,0,"UTC")


def event(start=100,end=200,major=True):
    return dict(start_utc=utc_text(BASE+start*TICKS),end_utc=utc_text(BASE+end*TICKS),major=major)


def ticks(seconds):
    return np.array([BASE+s*TICKS for s in seconds],dtype=np.int64)


class ManeuverQualityTests(unittest.TestCase):
    def test_exact_start_end_and_outer_window_boundaries(self):
        monitor=ManeuverQuality([event()],50)
        monitor.add_series('satellites','ALL','satellites','',ticks([50,99,100,200,201,250,251]),[1,3,5,7,9,11,99])
        rows,summary=monitor.results()
        self.assertEqual([row['value'] for row in rows],[2,6,10])
        self.assertEqual([row['sample_count'] for row in rows],[2,2,2])
        self.assertEqual(summary[0]['during_delta'],4)

    def test_neighboring_minor_maneuvers_are_not_quiet_baselines(self):
        monitor=ManeuverQuality([event(60,90,False),event(),event(210,220,False)],300,True)
        self.assertEqual(len(monitor.windows),1)
        monitor.add_series('satellites','ALL','satellites','',ticks([70,90,95,150,205,210,215]),[999,999,4,6,8,999,999])
        rows,_=monitor.results()
        self.assertEqual([row['value'] for row in rows],[4,6,8])
        self.assertEqual(config_ticks(rows[0]['window_start_utc']),BASE+90*TICKS+1)

    def test_signal_comparison_uses_same_satellites_not_population_mix(self):
        monitor=ManeuverQuality([event()],50)
        monitor.add_series('strength','G S1C','source_dB','G01',ticks([80,150,230]),[10,8,9])
        monitor.add_series('strength','G S1C','source_dB','G02',ticks([150]),[100])
        rows,summary=monitor.results()
        self.assertEqual(rows[1]['value'],54)
        self.assertEqual(rows[1]['comparison_value'],8)
        self.assertTrue(all(row['common_satellites']==1 for row in rows))
        self.assertEqual(summary[0]['during'],8)
        self.assertEqual(summary[0]['unit'],'source_dB')

    def test_slip_rate_normalizes_different_exposures(self):
        monitor=ManeuverQuality([event()],50)
        monitor.add_series('slips','G','slips/1000','G01',ticks([60,70,80,120,130,210,220,230]),[0,0,0,1,0,0,0,0])
        _,summary=monitor.results()
        self.assertEqual(summary[0]['before'],0)
        self.assertEqual(summary[0]['during'],500)
        self.assertIsNone(summary[0]['during_ratio'])

    def test_same_satellite_weights_and_rms(self):
        monitor=ManeuverQuality([event()],50)
        for seconds in ([60,70,80],[120,130,140],[210,220,230]):
            monitor.add_series('strength','G S1C','dB-Hz','G01',ticks(seconds),[1,1,1])
            monitor.add_series('strength','G S1C','dB-Hz','G02',ticks(seconds[:1]),[9])
            monitor.add_series('phase_noise','G L1C-L2X','m','G01',ticks(seconds[:2]),[0,2])
        _,summary=monitor.results()
        values={row['metric']:row['during'] for row in summary}
        self.assertEqual(values['strength'],5)
        self.assertAlmostEqual(values['phase_noise'],np.sqrt(2))

    def test_missing_phase_and_nonfinite_values_not_pooled(self):
        monitor=ManeuverQuality([event()],50)
        monitor.add_series('phase_noise','G GF','m','G01',ticks([80,150,230]),[.01,.1,np.nan])
        rows,summary=monitor.results()
        self.assertEqual(summary,[])
        self.assertTrue(all(row['comparison_value'] is None for row in rows))

    def test_orbit_gaps_count_as_unavailable_not_zero_error(self):
        monitor=ManeuverQuality([event()],50)
        monitor.add_series('orbit_external','KIN vs CSV','m','',ticks([50,60,70,80,90,210,220,230,240,250]),[1]*10)
        monitor.add_orbit_availability('KIN',10*TICKS,ticks([50,60,70,80,90,210,220,230,240,250]),[1]*10)
        rows,summary=monitor.results()
        coverage=next(row for row in summary if row['metric']=='orbit_availability')
        self.assertEqual(coverage['signal'],'KIN')
        self.assertEqual(coverage['before'],100)
        self.assertEqual(coverage['during'],0)
        self.assertEqual(coverage['after'],100)
        self.assertFalse(any(row['metric']=='orbit_external' for row in summary))
        during=next(row for row in rows if row['metric']=='orbit_availability' and row['phase']=='during')
        self.assertEqual(during['available_positions'],0)
        self.assertEqual(during['expected_positions'],11)

    def test_report_keeps_maneuver_figure_without_comparison_tables(self):
        with TemporaryDirectory() as temporary:
            monitor=ManeuverQuality([event()],50)
            monitor.add_series('satellites','ALL','satellites','',ticks([80,150,230]),[10,6,9])
            out=Output(Path(temporary),False,False)
            monitor.finish(out,[])
            md=MarkdownLayout(set())
            _attitude(md,out.summaries)
            self.assertIn('## 姿态机动',md.build())
            self.assertIn('双频收星数与机动（洋红线为姿态机动时刻）',md.build())
            self.assertNotIn('事件前',md.build())
            self.assertNotIn('|',md.build())
            self.assertTrue(out.summaries['maneuver_quality_summary'])
            self.assertEqual(list(out.directory.iterdir()),[])
            images_enabled=Output(Path(temporary),False,True,True)
            monitor.finish(images_enabled,[])
            self.assertEqual(set(images_enabled.figures),{'satellite_count_maneuvers'})
            self.assertEqual(images_enabled.saved_figures,{'satellite_count_maneuvers'})
            self.assertEqual([p.name for p in images_enabled.directory.iterdir()],['satellite_count_maneuvers.png'])

    def test_maneuver_mark_is_a_magenta_midpoint_line_without_time_annotation(self):
        from contextlib import nullcontext
        from unittest.mock import patch
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from bernese_precheck.timebase import utc_datetime
        with TemporaryDirectory() as temporary:
            monitor=ManeuverQuality([event()],50)
            monitor.add_series('satellites','ALL','satellites','',ticks([80,150,230]),[10,6,9])
            out=Output(Path(temporary),False,False)
            figure,axis=plt.subplots()
            try:
                with patch.object(out,'figure',return_value=nullcontext((axis,))):
                    monitor.plot_satellite_count(out)
                lines=[line for line in axis.lines if line.get_color()=='#E83E8C']
                self.assertEqual(len(lines),1)
                self.assertGreater(lines[0].get_linewidth(),1.5)
                self.assertEqual(lines[0].get_xdata()[0],utc_datetime(BASE+150*TICKS))
                self.assertEqual(len(axis.texts),0)
            finally:plt.close(figure)

    def test_window_configuration_is_json_only(self):
        with TemporaryDirectory() as temporary:
            root=Path(temporary)
            file=root/'config.json'
            config={'input':'.','output':{'dir':'out'},'maneuver_analysis':{'window_seconds':120,'major_only':False}}
            file.write_text(json.dumps(config),encoding='utf-8')
            self.assertEqual(read_config(file)['maneuver_analysis'],dict(enabled=True,window_seconds=120,major_only=False,
                                                                        events_file=None,point_window_seconds=120))
            for value in (0,-1,True,'300'):
                config['maneuver_analysis']['window_seconds']=value
                file.write_text(json.dumps(config),encoding='utf-8')
                with self.assertRaises(ValueError):read_config(file)


if __name__=='__main__':
    unittest.main()
