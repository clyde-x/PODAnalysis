"""Precompiled appendix assets work without a Typst runtime dependency."""

from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import unittest

from bernese_precheck.output import Output
from bernese_precheck.report import write_reports


META = dict(receiver='test',first=None,last=None,epochs=0,observation_files=0,
            systems='无筛选',excluded='无筛选',frequencies='无筛选',nominal=1,
            cross_gaps=0,duplicates=0,conflicts=0,orbit_points=0,raw_strength=False,
            apply_filters=True,cn0=41,download=False,download_failures=False,
            assumed_time_origin=False)


class ReportAppendixTests(unittest.TestCase):
    def test_markdown_references_original_assets_when_png_disabled(self):
        with TemporaryDirectory() as temporary:
            out=Output(Path(temporary),False,False,False)
            write_reports(out,META)
            text=(out.directory/'report.md').read_text(encoding='utf-8')
            self.assertEqual(text.count('![附录：'),2)
            self.assertGreater(text.index('附录：'),text.index('PDOP分析'))
            self.assertNotIn('Δ³',text)
            self.assertEqual(list(out.directory.glob('*.png')),[])
            for line in text.splitlines():
                if line.startswith('![附录：'):
                    link=line.split('](',1)[1][:-1]
                    self.assertTrue((out.directory/link).is_file())

    def test_pdf_embeds_and_markdown_copies_precompiled_images(self):
        with TemporaryDirectory() as temporary:
            out=Output(Path(temporary),False,True,True)
            write_reports(out,META)
            self.assertTrue((out.directory/'report.pdf').read_bytes().startswith(b'%PDF'))
            self.assertEqual(len(list(out.directory.glob('report_formula_appendix-*.png'))),2)
            text=(out.directory/'report.md').read_text(encoding='utf-8')
            self.assertIn('(./report_formula_appendix-01.png)',text)

    def test_note_section_follows_config_comments_and_omits_when_empty(self):
        with TemporaryDirectory() as temporary:
            out=Output(Path(temporary),False,False,False)
            write_reports(out,{**META,'comments':['由于BDS信号质量太差，所以在最终定轨的时候只使用了GPS观测。']})
            text=(out.directory/'report.md').read_text(encoding='utf-8')
            self.assertIn('## 注\n\n由于BDS信号质量太差，所以在最终定轨的时候只使用了GPS观测。',text)
            self.assertLess(text.index('## 注'),text.index('附录：'))
            empty=Output(Path(temporary)/'empty',False,False,False)
            write_reports(empty,META)
            self.assertNotIn('## 注',(empty.directory/'report.md').read_text(encoding='utf-8'))

    def test_missing_assets_produce_explicit_error_without_compilation(self):
        with TemporaryDirectory() as temporary:
            root=Path(temporary)
            out=Output(root/'out',False,False,False)
            with patch('bernese_precheck.report.__file__',str(root/'bernese_precheck/report.py')):
                with self.assertRaisesRegex(FileNotFoundError,'预制公式附录图片'):
                    write_reports(out,META)


if __name__=='__main__':
    unittest.main()
