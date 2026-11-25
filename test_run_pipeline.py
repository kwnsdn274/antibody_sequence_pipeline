
import io
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from run_pipeline import main

HERE = Path(__file__).resolve().parent


class PipelineTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.out = Path(temp.name) / 'results'
        self.args = [str(HERE / 'example_regions_input.csv'),
                     str(HERE / 'example_annotations.csv'),
                     str(HERE / 'example_structure.pdb'),
                     str(self.out), '--sample-id', 'demo_pair',
                     '--heavy-chain', 'H', '--light-chain', 'L']

    def invoke(self):
        with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
            return main(self.args)

    def test_full_run_and_no_overwrite(self):
        self.assertEqual(self.invoke(), 0)
        expected = {'01_properties.csv': 'example_stage1_output.csv',
                    '02_regions.csv': 'example_regions_output.csv',
                    '03_structure_map.csv': 'example_structure_map.csv'}
        for name, reference in expected.items():
            self.assertEqual((self.out / name).read_bytes(), (HERE / reference).read_bytes())
        self.assertEqual(self.invoke(), 1)
        for name, reference in expected.items():
            self.assertEqual((self.out / name).read_bytes(), (HERE / reference).read_bytes())

    def test_missing_annotation_keeps_diagnostics(self):
        empty = self.out.parent / 'empty_annotations.csv'
        header = (HERE / 'example_annotations.csv').read_text(encoding='utf-8').splitlines()[0]
        empty.write_text(header + '\n', encoding='utf-8')
        self.args[1] = str(empty)
        self.assertEqual(self.invoke(), 2)
        self.assertTrue((self.out / '01_properties.csv').is_file())
        self.assertIn('unannotated', (self.out / '02_regions.csv').read_text(encoding='utf-8-sig'))
        self.assertFalse((self.out / '03_structure_map.csv').exists())
