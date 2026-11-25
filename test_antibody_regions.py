import csv
import tempfile
import unittest
from pathlib import Path

from antibody_regions import ANNOTATION_FIELDS, STAGE1_FIELDS, extract_regions, make_report, read_table, run
from antibody_properties import run as run_stage1

HERE = Path(__file__).resolve().parent


class RegionTests(unittest.TestCase):
    def setUp(self):
        self.annotations = read_table(HERE / 'example_annotations.csv', ANNOTATION_FIELDS)
        self.heavy = [a for a in self.annotations if a['chain'] == 'heavy']
        self.seq = dict(sample_id='demo_pair', chain='heavy', region='fragment',
                        aa_sequence='QACDEFGHIKLMNPQRW', length_aa='17', status='ok', error='')

    def test_one_based_inclusive_coordinates_and_reassembly(self):
        output = extract_regions(self.seq, list(reversed(self.heavy)))
        self.assertEqual(output[0]['sequence'], 'ACDEFGHIKLMNPQ')
        self.assertEqual(''.join(o['sequence'] for o in output[1:]), output[0]['sequence'])
        cdr1 = next(o for o in output if o['segment'] == 'CDR1')
        self.assertEqual((cdr1['start_aa'], cdr1['end_aa'], cdr1['sequence']), (4, 5, 'DE'))

    def test_invalid_annotations_do_not_produce_partial_segments(self):
        base = self.heavy[2]
        for patch in ({'start_aa': '0'}, {'end_aa': '200'}, {'start_aa': '5', 'expected_sequence': ''},
                      {'start_aa': '3', 'expected_sequence': ''}, {'expected_sequence': 'AA'},
                      {'scheme': 'another'}):
            with self.subTest(patch=patch):
                changed = [dict(a, **patch) if a is base else a for a in self.heavy]
                report = make_report([self.seq], changed)
                self.assertEqual(len(report), 1)
                self.assertEqual(report[0]['status'], 'error')
                self.assertNotIn('sequence', report[0])
        self.assertEqual(make_report([self.seq], self.heavy[:-1])[0]['status'], 'error')
        self.assertEqual(make_report([self.seq], self.heavy + self.heavy[:1])[0]['status'], 'error')

    def test_missing_and_orphan_annotations_and_duplicate_keys(self):
        self.assertEqual(make_report([self.seq], [])[0]['status'], 'unannotated')
        self.assertEqual(make_report([], self.heavy)[0]['status'], 'error')
        with self.assertRaises(ValueError):
            make_report([self.seq, self.seq], self.heavy)

    def test_end_to_end_from_stage1(self):
        with tempfile.TemporaryDirectory() as tmp:
            stage1, stage2 = Path(tmp) / 'stage1.csv', Path(tmp) / 'stage2.csv'
            self.assertEqual(run_stage1(HERE / 'example_regions_input.csv', stage1), (2, 0))
            self.assertEqual(len(read_table(stage1, STAGE1_FIELDS)), 2)
            self.assertEqual(run(stage1, HERE / 'example_annotations.csv', stage2), (16, 0, 0))
            with stage2.open(encoding='utf-8-sig', newline='') as file:
                cdrs = [row for row in csv.DictReader(file) if row['segment'].startswith('CDR')]
            self.assertEqual(len(cdrs), 6)
            self.assertEqual({row['chain'] for row in cdrs}, {'heavy', 'light'})
            with self.assertRaises(FileExistsError):
                run(stage1, HERE / 'example_annotations.csv', stage2)


if __name__ == '__main__':
    unittest.main()
