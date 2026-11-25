import csv
import tempfile
import unittest
from pathlib import Path
from antibody_properties import analyze, run, translate


def row(sequence='ACD', **updates):
    data = dict(sample_id='test', chain='heavy', region='variable', input_type='aa', frame='', sequence=sequence)
    data.update(updates)
    return data


class PropertiesTest(unittest.TestCase):
    def test_reference_values_and_composition(self):
        result = analyze(row(' aC d '))
        self.assertEqual(result['status'], 'ok')
        self.assertEqual(result['aa_sequence'], 'ACD')
        self.assertEqual(result['length_aa'], 3)
        self.assertEqual(result['theoretical_mass_da'], '307.32')
        self.assertEqual(result['gravy'], '0.267')
        self.assertEqual(sum(v for k, v in result.items() if k.startswith('count_')), 3)
        self.assertGreater(float(analyze(row('KK'))['theoretical_pi']), float(analyze(row('DD'))['theoretical_pi']))

    def test_dna_matches_aa_and_terminal_stop_is_removed(self):
        actual = analyze(row('CGCTTGTGATTAA', input_type='dna', frame='2'))
        reference = analyze(row())
        for key in ('aa_sequence', 'length_aa', 'gravy', 'theoretical_pi', 'theoretical_mass_da'):
            self.assertEqual(actual[key], reference[key])
        self.assertEqual(translate('GCTTGTGAT', '1'), 'ACD')
        self.assertEqual(translate('CCGCTTGTGAT', '3'), 'ACD')

    def test_dna_rejects_invalid_input(self):
        for sequence, frame in [('ATGNAA', '1'), ('ATGA', '1'), ('ATGTAAGCT', '1'), ('ATG', '')]:
            with self.subTest(sequence=sequence, frame=frame):
                result = analyze(row(sequence, input_type='dna', frame=frame))
                self.assertEqual(result['status'], 'error')
                self.assertNotIn('theoretical_mass_da', result)
        self.assertEqual(analyze(row('TAA', input_type='dna', frame='1'))['status'], 'error')

    def test_csv_writes_errors_and_keeps_existing_file(self):
        with tempfile.TemporaryDirectory() as temp:
            source = Path(temp) / 'in.csv'
            destination = Path(temp) / 'out.csv'
            source.write_text('sample_id,chain,region,input_type,sequence\n항체1,heavy,variable,aa,ACD\n항체2,light,variable,aa,AXD\n', encoding='utf-8-sig')
            self.assertEqual(run(source, destination), (1, 1))
            with destination.open(encoding='utf-8-sig', newline='') as f:
                ok, invalid = csv.DictReader(f)
            self.assertEqual(ok['sample_id'], '항체1')
            self.assertEqual(invalid['status'], 'error')
            self.assertEqual(invalid['gravy'], '')
            with self.assertRaises(FileExistsError):
                run(source, destination)
            with self.assertRaises(ValueError):
                run(source, source)


if __name__ == '__main__':
    unittest.main()
