import csv
import tempfile
import unittest
from pathlib import Path
from antibody_structure import AA3, build_mapping, run

HERE = Path(__file__).resolve().parent


def fixture(path):
    """Artificial C-alpha records; not a biologically realistic structure."""
    reverse = {letter: code for code, letter in AA3.items()}
    serial = 0
    with path.open('w', encoding='ascii') as out:
        for chain, seq in [('H', 'QACDEFGHIKLMNPQRW'), ('L', 'RSTVWYACDEFGHI')]:
            for index, letter in enumerate(seq, 1):
                serial += 1
                n, ins = (102, 'A') if chain == 'H' and index == 4 else (99 + index - (chain == 'H' and index > 4), ' ')
                out.write(f'ATOM  {serial:5d}  CA  {reverse[letter]} {chain}{n:4d}{ins}   {float(index):8.3f}{0.0:8.3f}{0.0:8.3f}{1.0:6.2f}{20.0:6.2f}           C\n')
        out.write('END\n')


class StructureTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.pdb = self.root / 'fixture.pdb'
        fixture(self.pdb)
        self.regions = HERE / 'example_regions_output.csv'

    def test_residue_keys_and_full_export(self):
        out = self.root / 'out.csv'
        self.assertEqual(run(self.regions, self.pdb, 'demo_pair', {'heavy': 'H', 'light': 'L'}, out), 28)
        with out.open(encoding='utf-8-sig', newline='') as f:
            rows = list(csv.DictReader(f))
        first_cdr = [r for r in rows if r['chain'] == 'heavy' and r['segment'] == 'CDR1']
        self.assertEqual([(r['input_position'],r['amino_acid'],r['pdb_resseq'],r['pdb_insertion_code']) for r in first_cdr],
                         [('4', 'D', '102', 'A'), ('5', 'E', '103', '')])
        with self.assertRaises(FileExistsError):
            run(self.regions, self.pdb, 'demo_pair', {'heavy': 'H'}, out)

    def test_wrong_chain_writes_nothing(self):
        out = self.root / 'out.csv'
        with self.assertRaisesRegex(ValueError, 'no exact VARIABLE match'):
            run(self.regions, self.pdb, 'demo_pair', {'heavy': 'L'}, out)
        self.assertFalse(out.exists())

    def test_missing_coordinate_is_not_silently_mapped(self):
        lines = self.pdb.read_text(encoding='ascii').splitlines(keepends=True)
        self.pdb.write_text(''.join(lines[:3] + lines[4:]), encoding='ascii')
        with self.assertRaisesRegex(ValueError, 'no exact VARIABLE match'):
            build_mapping(self.regions, self.pdb, 'demo_pair', {'heavy': 'H'})
