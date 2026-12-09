import tempfile
import unittest
from pathlib import Path
from Bio.PDB import PDBParser, MMCIFIO, MMCIFParser
from common import read, write
from import_sabdab import import_case
from stage1_properties import analyze
from stage2_regions import extract
from stage3_structure import map_structure
from visualize_regions import collect
from common import REG

EX = Path(__file__).parent / 'examples'


class PipelineTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.folder = Path(self.temp.name)

    def import_demo(self):
        return import_case(EX/'synthetic_summary.csv','DEMO1', scheme='DEMO')

    def test_each_header_and_conflict(self):
        row = read(EX/'synthetic_summary.csv')[0]
        row['PDB'] = row['PDB_ID']
        for header in ('PDB','PDB_ID','both','conflict'):
            cols = dict(row)
            if header == 'PDB': del cols['PDB_ID']
            if header == 'PDB_ID': del cols['PDB']
            if header == 'conflict': cols['PDB'] = 'different'
            p = self.folder/f'{header}.csv'
            write(p,cols,[cols])
            if header == 'conflict':
                with self.assertRaisesRegex(ValueError,'충돌'):
                    import_case(p,'DEMO1', scheme='DEMO')
            else:
                self.assertEqual(len(import_case(p,'demo1', scheme='DEMO')[1]),16)

    def test_ambiguous_summary_reports_keys(self):
        r = read(EX/'synthetic_summary.csv')[0]
        p = self.folder/'ambiguous.csv'
        write(p,r,[r,{**r,'INSTANCE':'other'}])
        with self.assertRaisesRegex(ValueError,'INSTANCE=other'):
            import_case(p,'DEMO1', scheme='DEMO')
        self.assertEqual(len(import_case(p,'DEMO1',instance='other', scheme='DEMO')[0]),2)

    def test_duplicate_motif_is_not_guessed(self):
        r = read(EX/'synthetic_summary.csv')[0]
        r['VH'] += r['CDR-H1']
        p = self.folder/'motif.csv'
        write(p,r,[r])
        with self.assertRaisesRegex(ValueError,'CDR-H1'):
            import_case(p,'DEMO1', scheme='DEMO')

    def test_dna_and_stop(self):
        r = dict(sample_id='dna',chain='heavy',region='fragment',input_type='dna',frame='2',sequence='CGCTTGTGATTAA')
        self.assertEqual(list(analyze([r]))[0]['aa_sequence'],'ACD')
        r['sequence'] = 'CTAAGCT'
        with self.assertRaises(ValueError): list(analyze([r]))

    def test_regional_validation(self):
        seq, ann = self.import_demo()
        props = list(analyze(seq))
        self.assertEqual(len(list(extract(props,ann))),16)
        with self.assertRaisesRegex(ValueError,'누락'):
            list(extract(props,[r for r in ann if r['segment'] != 'CDR3']))
        ann[-1]['expected_sequence'] = 'AA'
        with self.assertRaisesRegex(ValueError,'대조 서열'):
            list(extract(props,ann))

    def test_manual_core_annotations_fill_only_missing_fr(self):
        seq, ann = self.import_demo()
        props = list(analyze(seq))
        core = [r for r in ann if not r['segment'].startswith('FR')]
        rows = list(extract(props, core))
        self.assertEqual(len(rows), 16)
        self.assertEqual(rows[1]['sequence'], 'AC')
        self.assertIn('inferred', rows[1]['source'])
        fr = next(r for r in ann if r['segment'] == 'FR1')
        self.assertEqual(list(extract(props, core + [fr]))[1]['source'], fr['source'])
        with self.assertRaises(ValueError):
            list(extract(props, core + [dict(fr, end_aa='1', expected_sequence='')]))

    def test_structure_both_formats_and_mapping(self):
        seq, ann = self.import_demo()
        regions = list(extract(list(analyze(seq)),ann))
        structure = PDBParser(QUIET=True).get_structure('synthetic', str(EX/'synthetic.pdb'))
        io = MMCIFIO(); io.set_structure(structure)
        cif = self.folder/'same.cif'; io.save(str(cif))
        structure_cif = MMCIFParser(QUIET=True).get_structure('same', str(cif))
        for model in (structure[0],structure_cif[0]):
            rows = list(map_structure(regions,model,{'heavy':'H','light':'L'},'DEMO1','demo'))
            self.assertEqual(len(rows),28)
            self.assertEqual((rows[2]['amino_acid'],rows[2]['pdb_resseq'],rows[2]['pdb_insertion_code']),('D',102,'A'))
            with self.assertRaisesRegex(ValueError,'후보'):
                list(map_structure(regions,model,{'heavy':'Z'},'DEMO1','demo'))

    def test_reports_reject_mixed_schemes(self):
        seq, ann = self.import_demo()
        rows = list(extract(list(analyze(seq)),ann))
        p = self.folder/'regions.csv'
        write(p,REG,rows)
        self.assertEqual(len(collect([p])),2)
        q = self.folder/'mixed.csv'
        write(q,REG,[{**r,'scheme':'different'} if r['chain']=='light' else r for r in rows])
        with self.assertRaisesRegex(ValueError,'주석 기준'):
            collect([q])

    def test_public_sequence_examples(self):
        rows = list(analyze(read(EX/'public_sequences.csv')))
        self.assertEqual(len(rows),18)
        self.assertEqual(len({r['sample_id'] for r in rows}),9)
        self.assertEqual([r['length_aa'] for r in rows if r['sample_id']=='1VFB'],[116,107])

if __name__ == '__main__':
    unittest.main()
