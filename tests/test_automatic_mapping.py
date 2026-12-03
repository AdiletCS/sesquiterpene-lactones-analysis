import json
import random
import unittest
from pathlib import Path
from rdkit import Chem
from src.automatic_mapping import AutomaticMapper
from src.structure_screen import geometry


if not (Path(__file__).resolve().parents[1]/'data/reference/table1_structures.json').is_file():
    raise unittest.SkipTest('Private reference inputs required: python -m src.local_inputs --source private_inputs')

ROOT=Path(__file__).resolve().parents[1]


class AutomaticMappingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mapper=AutomaticMapper()
        cls.inputs=json.loads((ROOT/'data/reference/table1_unmapped_inputs.json').read_text(encoding='utf8'))
        cls.sample=json.loads((ROOT/'data/fixtures/sample_audit.json').read_text(encoding='utf8'))

    def test_five_unmapped_controls_exact_fractions(self):
        expected=[('2/15','-16/15'),('4/15','-16/15'),('8/15','-14/15'),('2/3','-16/15'),('1','-5/14')]
        for row,values in zip(self.inputs,expected):
            with self.subTest(control=row['id']):
                mol=Chem.MolFromSmiles(row['smiles'])
                self.assertTrue(all(a.GetAtomMapNum()==0 for a in mol.GetAtoms()))
                result=self.mapper.evaluate(row['smiles'],row['skeletal_code'],row['allow_nor_oxygen_replacement'])
                self.assertEqual((result['S_exact'],result['O_exact']),values)

    def test_nor_1252_identifies_lost_C3_without_a_target_map(self):
        row=self.inputs[4]
        r=self.mapper.evaluate(row['smiles'],None,True)
        self.assertEqual(r['mappings'][0]['missing_positions'],[3])
        self.assertEqual(r['mappings'][0]['calculation']['loss_boundary_CC'],[(2,3),(3,4)])
        self.assertEqual(r['mappings'][0]['calculation']['c'],1)

    def test_atom_order_permutations_preserve_every_control(self):
        rng=random.Random(91)
        for row in self.inputs:
            reference=self.mapper.evaluate(row['smiles'],row['skeletal_code'],row['allow_nor_oxygen_replacement'])
            mol=Chem.MolFromSmiles(row['smiles'])
            for _ in range(10):
                order=list(range(mol.GetNumAtoms()));rng.shuffle(order)
                shuffled=Chem.RenumberAtoms(mol,order)
                result=self.mapper.evaluate(Chem.MolToSmiles(shuffled,canonical=False),row['skeletal_code'],row['allow_nor_oxygen_replacement'])
                self.assertEqual((result['S_exact'],result['O_exact'],result['n_mappings']),
                                 (reference['S_exact'],reference['O_exact'],reference['n_mappings']))

    def test_arbitrary_target_atom_map_labels_are_ignored(self):
        for row in self.inputs:
            m=Chem.MolFromSmiles(row['smiles'])
            for a in m.GetAtoms():a.SetAtomMapNum(6000-17*a.GetIdx())
            r=self.mapper.evaluate(Chem.MolToSmiles(m,canonical=False),row['skeletal_code'],row['allow_nor_oxygen_replacement'])
            base=self.mapper.evaluate(row['smiles'],row['skeletal_code'],row['allow_nor_oxygen_replacement'])
            self.assertEqual((r['S_exact'],r['O_exact']),(base['S_exact'],base['O_exact']))

    def test_sample_invariant_under_atom_permutation(self):
        rng=random.Random(619)
        for row in self.sample:
            with self.subTest(np_id=row['np_id']):
                m=Chem.MolFromSmiles(row['original_smiles'])
                order=list(range(m.GetNumAtoms()));rng.shuffle(order)
                m=Chem.RenumberAtoms(m,order)
                r=self.mapper.evaluate(Chem.MolToSmiles(m,canonical=False),row['skeletal_code'])
                old=row['result']
                self.assertEqual((r['mapping_status'],r['S_exact'],r['O_exact'],r['n_mappings']),
                                 (old['mapping_status'],old['S_exact'],old['O_exact'],old['n_mappings']))

    def test_equivalent_maps_are_kept_and_agree(self):
        rows=[r for r in self.sample if r['result']['mapping_status']=='multiple_equivalent_mappings']
        self.assertTrue(rows)
        for row in rows:
            r=row['result'];self.assertGreater(r['n_mappings'],1)
            self.assertEqual(len({(x['calculation']['S']['fraction'],x['calculation']['O']['fraction']) for x in r['mappings']}),1)

    def test_actual_ambiguous_skeleton_does_not_choose_lowest_S(self):
        row=next(r for r in self.sample if r['np_id']=='NPC488307')
        r=self.mapper.evaluate(row['original_smiles'],row['skeletal_code'])
        self.assertEqual(r['mapping_status'],'ambiguous_mapping')
        self.assertGreater(r['n_distinct_results'],1)
        self.assertIsNone(r['S']);self.assertIsNone(r['O'])

    def test_unknown_geometry_keeps_O_diagnostic_but_releases_no_S_O(self):
        row=self.inputs[0]
        s=row['smiles'].replace('/','').replace('\\','')
        r=self.mapper.evaluate(s,'1')
        self.assertEqual(r['mapping_status'],'insufficient_stereochemistry')
        self.assertIsNone(r['S']);self.assertIsNone(r['O'])
        self.assertIsNone(r['mappings'][0]['calculation']['S'])
        self.assertEqual(r['mappings'][0]['calculation']['O']['fraction'],'-16/15')

    def test_deferred_homology_is_not_promoted_to_number(self):
        row=next(r for r in self.sample if r['skeletal_code']=='1.2.1.1')
        r=self.mapper.evaluate(row['original_smiles'],row['skeletal_code'])
        self.assertEqual(r['mapping_status'],'unsupported_structure')
        self.assertIsNone(r['S']);self.assertIsNone(r['O'])

    def test_small_ring_geometry_is_relative_to_homologous_carbon_refs(self):
        for smiles in ['[CH3:3][C:4]1=[CH:5][CH2:6][O:101][C:15]1=O',
                       '[CH3:3][C:4]1=[CH:5][CH2:6][CH2:7][O:101][C:15]1=O']:
            mol=Chem.MolFromSmiles(smiles);by={a.GetAtomMapNum():a.GetIdx() for a in mol.GetAtoms()}
            self.assertIsNone(geometry(mol,by[4],by[5],by[3],by[6]))
            self.assertEqual(geometry(mol,by[4],by[5],by[3],by[6],True),'E')
            self.assertEqual(geometry(mol,by[4],by[5],by[15],by[6],True),'Z')

    def test_implicit_small_ring_rule_does_not_guess_macrocycle_geometry(self):
        row=self.inputs[0];m=Chem.MolFromSmiles(row['smiles'].replace('/','').replace('\\',''))
        r=self.mapper.evaluate(Chem.MolToSmiles(m),'1')
        self.assertEqual(r['mapping_status'],'insufficient_stereochemistry')


if __name__=='__main__':unittest.main()
