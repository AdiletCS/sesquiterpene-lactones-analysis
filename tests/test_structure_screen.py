import json
import unittest
from pathlib import Path
from rdkit import Chem
from src.structure_screen import Classifier, geometry


if not (Path(__file__).resolve().parents[1]/'data/reference/table1_structures.json').is_file():
    raise unittest.SkipTest('Private reference inputs required: python -m src.local_inputs --source private_inputs')

ROOT=Path(__file__).resolve().parents[1]


class StructuralScreen(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c=Classifier()
        cls.examples=json.loads((ROOT/'data/reference/table1_structures.json').read_text(encoding='utf8'))['examples']

    def classify(self,smi):return self.c.classify(Chem.MolFromSmiles(smi))

    def test_article_reference_structures_with_independent_expected_codes(self):
        for row,code in zip(self.examples[:4],['1','1.2','1.1.1','1.2.1.2']):
            with self.subTest(example=row['id']):
                r=self.classify(row['smiles'])
                self.assertEqual(r['skeletal_code'],code)
                self.assertEqual(r['classification_status'],'classified')

    def test_missing_germacrane_geometry_is_not_forced(self):
        s=self.examples[0]['smiles'].replace('/','').replace('\\','')
        r=self.classify(s)
        self.assertEqual(r['skeletal_code'],'')
        self.assertEqual(r['classification_status'],'ambiguous_geometry')
        self.assertEqual(set(r['possible_skeletal_codes'].split(';')),{'1','1.3','1.4','1.6'})

    def test_all_four_germacrane_configurations(self):
        for invert_a,invert_b,code in [(False,False,'1'),(False,True,'1.3'),(True,False,'1.4'),(True,True,'1.6')]:
            with self.subTest(code=code):
                mol=Chem.MolFromSmiles(self.examples[0]['smiles'])
                by={a.GetAtomMapNum():a.GetIdx() for a in mol.GetAtoms()}
                for invert,(a,b) in zip([invert_a,invert_b],[(1,10),(4,5)]):
                    if invert:
                        bond=mol.GetBondBetweenAtoms(by[a],by[b])
                        bond.SetStereo(Chem.BondStereo.STEREOZ if bond.GetStereo()==Chem.BondStereo.STEREOE else Chem.BondStereo.STEREOE)
                Chem.SetDoubleBondNeighborDirections(mol)
                self.assertEqual(self.classify(Chem.MolToSmiles(mol))['skeletal_code'],code)

    def test_angeloyl_substituent_does_not_require_C15_whole_molecule(self):
        r=self.classify(self.examples[3]['smiles'])
        self.assertEqual(r['skeletal_code'],'1.2.1.2')
        self.assertEqual(sum(a.GetAtomicNum()==6 for a in Chem.MolFromSmiles(r['core_smiles']).GetAtoms()),15)
        self.assertTrue(json.loads(r['core_cut_bonds']))

    def test_numbering_does_not_change_classification(self):
        row=self.examples[0]
        mol=Chem.MolFromSmiles(row['smiles'])
        mol=Chem.RenumberAtoms(mol,list(reversed(range(mol.GetNumAtoms()))))
        for atom in mol.GetAtoms():atom.SetAtomMapNum(0)
        self.assertEqual(self.classify(Chem.MolToSmiles(mol,canonical=False))['skeletal_code'],'1')

    def test_oxidized_methyl_changing_CIP_priority_preserves_chain_geometry(self):
        mol=Chem.MolFromSmiles(self.examples[0]['smiles'])
        rw=Chem.RWMol(mol);by={a.GetAtomMapNum():a.GetIdx() for a in rw.GetAtoms()}
        rw.GetAtomWithIdx(by[15]).SetNumExplicitHs(2)
        o=rw.AddAtom(Chem.Atom('O'));rw.AddBond(by[15],o,Chem.BondType.SINGLE)
        changed=rw.GetMol();Chem.SanitizeMol(changed);Chem.SetDoubleBondNeighborDirections(changed)
        self.assertEqual(self.classify(Chem.MolToSmiles(changed))['skeletal_code'],'1')

    def test_small_non_sesquiterpene_lactone_not_candidate(self):
        self.assertFalse(self.classify('O=C1OCCC1')['is_candidate'])

    def test_acyclic_ester_with_many_carbons_not_candidate(self):
        self.assertFalse(self.classify('CCCCCCCCCCCCCC(=O)OCC')['is_candidate'])

    def test_broad_screen_is_not_a_positive_classification(self):
        r=self.classify('CCCCCCCCCC1CCC(=O)O1')
        self.assertTrue(r['is_candidate'])
        self.assertEqual(r['skeletal_code'],'')
        self.assertEqual(r['classification_status'],'unmatched_candidate')

    def test_nor_reference_not_forced_into_nearest_template(self):
        r=self.classify(self.examples[4]['smiles'])
        self.assertTrue(r['is_candidate'])
        self.assertEqual(r['skeletal_code'],'')

    def test_problematic_eremophilane_figure_is_explicitly_deferred(self):
        ts=json.loads((ROOT/'data/reference/skeletal_templates.json').read_text(encoding='utf8'))['templates']
        self.assertEqual(len(ts),26)
        self.assertEqual({t['code'] for t in ts if not t['active']},{'1.2.1','1.2.1.4'})


if __name__=='__main__':unittest.main()
