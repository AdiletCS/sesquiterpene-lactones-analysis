import json
import unittest
from fractions import Fraction
from pathlib import Path
from rdkit import Chem

from src.indices import calculate, molecule, MethodologyUnresolved, require_validated, loss_cuts, cc_edges, carbons


if not (Path(__file__).resolve().parents[1]/'data/reference/table1_structures.json').is_file():
    raise unittest.SkipTest('Private reference inputs required: python -m src.local_inputs --source private_inputs')

DATA = json.loads((Path(__file__).resolve().parents[1] / 'data/reference/table1_structures.json').read_text(encoding='utf-8'))
P = DATA['precursor']


def calc(row):
    return calculate(P['smiles'], row['smiles'])


class TableOne(unittest.TestCase):
    def test_all_five_structures_parse_and_match_carbon_h_oxygen_counts(self):
        for row in DATA['examples']:
            with self.subTest(example=row['id']):
                got = calc(row)
                for key in ['N', 'h', 'o', 'b', 'f', 'c']:
                    self.assertEqual(got[key], row['published'][key], key)

    def test_all_five_exact_oxidation_fractions(self):
        for row in DATA['examples']:
            with self.subTest(example=row['id']):
                pub = row['published']
                self.assertEqual(Fraction(calc(row)['O']['fraction']),
                                 Fraction(pub['o']+3*pub['c']-pub['h'], pub['N']))

    def test_skeletal_fractions(self):
        for row in DATA['examples']:
            with self.subTest(example=row['id']):
                pub = row['published']
                self.assertEqual(Fraction(calc(row)['S']['fraction']), Fraction(pub['b']+pub['f'], pub['N']))

    def test_per_carbon_broken_and_formed_lists_in_paper(self):
        published_lists = [
            ([], [6,12]),
            ([], [5,6,10,12]),
            ([4,15], [1,5,5,6,12,15]),
            ([5,6,10,14], [5,5,8,10,12,14]),
            ([2,3,3,4,4,15], [1,2,4,5,5,8,12,15]),
        ]
        for row, (broken, formed) in zip(DATA['examples'], published_lists):
            with self.subTest(example=row['id']):
                r = calc(row)
                self.assertEqual(r['broken_carbon_positions'], broken)
                self.assertEqual(r['formed_carbon_positions'], formed)

    def test_results_do_not_depend_on_rdkit_atom_order(self):
        for row in DATA['examples']:
            with self.subTest(example=row['id']):
                mol = Chem.MolFromSmiles(row['smiles'])
                reordered = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
                r = calculate(P['smiles'], Chem.MolToSmiles(reordered, canonical=False))
                original = calc(row)
                for key in ['S','O','broken_CC','formed_CC','cyclic_C_hetero','h','o','c']:
                    self.assertEqual(r[key], original[key])

    def test_1252_has_two_loss_boundary_bonds(self):
        r = calc(DATA['examples'][4])
        self.assertEqual(r['missing_P_carbons'], [3])
        self.assertEqual(r['loss_boundary_CC'], [(2, 3), (3, 4)])
        self.assertEqual(r['c'], 1)
        self.assertEqual(r['O']['fraction'], '-5/14')
        self.assertEqual(r['loss_cut_audit'][0]['contributes_to_c'], 0)
        self.assertEqual(r['loss_cut_audit'][1]['released_lost_fragments'], [[3]])

    def test_1252_loss_count_is_independent_of_boundary_cut_order(self):
        p = molecule(P['smiles'])
        vertices = set(carbons(p))
        edges = cc_edges(p, vertices)
        a, audit = loss_cuts(vertices, edges, vertices-{3}, [(3, 4), (2, 3)])
        self.assertEqual(a, 1)
        self.assertEqual(audit[0]['contributes_to_c'], 0)
        self.assertEqual(audit[1]['released_lost_fragments'], [[3]])

    def test_1098_carbon_migration(self):
        r = calc(DATA['examples'][2])
        self.assertEqual(r['broken_CC'], [(4, 15)])
        self.assertEqual(r['formed_CC'], [(1, 5), (5, 15)])

    def test_ring_formation_counts_both_carbon_ends(self):
        r = calc(DATA['examples'][0])
        self.assertEqual(r['cyclic_C_hetero'], [[6, 102], [12, 102]])
        self.assertEqual(r['f'], 2)

    def test_angelate_excluded_by_mapping_not_by_expected_value(self):
        row = DATA['examples'][3]
        full, core = calc(row), calculate(P['smiles'], row['core_smiles'])
        self.assertEqual(full['accessory_carbons'], [201, 202, 203, 204, 205])
        for key in ['S', 'O', 'h', 'o', 'N']:
            self.assertEqual(full[key], core[key])

    def test_aromatic_representation_does_not_use_order_one_point_five(self):
        row = DATA['examples'][3]
        self.assertEqual(calc(row)['o'], 3)

    def test_missing_geometry_is_rejected(self):
        with self.assertRaises(MethodologyUnresolved):
            calculate(P['smiles'], DATA['examples'][0]['smiles'].replace('/', '').replace('\\', ''))

    def test_EZ_isomerization_counts_both_ends_broken_and_formed(self):
        m = Chem.MolFromSmiles(DATA['examples'][0]['smiles'])
        bymap = {a.GetAtomMapNum(): a for a in m.GetAtoms()}
        bond = m.GetBondBetweenAtoms(bymap[1].GetIdx(), bymap[10].GetIdx())
        bond.SetStereo(Chem.BondStereo.STEREOZ if bond.GetStereo()==Chem.BondStereo.STEREOE else Chem.BondStereo.STEREOE)
        Chem.SetDoubleBondNeighborDirections(m)
        r = calculate(P['smiles'], Chem.MolToSmiles(m))
        self.assertEqual(r['b'], 2)
        self.assertEqual(r['f'], 4)
        self.assertEqual(r['S']['fraction'], '2/5')

    def test_geometry_of_rearranged_environment_is_reported(self):
        r = calc(DATA['examples'][3])
        self.assertEqual([x['status'] for x in r['geometry_audit']], ['constitutional_environment_changed']*2)

    def test_validation_gate_blocks_unreproduced_results(self):
        with self.assertRaises(MethodologyUnresolved):
            require_validated([{'id': '1252', 'numerical_match': False}])

    def test_duplicate_atom_maps_rejected(self):
        with self.assertRaises(ValueError):
            molecule('[CH3:1][CH3:1]')

    def test_loss_of_two_carbons_is_one_intact_fragment(self):
        # A two-carbon sidechain is one lost moiety, not two lost carbons.
        count, audit = loss_cuts({1,2,3,4}, {(1,2),(2,3),(3,4)}, {1,2})
        self.assertEqual(count, 1)
        self.assertEqual(audit[0]['released_lost_fragments'], [[3,4]])

    def test_independent_sidechain_losses_are_two_events(self):
        count, _ = loss_cuts({1,2,3,4}, {(1,2),(2,3),(2,4)}, {1,2})
        self.assertEqual(count, 2)


if __name__ == '__main__':
    unittest.main()
