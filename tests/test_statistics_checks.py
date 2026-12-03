import math
import unittest
from fractions import Fraction
from pathlib import Path
import pandas as pd
from src.statistics_checks import summary, taxon_statistics, distributions, broad_type

ROOT=Path(__file__).resolve().parents[1]

def fixture():
    # Species alpha has three compounds, beta only one. Publications are irrelevant.
    return pd.DataFrame([dict(np_id=c,species=sp,genus='G',tribe='T',family='F',
        skeletal_code=code,canonical_smiles=c,S_exact=s,O_exact=o,S=float(Fraction(s)),
        O=float(Fraction(o)),n_source_records=pubs) for c,sp,code,s,o,pubs in [
        ('a','G alpha','1.1','0','-1',100),('b','G alpha','1.1.1','0','-1',1),
        ('c','G alpha','1.2','0','-1',1),('d','G beta','1.1','1','0',1)]])

class ReviewerStatisticsTests(unittest.TestCase):
    def test_equal_species_weight_is_not_pair_mean(self):
        row=taxon_statistics(fixture(),'genus').iloc[0]
        self.assertEqual(row.EA_S_pairs_exact,'1/4')
        self.assertEqual(row.EA_S_species_exact,'1/2')
        self.assertEqual(row.EA_O_pairs_exact,'-3/4')
        self.assertEqual(row.EA_O_species_exact,'-1/2')
        self.assertEqual((row.n_npass_ids,row.n_pairs,row.n_species),(4,4,2))

    def test_conflicting_compound_values_are_rejected(self):
        d=fixture();d.loc[3,'np_id']='a'
        with self.assertRaises(ValueError):taxon_statistics(d,'genus')

    def test_duplicates_and_publication_counts_do_not_change_means(self):
        d=fixture(); d.n_source_records=1000000
        actual=taxon_statistics(pd.concat([d,d.iloc[[0]]]),'tribe').iloc[0]
        self.assertEqual(actual.EA_S_pairs_exact,'1/4')
        self.assertEqual(actual.EA_S_species_exact,'1/2')
        self.assertEqual(actual.n_pairs,4)

    def test_summary_uses_exact_not_rounded_values(self):
        d=fixture();d.S=999;d.O=999
        row=summary(d,'fixture','pairs')
        self.assertEqual(row['S_mean'],.25)
        self.assertEqual(row['O_mean'],-.75)
        self.assertAlmostEqual(row['pearson_r'],1)

    def test_constant_or_small_sample_correlation_is_undefined(self):
        d=fixture().iloc[:3]
        self.assertIsNone(summary(d,'x','id')['pearson_r'])
        self.assertIsNone(summary(fixture().iloc[:2],'x','id')['pearson_r'])

    def test_exact_codes_and_derivatives_have_separate_percentages(self):
        d=fixture().iloc[:3]
        dist=distributions(d,'fixture')
        exact=dist[dist.skeletal_type.eq('Только точные коды 1.1 и 1.2')].iloc[0]
        broad=dist[dist.skeletal_type.eq('Коды 1.1* и 1.2*, кроме 1.2.1*')].iloc[0]
        self.assertEqual((exact.numerator,exact.denominator),(2,3))
        self.assertEqual((broad.numerator,broad.denominator),(3,3))
        self.assertNotEqual(broad_type('1.2.1.2'),broad_type('1.2'))

    def test_saved_table2_has_only_qualifying_genera(self):
        p=ROOT/'data/derived/table2_corrected.csv'
        if not p.exists():self.skipTest('Generate reviewer analysis first')
        d=pd.read_csv(p)
        self.assertTrue(d.n_species.ge(3).all())
        self.assertFalse(d.genus.eq('Psilostrophe').any())
        obs=pd.read_csv(ROOT/'data/derived/compound_species_9578.csv')
        for row in d.itertuples():
            part=obs[obs.genus.eq(row.genus)&obs.family.eq('Asteraceae')]
            self.assertEqual(row.n_npass_ids,part.np_id.nunique())
            self.assertEqual(row.n_pairs,len(part))
            self.assertAlmostEqual(row.EA_S_pairs,part.S.mean(),places=12)
            self.assertAlmostEqual(row.EA_S_species,part.groupby('species').S.mean().mean(),places=12)

    def test_saved_37_reasons_account_for_every_withheld_id(self):
        p=ROOT/'data/derived/excluded_37_with_reasons.csv'
        if not p.exists():self.skipTest('Generate reviewer analysis first')
        d=pd.read_csv(p)
        self.assertEqual(len(d),37);self.assertTrue(d.np_id.is_unique)
        self.assertEqual(d.mapping_status.value_counts().to_dict(),
                         {'unsupported_structure':29,'ambiguous_mapping':5,'insufficient_stereochemistry':3})
        self.assertFalse(d.enumeration_limit_reached.any())

if __name__=='__main__':unittest.main()
