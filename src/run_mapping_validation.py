"""Automatic Table-1 controls and a fixed stratified NPASS pilot, no full batch."""
import ast
import json
import random
from fractions import Fraction
from pathlib import Path
import pandas as pd
from rdkit import Chem
from .automatic_mapping import AutomaticMapper,load_registry
from .structure_screen import Classifier

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/automatic_mapping'
SEED=202611102


def controls(mapper):
    old=json.loads((ROOT/'data/reference/table1_structures.json').read_text(encoding='utf8'))
    rows=[];inputs=[]
    classifier=Classifier()
    for ref in old['examples']:
        m=Chem.MolFromSmiles(ref['smiles'])
        labels={a.GetIdx():a.GetAtomMapNum() for a in m.GetAtoms()}
        for a in m.GetAtoms():a.SetAtomMapNum(0)
        smiles=Chem.MolToSmiles(m,isomericSmiles=True)
        output_order=ast.literal_eval(m.GetProp('_smilesAtomOutputOrder'))
        code=classifier.classify(Chem.MolFromSmiles(smiles))['skeletal_code'] or None
        expected_mapping={str(labels[oldidx]):newidx+1 for newidx,oldidx in enumerate(output_order)
                          if 1<=labels[oldidx]<=15}
        # Expected mapping is used ONLY after the black-box mapper has returned.
        inp={'id':ref['id'],'smiles':smiles,'skeletal_code':code,
             'allow_nor_oxygen_replacement':code is None}
        inputs.append(inp)
        r=mapper.evaluate(smiles,code,allow_nor_oxygen_replacement=code is None)
        p=ref['published']
        target_s=Fraction(p['b']+p['f'],p['N']);target_o=Fraction(p['o']+3*p['c']-p['h'],p['N'])
        count_match=all(all(entry.get('calculation',{}).get(key)==p[key]
                        for key in ['N','b','f','h','o','c']) for entry in r['mappings'])
        ref_match=bool(r['mappings']) and all(entry['mapping']==expected_mapping for entry in r['mappings'])
        ok=(r['S_exact']==str(target_s) and r['O_exact']==str(target_o) and count_match and ref_match)
        rows.append({'id':ref['id'],'input':inp,'result':r,'passed':ok,
                     'reference_mapping_matched':ref_match,'reference_counts_matched':count_match,
                     'expected_S_exact':str(target_s),'expected_O_exact':str(target_o),
                     'published_S':p['S'],'published_O':p['O']})
    (ROOT/'data/reference/table1_unmapped_inputs.json').write_text(json.dumps(inputs,indent=2),encoding='utf8')
    (OUT/'table1_automatic_audit.json').write_text(json.dumps(rows,ensure_ascii=False,indent=2),encoding='utf8')
    pd.DataFrame([{'id':r['id'],'passed':r['passed'],'reference_mapping_matched':r['reference_mapping_matched'],
          'mapping_status':r['result']['mapping_status'],'n_mappings':r['result']['n_mappings'],
          'S_exact':r['result']['S_exact'],'O_exact':r['result']['O_exact'],
          'published_S':r['published_S'],'published_O':r['published_O']} for r in rows]).to_csv(OUT/'table1_automatic.csv',index=False,encoding='utf-8-sig')
    return rows


def population():
    compounds=pd.read_parquet(ROOT/'results/npass_preparation/plant_compounds_screened.parquet')
    sources=pd.read_parquet(ROOT/'results/npass_preparation/plant_compound_sources.parquet')
    sources=sources[sources.taxonomic_scope.eq('angiosperm')]
    compounds=compounds[compounds.np_id.isin(sources.np_id)&compounds.classification_status.eq('classified')].copy()
    if len(compounds)!=3169:raise ValueError('Population differs from the approved 3169 IDs')
    return compounds,sources


def select_sample(compounds):
    rng=random.Random(SEED);selected=[]
    for code,group in compounds.groupby('skeletal_code',sort=True):
        pool=group.drop_duplicates('canonical_smiles').sort_values('np_id').copy()
        def stratum(row):
            ncore=sum(a.GetAtomicNum()==6 for a in Chem.MolFromSmiles(row.core_smiles).GetAtoms())
            nwhole=sum(a.GetAtomicNum()==6 for a in Chem.MolFromSmiles(row.original_smiles).GetAtoms())
            return 'nor_C14' if ncore==14 else ('C15_no_external_carbon' if nwhole==15 else 'C15_with_external_substituents')
        pool['sample_stratum']=[stratum(row) for row in pool.itertuples()]
        chosen=[]
        for stratum,part in pool.groupby('sample_stratum',sort=True):
            chosen.append(rng.choice(part.np_id.tolist()))
        rest=pool.loc[~pool.np_id.isin(chosen),'np_id'].tolist()
        chosen+=rng.sample(rest,min(max(0,4-len(chosen)),len(rest)))
        selected.extend(pool[pool.np_id.isin(chosen)].to_dict('records'))
    return pd.DataFrame(selected).sort_values(['skeletal_code','np_id'])


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    mapper=AutomaticMapper()
    (ROOT/'data/reference/P_homology_registry.json').write_text(json.dumps(load_registry(),ensure_ascii=False,indent=2),encoding='utf8')
    checks=controls(mapper)
    print('Automatic Table 1:',sum(r['passed'] for r in checks),'/ 5',flush=True)
    compounds,sources=population();sample=select_sample(compounds)
    sample[['np_id','skeletal_code','sample_stratum','original_smiles','core_smiles']].to_csv(OUT/'sample_manifest.csv',index=False,encoding='utf-8-sig')
    results=[]
    for row in sample.itertuples():
        result=mapper.evaluate(row.original_smiles,row.skeletal_code)
        results.append({'np_id':row.np_id,'skeletal_code':row.skeletal_code,'original_smiles':row.original_smiles,
                        'sample_stratum':row.sample_stratum,'result':result})
    (OUT/'sample_audit.json').write_text(json.dumps(results,ensure_ascii=False,indent=2),encoding='utf8')
    pd.DataFrame([{'np_id':r['np_id'],'skeletal_code':r['skeletal_code'],'sample_stratum':r['sample_stratum'],
           **{k:r['result'][k] for k in ['mapping_status','n_mappings','n_distinct_results','S','O','S_exact','O_exact','notes']}}
           for r in results]).to_csv(OUT/'sample_results.csv',index=False,encoding='utf-8-sig')
    summary={'seed':SEED,'n_population':len(compounds),'n_sample':len(results),'n_types':sample.skeletal_code.nunique(),
        'table1_passed':all(r['passed'] for r in checks),'sample_status_counts':pd.Series([r['result']['mapping_status'] for r in results]).value_counts().to_dict(),
        'sample_strata':sample.sample_stratum.value_counts().to_dict(),'full_batch_authorized_by_gate':False,
        'gate_note':'Pending visual audit and permutation/symmetry tests; no full-population S/O run in this command'}
    (OUT/'pilot_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf8')
    print(json.dumps(summary,ensure_ascii=False,indent=2),flush=True)


if __name__=='__main__':main()
