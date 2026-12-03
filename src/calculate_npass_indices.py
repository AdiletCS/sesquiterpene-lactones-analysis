"""Gated compound-level S/O calculation. Does NOT aggregate by plant taxa."""
import gzip
import hashlib
import json
import time
from pathlib import Path
import pandas as pd
from rdkit import rdBase
from .automatic_mapping import AutomaticMapper
from .run_mapping_validation import population,OUT


def main():
    gate=json.loads((OUT/'calculation_gate.json').read_text(encoding='utf8'))
    if not gate.get('full_run_allowed'):raise RuntimeError('Pilot review gate is not passed')
    controls=json.loads((OUT/'table1_automatic_audit.json').read_text(encoding='utf8'))
    if not all(r['passed'] for r in controls):raise RuntimeError('Table-1 validation incomplete')
    compounds,sources=population();mapper=AutomaticMapper();started=time.monotonic()
    visual=pd.read_csv(OUT/'sample_visual_review.csv',keep_default_na=False).set_index('np_id')
    rows=[];records=[]
    with gzip.open(OUT/'full_mapping_audit.jsonl.gz','wt',encoding='utf8') as stream:
        for i,row in enumerate(compounds.sort_values('np_id').itertuples(),1):
            r=mapper.evaluate(row.original_smiles,row.skeletal_code)
            record={'np_id':row.np_id,'skeletal_code':row.skeletal_code,'original_smiles':row.original_smiles,'result':r}
            stream.write(json.dumps(record,ensure_ascii=False)+'\n')
            records.append(record)
            rows.append({'np_id':row.np_id,'skeletal_code':row.skeletal_code,'original_smiles':row.original_smiles,
                'core_smiles':r['core_smiles'] or row.core_smiles,
                **{k:r[k] for k in ['mapping_status','S','O','S_exact','O_exact','notes','n_mappings','n_distinct_results']},
                'calculation_scope':'template_conditional_structural_homology',
                'canonical_smiles':row.canonical_smiles,
                'visual_review_status':visual.loc[row.np_id,'visual_review_status'] if row.np_id in visual.index else 'not_in_visual_sample'})
            if i%500==0:print(f'Compound-level mapping/calculation: {i}/{len(compounds)}',flush=True)
    results=pd.DataFrame(rows)
    # Add sets of names only to the unique-ID view; pairwise associations stay
    # in the second table, so genus and species lists cannot be mis-paired.
    tax=sources[sources.np_id.isin(results.np_id)].copy()
    for col in ['species','genus','family']:tax[col]=tax[col].fillna('')
    names=tax.groupby('np_id')[['species','genus','family']].agg(lambda x:'; '.join(sorted({v for v in x if v}))).reset_index()
    unique=results.merge(names,on='np_id',validate='one_to_one')
    leading=['np_id','species','genus','family','skeletal_code','original_smiles','core_smiles','mapping_status',
             'S','O','S_exact','O_exact','notes']
    unique=unique[leading+[c for c in unique if c not in leading]]
    unique.to_csv(OUT/'compound_results.csv',index=False,encoding='utf-8-sig')
    unique.to_parquet(OUT/'compound_results.parquet',index=False)
    paired=tax[['np_id','org_id','org_name','org_tax_level','species','genus','family','source_record_count']].merge(results,on='np_id',validate='many_to_one')
    paired=paired[leading+['org_id','org_name','org_tax_level','source_record_count']+
                  [c for c in paired if c not in leading+['org_id','org_name','org_tax_level','source_record_count']]]
    paired.to_csv(OUT/'results_with_plant_sources.csv',index=False,encoding='utf-8-sig')
    paired.to_parquet(OUT/'results_with_plant_sources.parquet',index=False)
    released=unique[unique.S.notna()&unique.O.notna()]
    withheld=unique[unique.S.isna()|unique.O.isna()]
    withheld.to_csv(OUT/'unresolved_calculations.csv',index=False,encoding='utf-8-sig')
    for metric in ['S','O']:
        freq=released.groupby([metric+'_exact',metric]).size().rename('n_npass_ids').reset_index().sort_values(metric)
        freq.to_csv(OUT/(metric+'_distribution.csv'),index=False,encoding='utf-8-sig')
    released.groupby(['S_exact','O_exact','S','O']).size().rename('n_npass_ids').reset_index().to_csv(OUT/'joint_S_O_distribution.csv',index=False,encoding='utf-8-sig')
    checks={
        'population_3169_unique_ids':len(unique)==3169 and unique.np_id.is_unique,
        'all_target_source_pairs_preserved':len(paired)==len(tax) and not paired.duplicated(['np_id','org_id']).any(),
        'no_numbers_on_withheld_rows':bool(withheld.S.isna().all() and withheld.O.isna().all()),
        'all_released_rows_unique_or_equivalent':bool(released.mapping_status.isin(['unique_mapping','multiple_equivalent_mappings']).all()),
        'all_released_rows_one_result_pair':bool(released.n_distinct_results.eq(1).all()),
        'canonical_equivalent_structures_consistent':bool((unique.groupby('canonical_smiles')[['S_exact','O_exact']].nunique()<=1).all().all()),
    }
    sample=json.loads((OUT/'sample_audit.json').read_text(encoding='utf8'))
    by_id=unique.set_index('np_id')
    checks['sample_results_unchanged_in_batch']=all(by_id.loc[r['np_id'],'S_exact']==r['result']['S_exact'] and
              by_id.loc[r['np_id'],'O_exact']==r['result']['O_exact'] and
              by_id.loc[r['np_id'],'mapping_status']==r['result']['mapping_status'] for r in sample)
    if not all(checks.values()):raise AssertionError(checks)
    (OUT/'batch_integrity_checks.json').write_text(json.dumps(checks,indent=2),encoding='utf8')
    per_code=unique.groupby(['skeletal_code','mapping_status']).size().rename('n_npass_ids').reset_index()
    per_code.to_csv(OUT/'calculation_status_by_skeleton.csv',index=False,encoding='utf-8-sig')
    summary={'n_population':len(unique),'n_released':len(released),'released_fraction':len(released)/len(unique),
      'n_withheld':len(withheld),'mapping_status_counts':unique.mapping_status.value_counts().to_dict(),
      'source_pairs':len(paired),'rdkit_version':rdBase.rdkitVersion,'elapsed_seconds':round(time.monotonic()-started,2),
      'n_unique_canonical_structures_released':released.canonical_smiles.nunique(),
      'S_summary':released.S.describe().to_dict(),'O_summary':released.O.describe().to_dict(),
      'no_taxonomic_statistics_run':True,'number_scope':'One observation per NPASS ID; source-table repetitions excluded from distributions'}
    (OUT/'batch_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf8')
    root=Path(__file__).resolve().parents[1]
    manifest={str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in
      [root/'src/automatic_mapping.py',root/'src/indices.py',root/'src/structure_screen.py',root/'data/reference/table1_structures.json',root/'data/reference/P_homology_registry.json',
       root/'data/reference/table1_unmapped_inputs.json',root/'results/npass_preparation/plant_compounds_screened.parquet']}
    (OUT/'calculation_manifest_sha256.json').write_text(json.dumps(manifest,indent=2),encoding='utf8')
    print(json.dumps(summary,ensure_ascii=False,indent=2),flush=True)
    return records


if __name__=='__main__':main()
