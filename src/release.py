"""Standalone I/O and validation commands; original scientific modules are unchanged."""
import argparse
from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
import zipfile

import numpy as np
import pandas as pd
from rdkit import rdBase
from .statistics_checks import exact_values, summary, taxon_statistics, distributions, broad_type

ROOT=Path(__file__).resolve().parents[1]
TABLE2_COLUMNS=['genus','family','n_species','n_npass_ids','n_unique_structures','n_pairs',
    'EA_S_pairs','EA_O_pairs','EA_S_species','EA_O_species','min_S','max_S','min_O','max_O',
    'EA_S_pairs_exact','EA_O_pairs_exact','EA_S_species_exact','EA_O_species_exact',
    'rank_S_pairs','rank_S_species','rank_O_pairs','rank_O_species']

def sha256(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
    return h.hexdigest()

def csv(path):
    path=Path(path)
    if path.parent.name=='derived' and path.parent.parent.name=='data':
        alias=CSV_ALIASES.get(path.name)
        if alias:path=path.parent.parent/alias
    return pd.read_csv(path,keep_default_na=False,dtype={'np_id':str,'skeletal_code':str})

def new_output(value):
    out=Path(value).resolve()
    if not out.is_relative_to(ROOT):raise ValueError('Output must be inside this repository')
    if out.exists():raise FileExistsError('Use a new output directory; previous runs are preserved')
    out.mkdir(parents=True)
    return out

def compare(actual,expected,keys,columns):
    a=actual[keys+columns].sort_values(keys).reset_index(drop=True)
    b=expected[keys+columns].sort_values(keys).reset_index(drop=True)
    pd.testing.assert_frame_equal(a,b,check_dtype=False,check_exact=False,atol=1e-12,rtol=1e-12)

def check_files(reference):
    manifest=json.loads((reference/'manifest.json').read_text(encoding='utf8'))['files']
    for name,h in manifest.items():
        if sha256(reference/name)!=h:raise AssertionError('Release integrity mismatch: '+name)
    return len(manifest)

def tables(chem,observations,reference):
    chem=chem.copy();released=exact_values(chem[chem.S_exact.ne('') & chem.O_exact.ne('')])
    obs=exact_values(observations)
    if 'canonical_smiles' not in obs:
        identities=csv(reference/'data/derived/structure_keys.csv')
        obs=obs.merge(identities,on='np_id',validate='many_to_one')
        if obs.structure_key.eq('').any():raise AssertionError('Missing structure identity')
        # Only identity is used by the unchanged taxon_statistics() function.
        obs['canonical_smiles']=obs.structure_key
    primary=obs.drop_duplicates('np_id')
    controls=csv(reference/'data/derived/table1_checked.csv')
    named=controls[['np_id','article_row','S_article','O_article']].merge(released,on='np_id',validate='one_to_one')
    sums=[];corr=[];dist=[]
    samples=[(named,'410_table1','Уникальный NPASS ID'),(primary,'2811_primary','Уникальный NPASS ID'),
             (released,'3132_calculated','Уникальный NPASS ID'),(obs,'9578_pairs','Пара NPASS ID–вид')]
    for frame,label,unit in samples:
        sums.append(summary(frame,label,unit))
        if unit=='Уникальный NPASS ID':
            dist.append(distributions(frame,label))
            for code,part in frame.groupby('skeletal_code'):
                corr.append({**summary(part,label,unit),'skeletal_code':code,'classification_level':'Точный код'})
            for name,part in frame.groupby(frame.skeletal_code.map(broad_type)):
                corr.append({**summary(part,label,unit),'skeletal_code':name,'classification_level':'Укрупнённая группа'})
    tax={rank:taxon_statistics(obs,rank) for rank in ['genus','tribe','family']}
    t2=tax['genus'][tax['genus'].family.eq('Asteraceae') & tax['genus'].n_species.ge(3)].copy()
    for metric in ['S','O']:
        for method in ['pairs','species']:
            t2[f'rank_{metric}_{method}']=t2[f'EA_{metric}_{method}'].rank(method='min',ascending=False)
        t2[f'rank_change_{metric}']=t2[f'rank_{metric}_species']-t2[f'rank_{metric}_pairs']
    tribes=['Anthemideae','Heliantheae','Eupatorieae','Cardueae','Inuleae']
    t3=tax['tribe'][tax['tribe'].family.eq('Asteraceae') & tax['tribe'].tribe.isin(tribes)].copy()
    counts=dict(classified_ids=len(chem),calculated_ids=len(released),excluded_ids=len(chem)-len(released),
                primary_ids=primary.np_id.nunique(),compound_species_pairs=len(obs),
                corrected_table2_genera=len(t2),species=obs.species.nunique(),
                distinct_genus_names=obs.genus.nunique(),genus_family_groups=len(tax['genus']),
                family_names=obs.family.nunique())
    required=dict(classified_ids=3169,calculated_ids=3132,excluded_ids=37,primary_ids=2811,
                  compound_species_pairs=9578,corrected_table2_genera=62,species=1487,
                  distinct_genus_names=794,genus_family_groups=795,family_names=155)
    if counts!=required:raise AssertionError((counts,required))
    if not chem.np_id.is_unique or obs.duplicated(['np_id','species']).any():raise AssertionError('Duplicate ID or pair')
    unknown=chem[chem.S_exact.eq('') | chem.O_exact.eq('')]
    held=csv(reference/'data/derived/excluded_37_with_reasons.csv')
    compare(unknown,held,['np_id'],['skeletal_code','mapping_status'])
    if unknown[['S','O']].astype(str).apply(lambda s:s.ne('')).any().any():
        raise AssertionError('Withheld rows must not contain released S/O numbers')
    merged=obs.merge(released[['np_id','skeletal_code','S_exact','O_exact']],on='np_id',suffixes=('_obs','_chem'),validate='many_to_one')
    if len(merged)!=len(obs):raise AssertionError('Missing chemical result')
    for key in ['skeletal_code','S_exact','O_exact']:
        if not merged[key+'_obs'].eq(merged[key+'_chem']).all():raise AssertionError('Inconsistent '+key)
    compare(pd.DataFrame(sums),csv(reference/'data/derived/sample_statistics.csv'),['sample'],
            ['n','S_mean','O_mean','S_min','S_max','O_min','O_max','pearson_r'])
    compare(t2,csv(reference/'data/derived/table2_corrected.csv'),['genus'],[c for c in TABLE2_COLUMNS if c!='genus'])
    compare(t3,csv(reference/'data/derived/table3_checked.csv'),['tribe'],
            ['n_species','n_npass_ids','n_pairs','EA_S_pairs','EA_O_pairs','EA_S_species','EA_O_species'])
    distribution=pd.concat(dist,ignore_index=True)
    compare(distribution,csv(reference/'data/derived/skeleton_distributions.csv'),
            ['sample','classification_level','skeletal_type'],['numerator','denominator','percent'])
    cor=pd.DataFrame(corr)
    # Undefined correlations are explicitly represented as missing, never zero.
    oldcorr=pd.read_csv(reference/'data/derived/correlation_by_skeleton.csv',dtype={'skeletal_code':str})
    compare(cor,oldcorr,['sample','classification_level','skeletal_code'],['n','S_mean','O_mean','pearson_r'])
    for rank,t in tax.items():
        old=csv(reference/f'data/derived/weighting_{rank}.csv')
        keys=[rank,'family'] if rank!='family' else ['family']
        columns=['n_species','n_npass_ids','n_unique_structures','n_pairs','EA_S_pairs','EA_O_pairs',
                 'EA_S_species','EA_O_species','min_S','max_S','min_O','max_O']
        compare(t,old,keys,columns)
    outputs=dict(sample_statistics=pd.DataFrame(sums),table2_corrected=t2.sort_values('genus'),
                 table3_checked=t3.sort_values('tribe'),skeleton_distributions=distribution,
                 correlation_by_skeleton=cor,**{'weighting_'+k:v for k,v in tax.items()})
    return counts,outputs

def write_tables(outputs,out):
    for name,frame in outputs.items():frame.to_csv(out/(name+'.csv'),index=False,encoding='utf-8-sig')

def verify(args):
    checked=check_files(ROOT)
    prepare_historical()
    out=new_output(args.output)
    chem=csv(ROOT/'data/derived/all_compound_indices_3169.csv')
    obs=csv(ROOT/'data/derived/compound_species_9578.csv')
    counts,outputs=tables(chem,obs,ROOT);write_tables(outputs,out)
    result=dict(mode='derived_results_only',raw_NPASS_reprocessed=False,
                chemical_S_O_recomputed_from_raw=False,release_files_verified=checked,counts=counts,
                detail='Recomputed statistics from distributed derived rows; not a full raw-data reproduction.')
    (out/'verification.json').write_text(json.dumps(result,indent=2),encoding='utf8')
    print(json.dumps(result,indent=2))

def reproduce(args):
    check_files(ROOT)
    if rdBase.rdkitVersion!='2022.09.5':raise RuntimeError('Exact reproduction requires RDKit 2022.09.5')
    prepare_historical()
    raw=Path(args.npass).resolve()
    files=metadata()['raw_snapshot']['files']
    for name,h in files.items():
        if not (raw/name).is_file():raise FileNotFoundError(raw/name)
        if sha256(raw/name)!=h:raise ValueError('Different NPASS snapshot: '+name)
    out=new_output(args.output)
    workspace=out/'workspace';workspace.mkdir()
    shutil.copytree(ROOT/'src',workspace/'src',ignore=shutil.ignore_patterns('__pycache__'))
    shutil.copytree(ROOT/'data/reference',workspace/'data/reference')
    env=os.environ.copy();env['PYTHONDONTWRITEBYTECODE']='1';env['PYTHONIOENCODING']='utf-8'
    command=[sys.executable,'-m','src.release','_worker','--npass',str(raw),'--reference',str(ROOT)]
    # Child has an isolated source/data root; immutable release inputs are never overwritten.
    with (out/'run.log').open('w',encoding='utf8') as log:
        process=subprocess.Popen(command,cwd=workspace,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                                 text=True,encoding='utf8',errors='replace')
        for line in process.stdout:
            print(line,end='',flush=True);log.write(line);log.flush()
        code=process.wait()
    if code:raise RuntimeError('Raw reproduction failed; inspect '+str(out/'run.log'))
    chem=csv(workspace/'results/automatic_mapping/compound_results.csv')
    obs=csv(workspace/'results/final_analysis/compound_species.csv')
    compare(chem,csv(ROOT/'data/derived/all_compound_indices_3169.csv'),['np_id'],['skeletal_code','mapping_status','S_exact','O_exact'])
    compare(obs,csv(ROOT/'data/derived/compound_species_9578.csv'),['np_id','species'],['genus','tribe','family','skeletal_code','S_exact','O_exact'])
    counts,outputs=tables(chem,obs,ROOT);write_tables(outputs,out)
    result=dict(mode='full_raw_with_frozen_taxonomy',raw_NPASS_reprocessed=True,
                chemical_S_O_recomputed_from_raw=True,raw_sha256=files,rdkit=rdBase.rdkitVersion,counts=counts,
                taxonomy='Frozen distributed snapshot; no new remote GBIF/NCBI resolution.',
                historical_1985_numeric_comparisons='Not run; outside the paper results reproduced here.')
    (out/'verification.json').write_text(json.dumps(result,indent=2),encoding='utf8')
    print('FULL RAW REPRODUCTION PASSED',flush=True)

def worker(args):
    # Fail rather than silently fetching different taxonomy or disclosing data.
    import urllib.request
    def offline(*a,**kw):raise RuntimeError('Network disabled in reproducibility worker')
    urllib.request.urlopen=offline
    reference=Path(args.reference)
    raw=Path(args.npass)
    from . import prepare_npass,calculate_npass_indices,final_statistics
    plant=pd.read_csv(raw/'NPASS3.0_species_info.txt',sep='\t',dtype=str,keep_default_na=False)
    plant=plant[plant.kingdom_name.eq('Viridiplantae')].copy()
    plant['lineage_query_taxid']=plant.family_tax_id.where(plant.family_tax_id.str.isdigit(),plant.genus_tax_id)
    plant['lineage_query_rank']=plant.family_tax_id.str.isdigit().map({True:'family',False:'genus'})
    records=json.loads((reference/'data/snapshots/plant_lineages.json').read_text(encoding='utf8'))['records']
    def scope(tid):
        r=records.get(tid)
        if not r:return 'unresolved'
        if not r['is_green_plant']:return 'lineage_conflict'
        return 'angiosperm' if r['is_angiosperm'] else 'other_green_plant'
    plant['taxonomic_scope']=plant.lineage_query_taxid.map(scope)
    plant['taxonomy_source']='NCBI Taxonomy efetch; ancestor 3398; family/genus lineage inference'
    (ROOT/'data/taxonomy').mkdir(parents=True)
    plant.to_parquet(ROOT/'data/taxonomy/plant_organisms.parquet',index=False)
    prepare_npass.DATA=raw
    prepare_npass.galleries=lambda _:None  # Presentation only, no scientific operations removed.
    prepare_npass.main()
    target=ROOT/'results/automatic_mapping';target.mkdir(parents=True)
    for name in ['calculation_gate.json','table1_automatic_audit.json','sample_visual_review.csv','sample_audit.json']:
        shutil.copy2(reference/'data/fixtures'/name,target/name)
    calculate_npass_indices.main()
    target=ROOT/'results/final_analysis';target.mkdir(parents=True)
    shutil.copy2(reference/'data/snapshots/modern_taxonomy.parquet',target/'modern_taxonomy.parquet')
    def no_historical_comparison(obs,tax,stats,historical):
        pd.DataFrame(columns=['genus']).to_csv(target/'article_genus_overlap.csv',index=False)
        return pd.DataFrame(columns=['comparison_status']),pd.DataFrame()
    # This callback only skips remote comparisons to old 1985 numerical tables.
    # Modern observations, aggregate(), exclusions and sensitivity analysis are unchanged.
    final_statistics.comparisons=no_historical_comparison
    final_statistics.main()


CSV_ALIASES = {'all_compound_indices_3169.csv': 'compound_results_3169.csv', 'excluded_37_with_reasons.csv': 'excluded_37.csv', 'table1_checked.csv': 'table1_410_machine_readable.csv', 'compound_species_9578.csv': 'compound_species_9578.csv', 'table2_corrected.csv': 'table2_corrected.csv', 'table3_checked.csv': 'table3_checked.csv'}

def metadata():
    return json.loads((ROOT/'manifest.json').read_text(encoding='utf8'))

def unpack_verified(archive,destination,expected):
    """Verify the complete archive before copying; never overwrite a different input."""
    destination=Path(destination).resolve()
    payload={}
    with zipfile.ZipFile(archive) as z:
        names=z.namelist()
        if len(names)!=len(expected) or set(names)!=set(expected):
            raise ValueError('Archive member set differs from manifest')
        for name,digest in expected.items():
            rel=Path(name)
            if rel.is_absolute() or rel.drive or '..' in rel.parts:
                raise ValueError('Unsafe archive member path')
            target=(destination/rel).resolve()
            if not target.is_relative_to(destination):raise ValueError('Archive path outside destination')
            value=z.read(name)
            if hashlib.sha256(value).hexdigest()!=digest:raise ValueError('Archive SHA256 mismatch: '+name)
            if target.exists() and (not target.is_file() or sha256(target)!=digest):
                raise ValueError('Refusing to overwrite a different input: '+name)
            payload[target]=value
    copied=0
    for target,value in payload.items():
        if not target.exists():
            target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(value);copied+=1
    return copied

def prepare_historical():
    m=metadata()
    return unpack_verified(ROOT/'data/historical_inputs.zip',ROOT,
                           m['archive_members']['data/historical_inputs.zip'])

def prepare(args):
    check_files(ROOT)
    historic=prepare_historical()
    raw=unpack_verified(ROOT/'data/npass_source.zip',ROOT/'data/npass',
                        metadata()['archive_members']['data/npass_source.zip'])
    print(f'Prepared {historic} historical and {raw} NPASS files; existing matching inputs kept.')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    commands=parser.add_subparsers(dest='command',required=True)
    p=commands.add_parser('prepare',help='Unpack and verify the exact NPASS and historical inputs')
    p.set_defaults(run=prepare)
    p=commands.add_parser('verify',help='Verify distributed results and recompute their statistics; no raw NPASS')
    p.add_argument('--output',default='outputs/derived_check');p.set_defaults(run=verify)
    p=commands.add_parser('reproduce',help='Full calculation from matching NPASS files, with frozen taxonomy')
    p.add_argument('--npass',required=True);p.add_argument('--output',default='outputs/raw_run');p.set_defaults(run=reproduce)
    p=commands.add_parser('_worker',help=argparse.SUPPRESS)
    p.add_argument('--npass',required=True);p.add_argument('--reference',required=True);p.set_defaults(run=worker)
    args=parser.parse_args();args.run(args)

if __name__=='__main__':main()
