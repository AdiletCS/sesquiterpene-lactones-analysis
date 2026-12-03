"""Join, clean and structurally screen plant NPASS records. NO S/O calculation."""
import csv
import hashlib
import json
import random
import time
from pathlib import Path
import pandas as pd
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import Draw, rdCoordGen
from rdkit.Chem.Draw import rdMolDraw2D
from .structure_screen import Classifier

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data/npass'
OUT=ROOT/'results/npass_preparation'


def read(name):return pd.read_csv(DATA/name,sep='\t',dtype=str,keep_default_na=False)


def write_csv(df,name):df.to_csv(OUT/name,index=False,encoding='utf-8-sig')


def draw_numbered(mol,path,size,legend,highlight=()):
    # Avoid several implicit stereocentre H labels colliding inside a fused ring.
    prepared=rdMolDraw2D.PrepareMolForDrawing(mol,addChiralHs=False)
    drawer=rdMolDraw2D.MolDraw2DCairo(*size)
    options=drawer.drawOptions();options.fixedFontSize=20;options.legendFontSize=26
    options.prepareMolsBeforeDrawing=False
    drawer.DrawMolecule(prepared,legend=legend,highlightAtoms=list(highlight),
                        highlightAtomColors={i:(.72,.90,.77) for i in highlight})
    drawer.FinishDrawing();Path(path).write_bytes(drawer.GetDrawingText())


def galleries(compounds):
    dest=OUT/'examples';dest.mkdir(exist_ok=True)
    rng=random.Random(20261110)
    classified=compounds[compounds.classification_status.eq('classified')]
    chosen=[];sections=['# Случайные структурные примеры',
        'Фиксированное зерно: 20261110. До трёх NPASS ID на каждый назначенный тип; '
        'внутри типа предпочтены разные canonical SMILES. '
        'Зелёным выделено извлечённое ядро. Номера — позиции атомов в original_smiles, с единицы; '
        'это НЕ нумерация P и не готовое соответствие для S.']
    for code,g in classified.groupby('skeletal_code',sort=True):
        pool=g.drop_duplicates('canonical_smiles').sort_values('np_id').to_dict('records')
        sample=rng.sample(pool,min(3,len(pool)))
        sections+=['## Тип '+code]
        for row in sample:
            mol=Chem.MolFromSmiles(row['original_smiles'])
            rdCoordGen.AddCoords(mol)
            atoms=[i-1 for i in json.loads(row['core_atom_indices'])]
            for atom in mol.GetAtoms():
                atom.SetProp('atomLabel',atom.GetSymbol()+str(atom.GetIdx()+1));atom.SetAtomMapNum(0)
            name=row['np_id']+'_'+code.replace('.','_')+'.png'
            draw_numbered(mol,dest/name,(1600,1100),row['np_id']+' | code '+code+' | original SMILES atom indices (1-based)',atoms)
            core=Chem.MolFromSmiles(row['core_smiles'])
            rdCoordGen.AddCoords(core)
            for atom in core.GetAtoms():atom.SetProp('atomLabel',atom.GetSymbol()+str(atom.GetIdx()+1))
            core_name=name.replace('.png','_core.png')
            draw_numbered(core,dest/core_name,(1100,800),row['np_id']+' | extracted core; local numbering')
            sections += ['### '+row['np_id'],f'![{row["np_id"]}](examples/{name})',
                         f'![Ядро](examples/{core_name})',
                         'Original SMILES:\n```text\n'+row['original_smiles']+'\n```',
                         'Core SMILES:\n```text\n'+row['core_smiles']+'\n```']
            chosen.append({'np_id':row['np_id'],'skeletal_code':code,'image':'examples/'+name,
                           'core_image':'examples/'+core_name,'random_seed':20261110})
    pd.DataFrame(chosen).to_csv(OUT/'example_manifest.csv',index=False,encoding='utf-8-sig')
    (OUT/'examples.md').write_text('\n\n'.join(sections)+'\n',encoding='utf8')
    html=['<!doctype html><html lang="ru"><meta charset="utf-8"><title>NPASS: структурные примеры</title>',
          '<style>body{font:16px system-ui;max-width:1400px;margin:32px auto;padding:0 20px;color:#17292b}img{width:100%;object-fit:contain}section{border-top:2px solid #3b8a72;padding:20px 0}.pair{display:grid;grid-template-columns:1.4fr 1fr;gap:12px}p{max-width:950px}</style>',
          '<h1>Структурные примеры NPASS</h1><p>Случайная выборка, seed 20261110. Зелёным выделено извлечённое ядро. '
          'На полной структуре указаны номера original_smiles с единицы; на ядре — локальные номера. '
          'Индексы S и O не рассчитывались.</p>']
    for r in chosen:
        html.append(f'<section><h2>{r["np_id"]} · {r["skeletal_code"]}</h2><div class="pair"><img src="{r["image"]}"><img src="{r["core_image"]}"></div></section>')
    (OUT/'examples.html').write_text('\n'.join(html)+'</html>',encoding='utf8')


def main():
    started=time.monotonic();OUT.mkdir(parents=True,exist_ok=True)
    raw_s=read('NPASS3.0_naturalproducts_structure.txt')
    raw_p=read('NPASS3.0_naturalproducts_species_pair.txt')
    org=read('NPASS3.0_species_info.txt')
    plants=pd.read_parquet(ROOT/'data/taxonomy/plant_organisms.parquet')
    stats={'raw_structure_rows':len(raw_s),'raw_source_rows':len(raw_p),'raw_organism_rows':len(org),
           'plant_organisms':len(plants),'plant_organisms_by_scope':plants.taxonomic_scope.value_counts().to_dict()}
    s=raw_s.drop_duplicates().copy()
    conflicts=s[s.np_id.duplicated(keep=False)]
    write_csv(conflicts,'conflicting_structure_ids.csv')
    if len(conflicts):raise ValueError('Conflicting structures per NPASS ID; no forced resolution')
    stats['exact_structure_duplicate_rows_removed']=len(raw_s)-len(s)
    p=raw_p[raw_p.org_id.isin(plants.org_id)].copy()
    stats['plant_source_records_before_dedup']=len(p)
    unique_ids=set(p.np_id)
    stats['plant_compounds_before_structure_filter']=len(unique_ids)
    stats['missing_structure_id_compounds']=len(unique_ids-set(s.np_id))
    missing_links=p[~p.np_id.isin(s.np_id)]
    missing_links.to_parquet(OUT/'plant_links_without_structure.parquet',index=False)
    p=p.drop_duplicates()
    stats['exact_source_duplicate_rows_removed']=stats['plant_source_records_before_dedup']-len(p)
    candidates_s=s[s.np_id.isin(unique_ids)].copy()
    missing=candidates_s[candidates_s.SMILES.isin(['','n.a.','NA','N/A'])]
    write_csv(missing,'missing_smiles.csv')
    work=candidates_s[~candidates_s.SMILES.isin(['','n.a.','NA','N/A'])]
    stats['plant_compounds_with_nonempty_smiles']=len(work)
    RDLogger.DisableLog('rdApp.error');RDLogger.DisableLog('rdApp.warning')
    classifier=Classifier();rows=[];invalid=[];cache={}
    for i,row in enumerate(work.itertuples(index=False),1):
        smi=row.SMILES
        try:
            mol=Chem.MolFromSmiles(smi)
            if mol is None:raise ValueError('RDKit MolFromSmiles returned None (parse or sanitization failure)')
        except Exception as e:
            invalid.append({'np_id':row.np_id,'original_smiles':smi,'error':str(e)})
            continue
        for atom in mol.GetAtoms():atom.SetAtomMapNum(0)
        # Indices remain those of original_smiles, despite removal of map labels.
        canonical=Chem.MolToSmiles(mol,isomericSmiles=True)
        if smi in cache:result=cache[smi]
        else:
            # A classifier exception must fail visibly, not masquerade as invalid SMILES.
            result=classifier.classify(mol);cache[smi]=result
        rows.append({'np_id':row.np_id,'original_smiles':smi,'canonical_smiles':canonical,
                     'structure_group':hashlib.sha256(canonical.encode()).hexdigest(),**result})
        if i%5000==0:print(f'RDKit/screening {i}/{len(work)}; candidates {sum(bool(x["is_candidate"]) for x in rows)}',flush=True)
    RDLogger.EnableLog('rdApp.error');RDLogger.EnableLog('rdApp.warning')
    compounds=pd.DataFrame(rows)
    write_csv(pd.DataFrame(invalid,columns=['np_id','original_smiles','error']),'invalid_smiles.csv')
    stats['valid_smiles_compounds']=len(compounds);stats['invalid_smiles_compounds']=len(invalid)
    compounds.to_parquet(OUT/'plant_compounds_screened.parquet',index=False)
    valid_ids=set(compounds.np_id)
    provenance=p[p.np_id.isin(valid_ids)].copy()
    provenance.to_parquet(OUT/'plant_source_records.parquet',index=False)
    relations=provenance[['np_id','org_id']].drop_duplicates()
    counts=provenance.groupby(['np_id','org_id']).size().rename('source_record_count').reset_index()
    relations=relations.merge(counts,on=['np_id','org_id'],validate='one_to_one')
    taxcols=['org_id','org_name','org_tax_level','org_tax_id','species_tax_id','species_name','genus_tax_id','genus_name',
             'family_tax_id','family_name','if_org_coculture','if_org_engineered','if_org_symbiont',
             'taxonomic_scope','lineage_query_taxid','lineage_query_rank','taxonomy_source']
    tax=plants[taxcols].replace('n.a.','').rename(columns={'species_name':'species','genus_name':'genus','family_name':'family'})
    relations=relations.merge(tax,on='org_id',validate='many_to_one')
    relations.to_parquet(OUT/'plant_compound_sources.parquet',index=False)
    # Full clean joined table keeps every valid NPASS_ID-organism association.
    merged=relations.merge(compounds,on='np_id',validate='many_to_one')
    merged.to_parquet(OUT/'plant_merged_clean.parquet',index=False)
    candidate=compounds[compounds.is_candidate].copy()
    candidate_sources=merged[merged.is_candidate].copy()
    leading=['np_id','original_smiles','core_smiles','org_id','species','genus','family','skeletal_code',
             'classification_status','classification_confidence','taxonomic_scope']
    candidate_sources=candidate_sources[leading+[c for c in candidate_sources if c not in leading]]
    write_csv(candidate_sources,'candidate_sources_all_plants.csv')
    candidate_sources.to_parquet(OUT/'candidate_sources_all_plants.parquet',index=False)
    angio=candidate_sources[candidate_sources.taxonomic_scope.eq('angiosperm')]
    write_csv(angio,'candidate_sources_angiosperms.csv')
    write_csv(candidate,'candidate_compounds.csv')
    ambiguous=candidate[candidate.classification_status.str.startswith('ambiguous')]
    write_csv(ambiguous,'ambiguous_compounds.csv')
    review=candidate[~candidate.classification_status.eq('classified')]
    write_csv(review,'unresolved_candidates.csv')
    angio_ids=set(relations.loc[relations.taxonomic_scope.eq('angiosperm'),'np_id'])
    all_plant_compound_ids=set(p.np_id)
    raw_angio_ids=set(p.loc[p.org_id.isin(plants.loc[plants.taxonomic_scope.eq('angiosperm'),'org_id']),'np_id'])
    stats.update(plant_unique_valid_structures=compounds.canonical_smiles.nunique(),
                 plant_valid_source_pairs=len(relations),candidate_compounds=len(candidate),
                 candidate_unique_structures=candidate.canonical_smiles.nunique(),
                 candidate_source_pairs=len(candidate_sources),
                 classified_compounds=int(candidate.classification_status.eq('classified').sum()),
                 ambiguous_compounds=len(ambiguous),
                 status_counts=candidate.classification_status.value_counts().to_dict(),
                 angiosperm_compounds_before_structure_filter=len(raw_angio_ids),
                 angiosperm_valid_smiles_compounds=len(angio_ids),
                 angiosperm_candidate_compounds=angio.np_id.nunique(),
                 angiosperm_candidate_source_pairs=len(angio))
    distrib=[]
    manifest=json.loads((ROOT/'data/reference/skeletal_templates.json').read_text(encoding='utf8'))['templates']
    for t in manifest:
        a=candidate[candidate.skeletal_code.eq(t['code'])]
        b=a[a.np_id.isin(angio_ids)]
        distrib.append({'skeletal_code':t['code'],'figure':t['figure'],'template_active':t['active'],
                        'plant_npass_ids':len(a),'plant_unique_structures':a.canonical_smiles.nunique(),
                        'angiosperm_npass_ids':len(b),'angiosperm_unique_structures':b.canonical_smiles.nunique(),
                        'template_note':t['note']})
    distribution=pd.DataFrame(distrib);write_csv(distribution,'skeletal_distribution.csv')
    galleries(candidate)
    stats['rdkit_version']=rdBase.rdkitVersion;stats['elapsed_seconds']=round(time.monotonic()-started,2)
    stats['input_sha256']={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in DATA.glob('*.txt')}
    (OUT/'filtering_stats.json').write_text(json.dumps(stats,ensure_ascii=False,indent=2),encoding='utf8')
    print(json.dumps(stats,ensure_ascii=False,indent=2),flush=True)
    return stats


if __name__=='__main__':main()
