"""Deduplicated compound-species statistics; reuses immutable S/O results."""
import concurrent.futures
import hashlib
import json
from fractions import Fraction
from pathlib import Path
import numpy as np
import pandas as pd
from .final_taxonomy import normalized,gbif_query,resolved_gbif

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/final_analysis'
REF=ROOT/'data/reference/article_1985'
CONFIG={'plot_min_species':3,'plot_min_observations':10,'species_small_n_compounds':3,
        'main_compound_identity':'NPASS ID','tribe_missing_policy':'retain in species/genus/family; exclude from tribe aggregation',
        'infraspecific_policy':'collapse to accepted species; no direct comparison to infraspecific 1985 mean',
        'unknown_species_policy':'exclude from species-weighted statistics; retain in audit',
        'family_rule_primary':'compound-species frequency weighted',
        'Asteraceae_article_rule':'unweighted arithmetic mean of tribe EAs; separate field'}


def csv(df,name):df.to_csv(OUT/name,index=False,encoding='utf-8-sig')


def harmonize_taxonomy(tax):
    tax=tax.copy().fillna('');tax['species_consensus_conflict']=False
    for species,part in tax[tax.species.ne('')].groupby('species'):
        preferred=part[part.accepted_species_key.str.startswith('gbif:')]
        pool=preferred if len(preferred) else part
        identities=pool[['genus','family']].drop_duplicates()
        keys=set(preferred.accepted_species_key)
        if len(identities)!=1 or len(keys)>1:
            tax.loc[part.index,'species_consensus_conflict']=True;continue
        genus,family=identities.iloc[0].tolist()
        if species.split()[0]!=genus:
            tax.loc[part.index,'species_consensus_conflict']=True;continue
        tribes=set(part.loc[part.tribe.ne(''),'tribe'])
        tribe=next(iter(tribes)) if len(tribes)==1 else ''
        key=next(iter(keys)) if keys else sorted(set(part.accepted_species_key))[0]
        combined='; '.join(sorted(set(part.taxonomy_source)))
        for idx in part.index:
            changed=(tax.loc[idx,'family']!=family or tax.loc[idx,'genus']!=genus or tax.loc[idx,'tribe']!=tribe)
            tax.loc[idx,['genus','family','tribe','accepted_species_key']]=[genus,family,tribe,key]
            if changed:
                tax.loc[idx,'taxonomy_source']=combined
                tax.loc[idx,'taxonomy_status']='species_resolved;exact_species_consensus;'+('tribe_confirmed' if tribe else 'tribe_unavailable')
            if len(tribes)>1:tax.loc[idx,'tribe_status']='conflicting_species_tribe_sources'
    return tax


def aggregate(df,rank,compound_key='np_id'):
    keys={'species':['species','genus','family'],'genus':['genus','family'],
          'tribe':['tribe','family'],'family':['family']}[rank]
    use=df.copy()
    for key in keys:use=use[use[key].ne('')]
    use=use.drop_duplicates([compound_key,'species','family'])
    rows=[];weights=[];codes=[]
    for key,part in use.groupby(keys,sort=True):
        if not isinstance(key,tuple):key=(key,)
        identity=dict(zip(keys,key));name=identity[rank]
        ssum=Fraction(0);osum=Fraction(0)
        for comp,observations in part.groupby(compound_key):
            n=observations.species.nunique()
            s=Fraction(observations.S_exact.iloc[0]);o=Fraction(observations.O_exact.iloc[0])
            ssum+=s*n;osum+=o*n
            weights.append({'rank':rank,'taxon':name,'family':identity.get('family',''),'compound_key':comp,
                'n_species_for_compound':n,'S_exact':str(s),'O_exact':str(o),
                'S_times_n_exact':str(s*n),'O_times_n_exact':str(o*n)})
        nobs=len(part);nsp=part.species.nunique();ncomp=part[compound_key].nunique()
        eas=ssum/nobs;eao=osum/nobs
        bycode={}
        for code,p in part.groupby('skeletal_code'):
            bycode[code]=p[compound_key].nunique()
            codes.append({'rank':rank,'taxon':name,'family':identity.get('family',''),'skeletal_code':code,
                          'n_compounds':p[compound_key].nunique(),'n_species':p.species.nunique(),'n_observations':len(p)})
        small=ncomp<CONFIG['species_small_n_compounds'] if rank=='species' else nsp<3 or nobs<10
        row={'taxon':name,**identity,'n_species':nsp,'n_compounds':ncomp,'n_observations':nobs,
             'EA_S':float(eas),'EA_O':float(eao),'min_S':part.S.min(),'max_S':part.S.max(),
             'delta_S':part.S.max()-part.S.min(),'min_O':part.O.min(),'max_O':part.O.max(),
             'delta_O':part.O.max()-part.O.min(),'skeletal_distribution':json.dumps(bycode,separators=(',',':')),
             'EA_S_exact':str(eas),'EA_O_exact':str(eao),'weighted_S_sum':float(ssum),'weighted_O_sum':float(osum),
             'weighted_S_sum_exact':str(ssum),'weighted_O_sum_exact':str(osum),
             'n_unique_structures':part.canonical_smiles.nunique(),'small_sample':bool(small)}
        rows.append(row)
    return pd.DataFrame(rows),pd.DataFrame(weights),pd.DataFrame(codes)


def historical_memberships(obs,tax):
    cross=pd.read_csv(REF/'historical_genus_tribe_crosswalk.csv',keep_default_na=False)
    allowed=cross[cross.crosswalk_status.eq('explicit_historical_genus_membership')]
    bygen=allowed.groupby('genus_1985').tribe_1985.agg(set).to_dict()
    memberships={};audit=[]
    for row in tax.itertuples():
        if row.family!='Asteraceae':continue
        genus_candidates=[]
        if row.source_species:genus_candidates.append((row.source_species.split()[0],'original_species_genus'))
        if row.source_genus:genus_candidates.append((row.source_genus,'NPASS_genus'))
        if row.genus:genus_candidates.append((row.genus,'accepted_genus'))
        for genus,basis in genus_candidates:
            tribes=bygen.get(genus,set())
            if len(tribes)==1:
                memberships[row.org_id]=(next(iter(tribes)),genus,basis);break
    out=[]
    for row in obs.to_dict('records'):
        ms=[memberships[o] for o in row['source_org_ids'].split(';') if o in memberships]
        groups={m[0] for m in ms}
        tribe=next(iter(groups)) if len(groups)==1 else ''
        out.append({**row,'historical_tribe':tribe,'historical_membership_status':
                    'partial_explicit_genus_reconstruction' if tribe else ('conflicting_historical_assignments' if groups else 'not_covered_by_crosswalk')})
        audit.append({'np_id':row['np_id'],'species':row['species'],'family':row['family'],'modern_tribe':row['tribe'],
                      'tribe_1985_reconstructed':tribe,'genera_evidence':';'.join(sorted({m[1] for m in ms})),
                      'assignment_basis':';'.join(sorted({m[2] for m in ms})),'status':out[-1]['historical_membership_status']})
    csv(pd.DataFrame(audit),'historical_taxonomy_crosswalk.csv')
    return pd.DataFrame(out)


def comparisons(obs,tax,stats,historical):
    published=pd.read_csv(REF/'published_taxon_indices.csv',keep_default_na=False)
    refs=pd.read_csv(REF/'published_species_indices.csv',keep_default_na=False)
    h=historical[historical.historical_tribe.ne('')].copy()
    h['tribe']=h.historical_tribe
    hs,_,_=aggregate(h,'tribe');csv(hs,'historical_tribe_reconstruction_statistics.csv')
    rows=[]
    for pub in published.to_dict('records'):
        rank=pub['rank'];name=pub['taxon_1985']
        if rank=='tribe':
            part=hs[hs.taxon.eq(name)]
            modern_name='Cichorieae' if name=='Lactuceae' else name
            modern=stats['tribe'][stats['tribe'].taxon.eq(modern_name)&stats['tribe'].family.eq('Asteraceae')]
            options=[('historical_genus_reconstruction_partial',part),('current_tribe_name_circumscription',modern)]
        else:options=[('current_family',stats['family'][stats['family'].taxon.eq(name)])]
        for basis,part in options:
            row={**pub,'comparison_basis':basis,'modern_taxon':modern_name if rank=='tribe' and basis=='current_tribe_name_circumscription' else name,'n_species':0,'n_compounds':0,'n_observations':0,
                 'EA_S_modern':None,'EA_O_modern':None,'difference_EA_S':None,'difference_EA_O':None,
                 'comparison_status':'no_qualified_overlap'}
            if len(part)==1:
                p=part.iloc[0];row.update(n_species=int(p.n_species),n_compounds=int(p.n_compounds),n_observations=int(p.n_observations),
                                         EA_S_modern=p.EA_S,EA_O_modern=p.EA_O,comparison_status='descriptive_comparison_changed_sampling')
                if basis=='historical_genus_reconstruction_partial':row['comparison_status']='partial_historical_circumscription_and_coverage'
            if name=='Asteraceae' and rank=='family':
                # Literal Table7 rule, kept separate from the frequency-weighted family statistic.
                if len(hs):
                    row.update(EA_S_modern=float(hs.EA_S.mean()),EA_O_modern=float(hs.EA_O.mean()),
                        n_species=int(h.species.nunique()),n_compounds=int(h.np_id.nunique()),n_observations=len(h),
                        comparison_basis='Table7_unweighted_mean_of_reconstructed_historical_tribes',
                        comparison_status='partial_historical_circumscription_and_coverage',n_tribes_in_mean=len(hs))
                else:row.update(EA_S_modern=None,EA_O_modern=None)
            if row['EA_S_modern'] is not None:
                row['difference_EA_S']=row['EA_S_modern']-pub['EA_S_1985'];row['difference_EA_O']=row['EA_O_modern']-pub['EA_O_1985']
            rows.append(row)
    names=set(tax.loc[tax.species.ne(''),'species']);aliases={}
    for r in tax[tax.species.ne('')].itertuples():
        for alias in [r.species,r.source_species,r.ncbi_species]:
            if alias:aliases.setdefault(normalized(alias),set()).add(r.species)
    unresolved=[r for r in refs.to_dict('records') if r['rank']=='species' and normalized(r['query_name']) not in aliases and not r['duplicate_of']]
    extra={}
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        for name,fam,d in pool.map(lambda r:gbif_query(r['query_name'],'Asteraceae'),unresolved):extra[name]=resolved_gbif(d)
    resolution=[]
    for pub in refs.to_dict('records'):
        cand=aliases.get(normalized(pub['query_name']),set())
        if not cand and extra.get(pub['query_name']):cand={extra[pub['query_name']]['species']}
        accepted=next(iter(cand)) if len(cand)==1 else ''
        part=stats['species'][stats['species'].species.eq(accepted)] if accepted else pd.DataFrame()
        row={'rank':'species','taxon_1985':pub['name_as_printed'],'modern_taxon':accepted,'reference_id':pub['reference_id'],
             'EA_S_1985':pub['EA_S_1985'],'EA_O_1985':pub['EA_O_1985'],'table':14,'printed_page':163,
             'comparison_basis':'accepted_species_exact_or_confirmed_synonym','normalization_note':pub['normalization_note'],
             'n_species':0,'n_compounds':0,'n_observations':0,'EA_S_modern':None,'EA_O_modern':None,
             'difference_EA_S':None,'difference_EA_O':None,'comparison_status':'no_qualified_species_overlap'}
        if pub['duplicate_of']:row['comparison_status']='duplicate_reference_row_not_counted'
        elif pub['rank']!='species':row['comparison_status']='infraspecific_mean_not_comparable_to_species_aggregate'
        elif len(cand)>1:row['comparison_status']='ambiguous_historical_name'
        elif len(part)==1:
            p=part.iloc[0];row.update(n_species=1,n_compounds=int(p.n_compounds),n_observations=int(p.n_observations),
               EA_S_modern=p.EA_S,EA_O_modern=p.EA_O,difference_EA_S=p.EA_S-pub['EA_S_1985'],difference_EA_O=p.EA_O-pub['EA_O_1985'],
               comparison_status='species_comparison_changed_compound_sampling')
        elif accepted in names:row['comparison_status']='source_present_but_no_usable_compound_species_observation'
        rows.append(row);resolution.append({**pub,'accepted_species':accepted,'resolution_status':row['comparison_status']})
    csv(pd.DataFrame(resolution),'article_species_name_resolution.csv')
    c=pd.DataFrame(rows);csv(c,'comparison_1985.csv')
    oldg=pd.read_csv(REF/'historical_genus_tribe_crosswalk.csv',keep_default_na=False)
    overlap=oldg.merge(stats['genus'],left_on=['genus_1985','family_1985'],right_on=['genus','family'],how='inner')
    overlap['comparison_status']='genus_list_overlap_only_no_genus_EA_values_tabulated_in_article'
    csv(overlap,'article_genus_overlap.csv')
    return c,hs


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    inp=ROOT/'results/automatic_mapping/results_with_plant_sources.parquet'
    before=hashlib.sha256(inp.read_bytes()).hexdigest()
    result=pd.read_parquet(inp)
    rawtax=pd.read_parquet(OUT/'modern_taxonomy.parquet')
    tax=harmonize_taxonomy(rawtax)
    csv(tax,'modern_taxonomy_harmonized.csv');tax.to_parquet(OUT/'modern_taxonomy_harmonized.parquet',index=False)
    csv(tax[tax.synonym_resolved|tax.genus_changed|tax.family_changed],'synonym_resolution_audit.csv')
    csv(tax[tax.species_status.str.contains('conflict|unconfirmed')|tax.species_consensus_conflict],'taxonomy_conflicts.csv')
    use=result.drop(columns=['species','genus','family'],errors='ignore').merge(tax,on='org_id',validate='many_to_one')
    def reasons(row):
        r=[]
        if pd.isna(row.S) or pd.isna(row.O):r.append('no_validated_S_O:'+row.mapping_status)
        if not row.species:r.append('species_not_resolved:'+row.species_status)
        if row.species_consensus_conflict:r.append('species_taxonomy_consensus_conflict')
        if str(row.if_org_coculture)=='1':r.append('co_culture_source_not_attributable_to_one_species')
        return ';'.join(r)
    use['exclusion_reasons']=[reasons(r) for r in use.itertuples()]
    excluded=use[use.exclusion_reasons.ne('')].copy();csv(excluded,'excluded_source_records.csv')
    eligible=use[use.exclusion_reasons.eq('')].copy()
    for _,g in eligible.groupby('np_id'):
        if g.S_exact.nunique()!=1 or g.O_exact.nunique()!=1:raise ValueError('Chemical index inconsistency after taxonomy join')
    observations=[]
    for (comp,species),part in eligible.groupby(['np_id','species'],sort=True):
        first=part.iloc[0]
        if part[['genus','tribe','family']].drop_duplicates().shape[0]!=1:raise ValueError('Conflicting accepted-species lineage')
        observations.append({'np_id':comp,'species':species,'genus':first.genus,'tribe':first.tribe,'family':first.family,
          'skeletal_code':first.skeletal_code,'S':first.S,'O':first.O,
          'taxonomy_source':' | '.join(sorted(set(part.taxonomy_source))),
          'taxonomy_status':'accepted_species_resolved;'+('tribe_confirmed' if first.tribe else 'tribe_unavailable'),
          'S_exact':first.S_exact,'O_exact':first.O_exact,'species_key':first.accepted_species_key,
          'source_org_ids':';'.join(sorted(set(part.org_id))),
          'source_species_names':';'.join(sorted({x for x in part.source_species if x})),
          'n_source_org_records':len(part),'n_source_records':int(part.source_record_count.sum()),
          'has_gbif_exact_identity':bool(part.accepted_species_key.str.startswith('gbif:').any()),
          'canonical_smiles':first.canonical_smiles,'original_smiles':first.original_smiles,'mapping_status':first.mapping_status})
    obs=pd.DataFrame(observations)
    if obs.duplicated(['np_id','species']).any():raise AssertionError('Duplicate biological observations')
    csv(obs,'compound_species.csv');obs.to_parquet(OUT/'compound_species.parquet',index=False)
    csv(obs[obs.n_source_org_records.gt(1)|obs.n_source_records.gt(1)],'deduplication_audit.csv')
    csv(obs[obs.tribe.eq('')],'tribe_missing_observations.csv')
    allcomp=pd.read_parquet(ROOT/'results/automatic_mapping/compound_results.parquet')
    csv(allcomp[allcomp.S.notna()&~allcomp.np_id.isin(obs.np_id)],'compounds_without_qualified_species.csv')
    stats={};weights=[];coded=[]
    for rank in ['species','genus','tribe','family']:
        s,w,c=aggregate(obs,rank);stats[rank]=s;weights.append(w);coded.append(c)
    for idx,row in stats['family'].iterrows():
        tribes=stats['tribe'][stats['tribe'].family.eq(row.family)]
        stats['family'].loc[idx,'n_tribes_available']=len(tribes)
        if len(tribes):
            stats['family'].loc[idx,'EA_S_unweighted_mean_of_tribes']=tribes.EA_S.mean()
            stats['family'].loc[idx,'EA_O_unweighted_mean_of_tribes']=tribes.EA_O.mean()
    for rank,s in stats.items():csv(s,f'{rank}_statistics.csv')
    csv(pd.concat(weights,ignore_index=True),'compound_frequency_weights.csv')
    csv(pd.concat(coded,ignore_index=True),'skeletal_distribution_by_taxon.csv')
    historical=historical_memberships(obs,tax)
    csv(historical,'compound_species_historical.csv')
    comparison,hs=comparisons(obs,tax,stats,historical)
    sensitivities=[]
    for rank in ['genus','tribe','family']:
        for minimum_species,minimum_obs in [(1,1),(3,10),(5,20)]:
            a=stats[rank];a=a[a.n_species.ge(minimum_species)&a.n_observations.ge(minimum_obs)]
            sensitivities.append({'rank':rank,'minimum_species':minimum_species,'minimum_observations':minimum_obs,
             'n_taxa':len(a),'min_taxon_EA_S':a.EA_S.min(),'max_taxon_EA_S':a.EA_S.max(),
             'median_taxon_EA_S':a.EA_S.median(),'min_taxon_EA_O':a.EA_O.min(),'max_taxon_EA_O':a.EA_O.max(),'median_taxon_EA_O':a.EA_O.median()})
    csv(pd.DataFrame(sensitivities),'small_sample_sensitivity.csv')
    sens=[]
    for setting,sub,key in [('canonical_structure_dedup',obs.drop_duplicates(['canonical_smiles','species']),'canonical_smiles'),
                            ('GBIF_exact_only',obs[obs.has_gbif_exact_identity],'np_id'),
                            ('exclude_S_ge_0_93_sensitivity_only',obs[obs.S.lt(.93)],'np_id')]:
        for rank in ['genus','tribe','family']:
            alt,_,_=aggregate(sub,rank,compound_key=key)
            base=stats[rank]
            join=alt.merge(base,on=['taxon','family'],suffixes=('_alternative','_primary'))
            for r in join.itertuples():
                sens.append({'setting':setting,'rank':rank,'taxon':r.taxon,'family':r.family,
                  'EA_S_primary':r.EA_S_primary,'EA_S_alternative':r.EA_S_alternative,'change_EA_S':r.EA_S_alternative-r.EA_S_primary,
                  'EA_O_primary':r.EA_O_primary,'EA_O_alternative':r.EA_O_alternative,'change_EA_O':r.EA_O_alternative-r.EA_O_primary,
                  'n_observations_primary':r.n_observations_primary,'n_observations_alternative':r.n_observations_alternative})
    csv(pd.DataFrame(sens),'analysis_sensitivity.csv')
    checks={'no_duplicate_compound_species':not obs.duplicated(['np_id','species']).any(),
       'all_observations_have_S_O':bool(obs[['S','O']].notna().all().all()),'all_observations_have_species':bool(obs.species.ne('').all()),
       'input_results_not_modified':before==hashlib.sha256(inp.read_bytes()).hexdigest(),
       'species_observation_counts_reconcile':int(stats['species'].n_observations.sum())==len(obs),
       'genus_observation_counts_reconcile':int(stats['genus'].n_observations.sum())==len(obs),
       'family_observation_counts_reconcile':int(stats['family'].n_observations.sum())==len(obs),
       'tribe_counts_reconcile_known_only':int(stats['tribe'].n_observations.sum())==int(obs.tribe.ne('').sum()),
       'source_rows_accounted_for':len(excluded)+int(obs.n_source_org_records.sum())==len(result)}
    if not all(checks.values()):raise AssertionError(checks)
    (OUT/'quality_checks.json').write_text(json.dumps(checks,indent=2),encoding='utf8')
    summary={'input_compounds_with_S_O':int(allcomp.S.notna().sum()),'input_source_pairs':len(result),
      'included_compounds':obs.np_id.nunique(),'included_unique_structures':obs.canonical_smiles.nunique(),
      'included_species':obs.species.nunique(),'included_genera':len(stats['genus']),'included_tribes':len(stats['tribe']),
      'included_families':len(stats['family']),'compound_species_observations':len(obs),
      'excluded_source_pairs':len(excluded),'eligible_source_pairs_before_species_dedup':len(eligible),
      'source_pairs_collapsed_by_accepted_species':len(eligible)-len(obs),
      'observations_without_tribe':int(obs.tribe.eq('').sum()),'observations_with_tribe':int(obs.tribe.ne('').sum()),
      'n_historical_tribes_reconstructed':len(hs),
      'published_species_comparisons':int(comparison.comparison_status.eq('species_comparison_changed_compound_sampling').sum()),
      'genus_list_overlap':len(pd.read_csv(OUT/'article_genus_overlap.csv')),
      'S_O_recalculated':False,'input_sha256':before}
    (OUT/'analysis_config.json').write_text(json.dumps(CONFIG,ensure_ascii=False,indent=2),encoding='utf8')
    (OUT/'analysis_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf8')
    print(json.dumps(summary,ensure_ascii=False,indent=2),flush=True)


if __name__=='__main__':main()
