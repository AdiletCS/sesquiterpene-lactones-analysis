"""Current source taxonomy, explicit NCBI tribes, strict GBIF name resolution.

No chemical indices are calculated or altered. Every remote response is cached.
"""
import concurrent.futures
import hashlib
import json
import re
import ssl
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime,timezone
from pathlib import Path
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
CACHE=ROOT/'data/taxonomy/final'
OUT=ROOT/'results/final_analysis'
NCBI='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
GBIF='https://api.gbif.org/v2/species/match'
BAD=re.compile(r'\b(sp|spp|cf|aff|nr)\.?($|\s)|\bhybrid\b|[×]|\s[xX]\s',re.I)


def normalized(name):return re.sub(r'\s+',' ',str(name).replace('‐','-').replace('–','-').strip()).lower()


def source_species_name(row):
    """NPASS can store a binomial in org_name while species is blank."""
    if row['species']:return row['species']
    name=row['org_name']
    if row['org_tax_level']=='Species' and re.fullmatch(r'[A-Z][a-z-]+ [a-z-]+',name) and not BAD.search(name):
        return name
    return ''


def get_cached(url,folder,suffix):
    folder.mkdir(parents=True,exist_ok=True)
    f=folder/(hashlib.sha256(url.encode()).hexdigest()+suffix)
    if f.exists():return f.read_bytes()
    last=None
    for attempt in range(4):
        try:
            req=urllib.request.Request(url,headers={'User-Agent':'sesquiterpene-analysis scientific-taxonomy-audit/1.0'})
            with urllib.request.urlopen(req,context=ssl.create_default_context(),timeout=45) as r:b=r.read()
            if suffix=='.json':json.loads(b)
            elif suffix=='.xml':ET.fromstring(b)
            f.write_bytes(b)
            f.with_suffix(f.suffix+'.meta.json').write_text(json.dumps({'url':url,'retrieved_utc':datetime.now(timezone.utc).isoformat()},indent=2),encoding='utf8')
            return b
        except Exception as e:last=e;time.sleep(.5+attempt)
    raise last


def fetch_ncbi(ids):
    records={};ids=sorted(set(x for x in ids if str(x).isdigit()),key=int)
    for start in range(0,len(ids),75):
        batch=ids[start:start+75]
        url=NCBI+'?'+urllib.parse.urlencode({'db':'taxonomy','id':','.join(batch),'retmode':'xml','tool':'sesquiterpene_taxonomy_audit'})
        root=ET.fromstring(get_cached(url,CACHE/'ncbi','.xml'))
        for t in root.findall('./Taxon'):
            tid=t.findtext('TaxId');name=t.findtext('ScientificName');rank=t.findtext('Rank')
            lineage=[{'taxid':x.findtext('TaxId'),'name':x.findtext('ScientificName'),'rank':x.findtext('Rank')} for x in t.findall('./LineageEx/Taxon')]
            lineage.append({'taxid':tid,'name':name,'rank':rank})
            names=[x.text for x in t.findall('./OtherNames/*') if x.text]
            records[tid]={'taxid':tid,'name':name,'rank':rank,'lineage':lineage,'other_names':names,
                          'source':'https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id='+tid}
            for alias in t.findall('./AkaTaxIds/TaxId'):records[alias.text]=records[tid]
        print(f'NCBI current lineages {min(start+75,len(ids))}/{len(ids)}',flush=True)
        time.sleep(.35)
    return records


def byrank(record,rank):
    if not record:return None
    return next((x for x in reversed(record['lineage']) if x['rank']==rank),None)


def gbif_query(name,family=''):
    params={'scientificName':name,'kingdom':'Plantae'}
    if family:params['family']=family
    url=GBIF+'?'+urllib.parse.urlencode(params)
    try:
        d=json.loads(get_cached(url,CACHE/'gbif','.json'));d['_source_url']=url
        return name,family,d
    except Exception as e:return name,family,{'_error':str(e),'_source_url':url}


def resolved_gbif(d):
    if d.get('diagnostics',{}).get('matchType')!='EXACT':return None
    usage=d.get('acceptedUsage',d.get('usage',{}))
    classification={x['rank']:x for x in d.get('classification',[])}
    if usage.get('rank')!='SPECIES' or classification.get('KINGDOM',{}).get('name')!='Plantae':return None
    name=usage.get('canonicalName','')
    if not name or BAD.search(name) or len(name.split())!=2:return None
    if not usage.get('key'):return None
    return {'species':name,'key':str(usage['key']),
            'genus':classification.get('GENUS',{}).get('name',name.split()[0]),
            'family':classification.get('FAMILY',{}).get('name',''),
            'tribe':classification.get('TRIBE',{}).get('name',''),
            'synonym':bool(d.get('synonym')),'source':d['_source_url']}


def complete_genus_tribes(final,ncbi):
    """Use explicit current-genus lineages, including recorded genus synonyms."""
    index={}
    for record in ncbi.values():
        ge=byrank(record,'genus');tr=byrank(record,'tribe')
        if not ge or not tr:continue
        index.setdefault(normalized(ge['name']),[]).append((tr['name'],record['source'],'explicit_ncbi_accepted_genus'))
        if record['rank']=='genus':
            for name in record['other_names']:
                if re.fullmatch('[A-Z][a-z-]+',name):
                    index.setdefault(normalized(name),[]).append((tr['name'],record['source'],'explicit_ncbi_genus_synonym'))
    missing=sorted(set(final.loc[final.tribe_status.eq('accepted_genus_changed_requires_lineage'),'genus']))
    supplementary={}
    for genus in missing:
        if normalized(genus) in index:continue
        url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?'+urllib.parse.urlencode({
            'db':'taxonomy','term':f'"{genus}"[Scientific Name] AND genus[Rank]','retmode':'json'})
        try:
            result=json.loads(get_cached(url,CACHE/'ncbi_search','.json'))
            ids=result.get('esearchresult',{}).get('idlist',[])
            if len(ids)!=1:continue
            records=fetch_ncbi(ids);supplementary.update(records)
            for r in records.values():
                aliases={normalized(r['name'])}|{normalized(x) for x in r['other_names']}
                tr=byrank(r,'tribe')
                if r['rank']=='genus' and normalized(genus) in aliases and tr:
                    index.setdefault(normalized(genus),[]).append((tr['name'],r['source'],'explicit_ncbi_genus_lookup'))
        except Exception as e:print('Genus lineage unresolved:',genus,str(e),flush=True)
    (CACHE/'accepted_genus_supplement.json').write_text(json.dumps(supplementary,ensure_ascii=False,indent=2),encoding='utf8')
    for i,row in final[final.tribe_status.eq('accepted_genus_changed_requires_lineage')].iterrows():
        matches=index.get(normalized(row.genus),[])
        tribes={x[0] for x in matches}
        if len(tribes)==1:
            tribe,source,status=matches[0]
            final.loc[i,'tribe']=tribe;final.loc[i,'tribe_status']=status
            final.loc[i,'taxonomy_source']=row.taxonomy_source+'; '+source
            final.loc[i,'taxonomy_status']='species_resolved;'+status
    return final


def complete_species_identity_tribes(final,ncbi,gbif_records):
    """A confirmed species synonym retains its explicit species-level lineage."""
    byname={}
    for item in gbif_records:
        accepted=resolved_gbif(item['response'])
        if accepted:byname.setdefault(item['query_name'],[]).append(accepted)
    for i,row in final[final.tribe_status.eq('accepted_genus_changed_requires_lineage')].iterrows():
        record=ncbi.get(row.source_org_taxid)
        tr=byrank(record,'tribe');sp=byrank(record,'species')
        keys={'gbif:'+r['key'] for r in byname.get(row.ncbi_species,[])}
        if tr and sp and sp['name']==row.ncbi_species and row.accepted_species_key in keys:
            final.loc[i,'tribe']=tr['name']
            final.loc[i,'tribe_status']='explicit_ncbi_species_identity_verified'
            final.loc[i,'taxonomy_status']='species_resolved;explicit_ncbi_species_identity_verified'
    # Explicit, independently checked genus-level placement for the one
    # named Asteraceae genus without an NCBI tribe rank. Not suffix inference.
    curated=[{'genus':'Chuquiraga','family':'Asteraceae','tribe':'Barnadesieae',
              'source':'https://npgsweb.ars-grin.gov/gringlobal/taxon/taxonomygenus?id=2589',
              'status':'explicit_USDA_GRIN_genus_classification'},
             {'genus':'Cota','family':'Asteraceae','tribe':'Anthemideae',
              'source':'https://npgsweb.ars-grin.gov/gringlobal/taxon/taxonomygenus?id=29050',
              'status':'explicit_USDA_GRIN_genus_classification'},
             {'genus':'Crystallopollen','family':'Asteraceae','tribe':'Vernonieae',
              'source':'https://www.abcjournal.org/index.php/abc/article/view/343',
              'status':'explicit_2022_taxonomic_revision'}]
    pd.DataFrame(curated).to_csv(CACHE/'curated_tribe_sources.csv',index=False,encoding='utf-8-sig')
    for item in curated:
        mask=final.genus.eq(item['genus'])&final.family.eq(item['family'])&final.tribe.eq('')
        final.loc[mask,'tribe']=item['tribe'];final.loc[mask,'tribe_status']=item['status']
        final.loc[mask,'taxonomy_source']=final.loc[mask,'taxonomy_source']+'; '+item['source']
        final.loc[mask&final.species.ne(''),'taxonomy_status']='species_resolved;'+item['status']
    return final


def refresh_curated_taxonomy():
    """Reapply documented supplements without repeating remote resolution."""
    final=pd.read_parquet(OUT/'modern_taxonomy.parquet').fillna('')
    ncbi=json.loads((CACHE/'ncbi_parsed.json').read_text(encoding='utf8'))
    gbif=json.loads((CACHE/'gbif_parsed.json').read_text(encoding='utf8'))
    final=complete_species_identity_tribes(final,ncbi,gbif)
    final.to_csv(OUT/'modern_taxonomy.csv',index=False,encoding='utf-8-sig')
    final.to_parquet(OUT/'modern_taxonomy.parquet',index=False)
    summary=json.loads((OUT/'taxonomy_summary.json').read_text(encoding='utf8'))
    summary['tribe_status']=final.tribe_status.value_counts().to_dict()
    (OUT/'taxonomy_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf8')
    for url in pd.read_csv(CACHE/'curated_tribe_sources.csv').source:
        try:get_cached(url,CACHE/'curated_pages','.html')
        except Exception as e:print('Supplement page cache failed:',url,str(e))


def main():
    CACHE.mkdir(parents=True,exist_ok=True);OUT.mkdir(parents=True,exist_ok=True)
    result=pd.read_parquet(ROOT/'results/automatic_mapping/results_with_plant_sources.parquet')
    source=pd.read_parquet(ROOT/'results/npass_preparation/plant_compound_sources.parquet')
    source=source[source.org_id.isin(result.org_id)].drop_duplicates('org_id').fillna('')
    ids=set()
    for col in ['org_tax_id','species_tax_id','genus_tax_id']:ids.update(source[col])
    ncbi=fetch_ncbi(ids)
    (CACHE/'ncbi_parsed.json').write_text(json.dumps(ncbi,ensure_ascii=False,indent=2),encoding='utf8')
    queries=set();pre=[]
    for row in source.to_dict('records'):
        n=ncbi.get(row['org_tax_id']) or ncbi.get(row['species_tax_id']) or ncbi.get(row['genus_tax_id'])
        species=byrank(n,'species');genus=byrank(n,'genus');family=byrank(n,'family');tribe=byrank(n,'tribe')
        raw=source_species_name(row);candidate=species['name'] if species else ''
        fam=family['name'] if family else row['family']
        eligible_source=(row['org_tax_level'] not in ['Genus','Family','Order','Class','Phylum','n.a.','Species Co-culture']
                         and not BAD.search(row['org_name']))
        if eligible_source:
            for name in [raw,candidate]:
                if name and not BAD.search(name) and len(name.split())==2:queries.add((name,fam))
        pre.append((row,n,species,genus,family,tribe,eligible_source))
    gbif={}
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        futures={pool.submit(gbif_query,name,family):(name,family) for name,family in sorted(queries)}
        for i,future in enumerate(concurrent.futures.as_completed(futures),1):
            name,family,d=future.result();gbif[(name,family)]=d
            if i%100==0 or i==len(futures):print(f'GBIF exact-name checks {i}/{len(futures)}',flush=True)
    gbif_records=[{'query_name':name,'query_family':family,'response':d} for (name,family),d in gbif.items()]
    (CACHE/'gbif_parsed.json').write_text(json.dumps(gbif_records,ensure_ascii=False,indent=2),encoding='utf8')
    rows=[]
    for row,n,sp,ge,fa,tr,eligible in pre:
        raw=source_species_name(row);cur=sp['name'] if sp else '';fam=fa['name'] if fa else row['family']
        gd=gbif.get((cur,fam),{});rd=gbif.get((raw,fam),{})
        g=resolved_gbif(gd);r=resolved_gbif(rd)
        out={'org_id':row['org_id'],'source_org_name':row['org_name'],'source_rank':row['org_tax_level'],
             'source_species':raw,'source_species_field':row['species'],
             'source_name_basis':'species_field' if row['species'] else ('binomial_org_name' if raw else 'unavailable'),
             'source_genus':row['genus'],'source_family':row['family'],
             'source_org_taxid':row['org_tax_id'],'ncbi_species':cur,'ncbi_species_taxid':sp['taxid'] if sp else '',
             'ncbi_genus':ge['name'] if ge else '', 'ncbi_genus_taxid':ge['taxid'] if ge else '',
             'species':'','genus':ge['name'] if ge else row['genus'],'family':fam,'tribe':'',
             'accepted_species_key':'','species_status':'unresolved','tribe_status':'no_explicit_tribe',
             'taxonomy_source':n['source'] if n else '', 'taxonomy_status':'unresolved',
             'gbif_match_type_current':gd.get('diagnostics',{}).get('matchType','not_queried'),
             'gbif_match_type_original':rd.get('diagnostics',{}).get('matchType','not_queried'),
             'synonym_resolved':False,'genus_changed':False,'family_changed':False,
             'if_org_coculture':row['if_org_coculture'],'if_org_engineered':row['if_org_engineered'],
             'if_org_symbiont':row['if_org_symbiont']}
        if tr:out.update(tribe=tr['name'],tribe_status='explicit_ncbi_lineage')
        if not eligible:
            out['species_status']='source_not_identified_to_species'
        elif g and r and g['key']!=r['key']:
            out['species_status']='conflicting_name_and_taxid'
        elif g or r:
            accepted=g or r
            # If name/taxid diverge and only the NCBI-current name resolves,
            # require a recorded synonym or an exact unaltered source name.
            aliases={normalized(x) for x in (n or {}).get('other_names',[])}
            identity_ok=(not raw or normalized(raw)==normalized(cur) or r is not None or normalized(raw) in aliases)
            if not identity_ok:out['species_status']='name_taxid_identity_unconfirmed'
            else:
                out.update(species=accepted['species'],genus=accepted['genus'],family=accepted['family'] or fam,
                           accepted_species_key='gbif:'+accepted['key'],species_status='gbif_exact_accepted' if not accepted['synonym'] else 'gbif_confirmed_synonym',
                           taxonomy_source=out['taxonomy_source']+'; '+accepted['source'])
                out['synonym_resolved']=bool(accepted['synonym'] or raw and normalized(raw)!=normalized(out['species']))
                if accepted['tribe']:
                    if out['tribe'] and accepted['tribe']!=out['tribe']:
                        out.update(tribe='',tribe_status='conflicting_tribe_sources')
                    else:out.update(tribe=accepted['tribe'],tribe_status='explicit_gbif_classification')
                if ge and out['genus']!=ge['name'] and not accepted['tribe']:
                    out.update(tribe='',tribe_status='accepted_genus_changed_requires_lineage')
        elif sp and cur and not BAD.search(cur) and len(cur.split())==2:
            aliases={normalized(x) for x in (n or {}).get('other_names',[])}
            if not raw or normalized(raw)==normalized(cur) or normalized(raw) in aliases:
                out.update(species=cur,accepted_species_key='ncbi:'+sp['taxid'],species_status='ncbi_current_species_gbif_unresolved')
                out['synonym_resolved']=bool(raw and normalized(raw)!=normalized(cur))
            else:out['species_status']='name_taxid_identity_unconfirmed'
        if out['species']:
            out['genus_changed']=out['genus']!=row['genus'];out['family_changed']=out['family']!=row['family']
            out['taxonomy_status']='species_resolved;'+out['tribe_status']
        else:out['taxonomy_status']=out['species_status']+';'+out['tribe_status']
        rows.append(out)
    final=complete_genus_tribes(pd.DataFrame(rows),ncbi)
    final=complete_species_identity_tribes(final,ncbi,gbif_records)
    final.to_csv(OUT/'modern_taxonomy.csv',index=False,encoding='utf-8-sig')
    final.to_parquet(OUT/'modern_taxonomy.parquet',index=False)
    summary={'n_source_organisms':len(final),'species_status':final.species_status.value_counts().to_dict(),
             'tribe_status':final.tribe_status.value_counts().to_dict(),'n_species_names':final.loc[final.species.ne(''),'species'].nunique(),
             'n_confirmed_synonym_records':int(final.synonym_resolved.sum()),'n_gbif_queries':len(gbif),
             'retrieved_utc':datetime.now(timezone.utc).isoformat()}
    (OUT/'taxonomy_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf8')
    print(json.dumps(summary,ensure_ascii=False,indent=2),flush=True)


if __name__=='__main__':main()
