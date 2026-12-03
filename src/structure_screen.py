"""Structural screening only. Does not import or calculate S/O."""
import json
from collections import Counter
from pathlib import Path
from rdkit import Chem
from .skeleton_templates import carbon_query

ROOT=Path(__file__).resolve().parents[1]


def carbon_components(mol):
    remaining={a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum()==6}
    groups=[]
    while remaining:
        todo=[min(remaining)];group=set()
        while todo:
            i=todo.pop()
            if i in group:continue
            group.add(i)
            todo.extend(a.GetIdx() for a in mol.GetAtomWithIdx(i).GetNeighbors()
                        if a.GetAtomicNum()==6 and a.GetIdx() not in group)
        remaining-=group;groups.append(group)
    return groups


def carbon_mol(mol,indices):
    rw=Chem.RWMol();order=sorted(indices);by={a:i for i,a in enumerate(order)}
    for i in order:rw.AddAtom(Chem.Atom('C'))
    for b in mol.GetBonds():
        a,z=b.GetBeginAtomIdx(),b.GetEndAtomIdx()
        if a in by and z in by:rw.AddBond(by[a],by[z],Chem.BondType.SINGLE)
    result=rw.GetMol();Chem.SanitizeMol(result)
    return result,order


def oxygen_bridges(mol):
    bridges={}
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum()!=8 or not atom.IsInRing():continue
        neighbors=[a.GetIdx() for a in atom.GetNeighbors() if a.GetAtomicNum()==6]
        if len(neighbors)==2:bridges.setdefault(tuple(sorted(neighbors)),[]).append(atom.GetIdx())
    return bridges


def carbonyls(mol):
    return {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum()==6
            and any(b.GetBondTypeAsDouble()==2 and b.GetOtherAtom(a).GetAtomicNum()==8 for b in a.GetBonds())}


def geometry(mol,a,b,refa,refb,allow_implicit_small_ring=False):
    """E/Z relative to homologous carbon substituents, not changing CIP ranks."""
    bond=mol.GetBondBetweenAtoms(a,b)
    if not bond or bond.GetBondTypeAsDouble()!=2:return None
    value={Chem.BondStereo.STEREOE:'E',Chem.BondStereo.STEREOZ:'Z'}.get(bond.GetStereo())
    if value is None:
        if not allow_implicit_small_ring or bond.GetStereo()==Chem.BondStereo.STEREOANY:return None
        # Standard five-/six-membered endocyclic alkenes have cis ring
        # neighbours even though RDKit omits an independent E/Z stereo tag.
        # Report orientation of homologous references, which may be opposite
        # to the two ring neighbours. Never infer a macrocycle configuration.
        inferred=set()
        for ring in mol.GetRingInfo().AtomRings():
            if not 5<=len(ring)<=6 or a not in ring or b not in ring:continue
            aset={x.GetIdx() for x in mol.GetAtomWithIdx(a).GetNeighbors() if x.GetIdx() in ring and x.GetIdx()!=b}
            bset={x.GetIdx() for x in mol.GetAtomWithIdx(b).GetNeighbors() if x.GetIdx() in ring and x.GetIdx()!=a}
            if len(aset)!=1 or len(bset)!=1:continue
            if not mol.GetBondBetweenAtoms(a,refa) or not mol.GetBondBetweenAtoms(b,refb):continue
            inferred.add('Z' if (refa in aset)==(refb in bset) else 'E')
        return next(iter(inferred)) if len(inferred)==1 else None
    stereo=list(bond.GetStereoAtoms())
    if len(stereo)!=2:return None
    if bond.GetBeginAtomIdx()!=a:stereo.reverse()
    if not mol.GetBondBetweenAtoms(a,refa) or not mol.GetBondBetweenAtoms(b,refb):return None
    if (stereo[0]!=refa) != (stereo[1]!=refb):value={'E':'Z','Z':'E'}[value]
    return value


def extract_core(mol,carbons):
    keep=set(carbons);todo=list(keep)
    while todo:
        i=todo.pop()
        for atom in mol.GetAtomWithIdx(i).GetNeighbors():
            if atom.GetAtomicNum() not in (1,6) and atom.GetIdx() not in keep:
                keep.add(atom.GetIdx());todo.append(atom.GetIdx())
    cuts=[]
    for b in mol.GetBonds():
        a,z=b.GetBeginAtomIdx(),b.GetEndAtomIdx()
        if (a in keep)!=(z in keep):cuts.append([a+1,z+1,str(b.GetBondType())])
    smiles=Chem.MolFragmentToSmiles(mol,atomsToUse=sorted(keep),isomericSmiles=True)
    core=Chem.MolFromSmiles(smiles)
    if core is None:return '',sorted(i+1 for i in keep),cuts,'failed_sanitization'
    return Chem.MolToSmiles(core,isomericSmiles=True),sorted(i+1 for i in keep),cuts,'ok'


class Classifier:
    def __init__(self):
        data=json.loads((ROOT/'data/reference/skeletal_templates.json').read_text(encoding='utf8'))
        self.templates=[]
        for t in data['templates']:
            q,labels=carbon_query(t);self.templates.append((t,q,labels))

    def classify(self,mol):
        groups=carbon_components(mol);bridges=oxygen_bridges(mol);oxo=carbonyls(mol)
        rings=mol.GetRingInfo().AtomRings()
        lactones=[]
        for pair,os in bridges.items():
            for o in os:
                for c in pair:
                    if c in oxo and any(c in r and o in r and 5<=len(r)<=7 for r in rings):
                        lactones.append((c,o))
        reasons=[];screened=[]
        for group in groups:
            if len(group)>=10 and any(c in group for c,o in lactones):
                reasons.append('cyclic_ester_5_to_7_and_carbon_component_ge10');screened.append(group)
            elif len(group) in (14,15) and any(set(pair)<=group and any(o in r and len(r)==5 for o in os for r in rings)
                                                  for pair,os in bridges.items()):
                reasons.append('C14_C15_cyclic_ether_or_furanoid_relative');screened.append(group)
        base={'is_candidate':bool(screened),'candidate_reason':';'.join(sorted(set(reasons))),
              'skeletal_code':'','classification_status':'not_candidate','classification_confidence':'none',
              'possible_skeletal_codes':'','core_smiles':'','core_atom_indices':'[]',
              'core_cut_bonds':'[]','core_extraction_status':'not_attempted','matching_details':'[]',
              'carbon_component_sizes':','.join(map(str,sorted(map(len,groups))))}
        if not screened:return base
        hits=[];deferred=[];truncated=False
        for group in screened:
            if len(group) not in (14,15):continue
            cm,order=carbon_mol(mol,group)
            edges=cm.GetNumBonds()
            for t,q,labels in self.templates:
                if len(group)!=t['carbon_count'] or edges!=len(t['carbon_edges']):continue
                matches=cm.GetSubstructMatches(q,uniquify=False,maxMatches=512)
                if len(matches)>=512:truncated=True
                for match in matches:
                    mapping={label:order[j] for label,j in zip(labels,match)}
                    # Equal vertex and edge counts make this an induced full-component match.
                    ok=any(all(tuple(sorted((mapping[a],mapping[b]))) in bridges for a,b in alt)
                           for alt in t['bridge_alternatives'])
                    if not ok:continue
                    if t['carbonyl_position'] and mapping[t['carbonyl_position']] not in oxo:continue
                    unknown=[];mismatch=False
                    for bond,required in t['geometry'].items():
                        a,b=map(int,bond.split('-'))
                        ra,rb=(2,9) if (a,b)==(1,10) else (3,6)
                        value=geometry(mol,mapping[a],mapping[b],mapping[ra],mapping[rb])
                        if value is None:unknown.append(bond)
                        elif value!=required:mismatch=True
                    if mismatch:continue
                    hit={'code':t['code'],'core_carbon_indices':sorted(i+1 for i in group),
                         'template_to_original_atom':{str(k):v+1 for k,v in mapping.items()},
                         'unknown_geometry':unknown,'active':t['active']}
                    (hits if t['active'] else deferred).append(hit)
        # An orientation matching both defining double bonds is stronger than
        # the reversed embedding that calls those same known bonds 'missing'.
        germ=[h for h in hits if h['code'] in {'1','1.3','1.4','1.6'}]
        if germ:
            best=min(len(h['unknown_geometry']) for h in germ)
            hits=[h for h in hits if h['code'] not in {'1','1.3','1.4','1.6'} or len(h['unknown_geometry'])==best]
        unique={}
        for h in hits:unique.setdefault((h['code'],tuple(h['core_carbon_indices'])),h)
        hits=list(unique.values());codes=sorted({h['code'] for h in hits})
        core_sets={tuple(h['core_carbon_indices']) for h in hits}
        base['is_candidate']=True
        if truncated:status='ambiguous_match_limit'
        elif len(core_sets)>1:status='ambiguous_multiple_cores'
        elif len(codes)>1:status='ambiguous_geometry' if set(codes)<={'1','1.3','1.4','1.6'} else 'ambiguous_skeletal_code'
        elif len(codes)==1 and any(h['unknown_geometry'] for h in hits):status='ambiguous_geometry'
        elif len(codes)==1:
            status='classified';base['skeletal_code']=codes[0];base['classification_confidence']='topology_supported'
        elif deferred:
            status='requires_figure_review';codes=sorted({h['code'] for h in deferred})
        else:status='unmatched_candidate'
        base['classification_status']=status
        base['possible_skeletal_codes']=';'.join(codes)
        base['matching_details']=json.dumps(hits or deferred,separators=(',',':'))
        chosen=None
        if len(core_sets)==1:chosen={i-1 for i in next(iter(core_sets))}
        elif not hits and len(screened)==1:chosen=screened[0]
        if chosen is not None:
            smi,indices,cuts,ok=extract_core(mol,chosen)
            base.update(core_smiles=smi,core_atom_indices=json.dumps(indices),core_cut_bonds=json.dumps(cuts),
                        core_extraction_status=('matched_core' if hits else 'putative_carbon_component') if ok=='ok' else ok)
            if ok!='ok':base.update(classification_status='ambiguous_core_extraction',skeletal_code='',classification_confidence='none')
        if len(screened)>1 and not hits:base['core_extraction_status']='multiple_putative_components'
        return base
