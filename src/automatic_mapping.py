"""Enumerated template-constrained precursor mapping, with no target atom-map input.

No MCS, no minimization of S, and no expected values are used in mapping.
All embeddings that meet the declared skeleton and chemical anchors survive.
Numbered template roles are hypotheses of homology, not experimental tracing.
Two templates with insufficiently justified rearrangement roles are withheld.
"""
import copy
import json
from pathlib import Path
from rdkit import Chem
from .skeleton_templates import carbon_query, edge
from .structure_screen import carbon_components, carbon_mol, oxygen_bridges, carbonyls, geometry, extract_core
from .indices import calculate, MethodologyUnresolved

ROOT=Path(__file__).resolve().parents[1]
DEFERRED={'1.1.4':'ring-contraction carbon roles were topological, not independently established P homology',
          '1.2.1.1':'spiro rearrangement carbon roles lack an independently established precursor correspondence'}


def load_registry():
    raw=json.loads((ROOT/'data/reference/skeletal_templates.json').read_text(encoding='utf8'))['templates']
    registry=[]
    p_edges={edge(i,i+1) for i in range(1,10)}|{edge(1,10),edge(10,14),edge(4,15),edge(7,11),edge(11,12),edge(11,13)}
    for t in raw:
        t=copy.deepcopy(t)
        if not t['active'] or t['code']=='1.10':continue
        graph={edge(*e) for e in t['carbon_edges']}
        t['P_roles_supported']=t['code'] not in DEFERRED
        t['support_note']=DEFERRED.get(t['code'],'P-numbered carbon graph traced through the declared skeleton transformation; conditional structural homology')
        t['P_graph_breaks']=[list(e) for e in sorted(p_edges-graph)]
        t['P_graph_formations']=[list(e) for e in sorted(graph-p_edges)]
        t['missing_P_positions']=sorted(set(range(1,16))-{v for e in graph for v in e})
        registry.append(t)
    return registry


def unlabelled_molecule(smiles):
    m=Chem.MolFromSmiles(smiles)
    if m is None:raise ValueError('Invalid input SMILES')
    for a in m.GetAtoms():a.SetAtomMapNum(0)
    # No atom number supplied by a target SMILES can enter a mapping decision.
    return m


def carbon_role_smiles(mol,mapping):
    result=Chem.Mol(mol)
    inverse={idx:pos for pos,idx in mapping.items()}
    for atom in result.GetAtoms():atom.SetAtomMapNum(inverse.get(atom.GetIdx(),1000+atom.GetIdx()))
    return Chem.MolToSmiles(result,isomericSmiles=True,canonical=False)


class AutomaticMapper:
    def __init__(self):
        self.registry=load_registry()
        ref=json.loads((ROOT/'data/reference/table1_structures.json').read_text(encoding='utf8'))
        self.precursor_smiles=ref['precursor']['smiles']

    def enumerate(self,smiles,skeletal_code=None,allow_nor_oxygen_replacement=False):
        mol=unlabelled_molecule(smiles)
        bridges,oxo=oxygen_bridges(mol),carbonyls(mol)
        candidates=[];rejections=[];limit=False
        for group in carbon_components(mol):
            if len(group) not in (14,15):continue
            cm,order=carbon_mol(mol,group)
            for original in self.registry:
                if skeletal_code and original['code']!=skeletal_code:continue
                variants=[]
                if len(group)==original['carbon_count']:variants=[(original,None)]
                # Generic single-carbon replacement by an oxidative cyclic O
                # bridge, NOT a stored mapping for the Table-1 target 1252.
                elif allow_nor_oxygen_replacement and len(group)==14 and original['carbon_count']==15:
                    for lost in range(1,11):
                        neighbors=sorted(next(v for v in e if v!=lost) for e in original['carbon_edges'] if lost in e)
                        if len(neighbors)!=2:continue
                        t=copy.deepcopy(original)
                        t['carbon_edges']=[e for e in t['carbon_edges'] if lost not in e]
                        t['carbon_count']=14
                        t['missing_P_positions']=[lost]
                        variants.append((t,(lost,neighbors)))
                for t,nor in variants:
                    if cm.GetNumBonds()!=len(t['carbon_edges']):continue
                    q,labels=carbon_query(t)
                    matches=cm.GetSubstructMatches(q,uniquify=False,maxMatches=4096)
                    limit|=len(matches)>=4096
                    for match in matches:
                        mapping={pos:order[idx] for pos,idx in zip(labels,match)}
                        if not any(all(tuple(sorted((mapping[a],mapping[b]))) in bridges for a,b in alt)
                                   for alt in t['bridge_alternatives']):continue
                        if t['carbonyl_position'] and mapping[t['carbonyl_position']] not in oxo:continue
                        if nor:
                            a,b=nor[1]
                            if tuple(sorted((mapping[a],mapping[b]))) not in bridges:continue
                            if mapping[a] not in oxo and mapping[b] not in oxo:continue
                        unknown=[];mismatch=False;defining_doubles=0
                        for key,wanted in t['geometry'].items():
                            a,b=map(int,key.split('-'));r,s=(2,9) if (a,b)==(1,10) else (3,6)
                            actual_bond=mol.GetBondBetweenAtoms(mapping[a],mapping[b])
                            defining_doubles+=int(actual_bond is not None and actual_bond.GetBondTypeAsDouble()==2)
                            val=geometry(mol,mapping[a],mapping[b],mapping[r],mapping[s])
                            if val is None:unknown.append(key)
                            elif val!=wanted:mismatch=True
                        if mismatch:continue
                        candidates.append({'skeletal_code':t['code'],'mapping':mapping,'core':sorted(group),
                            'unknown_template_geometry':unknown,'support':t['P_roles_supported'],
                            'n_defining_double_bonds':defining_doubles,
                            'support_note':t['support_note'],
                            'variant':'nor_oxygen_replacement' if nor else 'exact_skeleton',
                            'missing_positions':sorted(set(range(1,16))-set(mapping))})
        germ=[c for c in candidates if c['skeletal_code'] in {'1','1.3','1.4','1.6'}]
        if germ:
            best=max((c['n_defining_double_bonds'],-len(c['unknown_template_geometry'])) for c in germ)
            filtered=[]
            for c in candidates:
                if c in germ and (c['n_defining_double_bonds'],-len(c['unknown_template_geometry']))<best:
                    rejections.append('less_specific_reversed_germacrane_embedding')
                else:filtered.append(c)
            candidates=filtered
        unique={}
        for c in candidates:
            key=(c['skeletal_code'],tuple(sorted(c['mapping'].items())))
            unique.setdefault(key,c)
        return mol,list(unique.values()),{'match_limit_reached':limit,'embedding_rejections':rejections}

    def evaluate(self,smiles,skeletal_code=None,allow_nor_oxygen_replacement=False):
        mol,mappings,enumeration=self.enumerate(smiles,skeletal_code,allow_nor_oxygen_replacement)
        result={'mapping_status':'unsupported_structure','S':None,'O':None,'S_exact':'','O_exact':'',
                'n_mappings':len(mappings),'n_distinct_results':0,'notes':'','mappings':[],
                'core_smiles':'','enumeration':enumeration}
        if enumeration['match_limit_reached']:
            result['mapping_status']='ambiguous_mapping';result['notes']='Enumeration limit reached; no values released';return result
        if not mappings:result['notes']='No chemically anchored embedding of the declared skeleton';return result
        values=set();missing_stereo=False;unsupported=False
        for candidate in mappings:
            entry=copy.deepcopy(candidate)
            entry['mapping']={str(pos):idx+1 for pos,idx in candidate['mapping'].items()}
            entry['core_original_indices']=[i+1 for i in candidate['core']]
            entry.pop('core')
            mapped=carbon_role_smiles(mol,candidate['mapping'])
            entry['automatically_mapped_smiles']=mapped
            if not candidate['support']:
                entry['status']='unsupported_homology';unsupported=True
            else:
                try:
                    audit=calculate(self.precursor_smiles,mapped,geometry_policy='homologous_carbon',on_unknown_geometry='record')
                    entry['calculation']=audit
                    if audit['S'] is None or candidate['unknown_template_geometry']:
                        entry['status']='insufficient_stereochemistry';missing_stereo=True
                    else:
                        entry['status']='computed'
                        values.add((audit['S']['fraction'],audit['O']['fraction']))
                except MethodologyUnresolved as e:
                    entry['status']='insufficient_stereochemistry';entry['error']=str(e);missing_stereo=True
            result['mappings'].append(entry)
        result['n_distinct_results']=len(values)
        cores={tuple(c['core']) for c in mappings}
        if len(cores)==1:
            smi,indices,cuts,status=extract_core(mol,set(next(iter(cores))))
            result.update(core_smiles=smi,core_atom_indices=indices,core_cut_bonds=cuts)
            if status!='ok':unsupported=True
        else:
            result['mapping_status']='ambiguous_mapping';result['notes']='Different carbon-core atom sets';return result
        if unsupported:
            result['notes']='Template gives topology but independently supported precursor homology is missing'
        elif missing_stereo:
            result['mapping_status']='insufficient_stereochemistry';result['notes']='At least one admissible mapping lacks required E/Z information'
        elif len(values)!=1:
            result['mapping_status']='ambiguous_mapping';result['notes']='Admissible mappings produce different S/O'
        else:
            from fractions import Fraction
            s,o=next(iter(values))
            result.update(mapping_status='unique_mapping' if len(mappings)==1 else 'multiple_equivalent_mappings',
                          S=float(Fraction(s)),O=float(Fraction(o)),S_exact=s,O_exact=o,
                          notes='Conditional on the declared numbered skeleton template; all admissible embeddings agree')
        return result
