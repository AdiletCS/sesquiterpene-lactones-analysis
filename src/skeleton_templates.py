"""Conservative carbon topology queries digitized from Fig.1--5 (1985).

Positions are template labels, NOT automatically inferred precursor mappings
for calculating S. C--C bond order is generalized; oxygen bridges and carbonyl
anchors are checked separately. Germacrane geometry is retained as a criterion.
Two internally problematic Fig.4 drawings are explicitly not forced into codes.
"""
import json
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import Draw

ROOT=Path(__file__).resolve().parents[1]


def edge(a,b):return tuple(sorted((a,b)))


def build_templates():
    P={edge(i,i+1) for i in range(1,10)}|{edge(1,10),edge(10,14),edge(4,15),edge(7,11),edge(11,12),edge(11,13)}
    def change(g,remove=(),add=(),delete=()):
        g=g-{edge(*e) for e in remove}
        g|={edge(*e) for e in add}
        return {e for e in g if not set(e)&set(delete)}
    G=P|{edge(1,5)}
    PS=change(G,[(4,15)],[(5,15)])
    E=P|{edge(5,10)}
    ER=change(E,[(10,14)],[(5,14)])
    templates=[]
    def put(code,fig,g,bridges=None,carbonyl=12,geometry=None,active=True,note=''):
        templates.append({'code':code,'figure':fig,'active':active,'carbon_edges':[list(e) for e in sorted(g)],
          'carbon_count':len({v for e in g for v in e}),
          'bridge_alternatives':bridges or [[[6,12]],[[8,12]]],
          'carbonyl_position':carbonyl,'geometry':geometry or {},'note':note})
    for code,geom in [('1',('E','E')),('1.3',('E','Z')),('1.4',('Z','E')),('1.6',('Z','Z'))]:
        put(code,1,P,geometry={'1-10':geom[0],'4-5':geom[1]},
            note='Same C topology: two defining double-bond configurations are required. Reduced/epoxidized/unspecified sites remain ambiguous.')
    put('1F',1,P,bridges=[[[6,15],[8,12]]],carbonyl=15,
        note='Additional lactone at oxidized C15 plus furanoid C8-O-C12 bridge.')
    put('1.1',2,G)
    put('1.1.1',2,PS)
    put('1.1.1.1',2,change(PS,[(4,5)]))
    put('1.1.1.2',2,change(PS,[(3,4)]))
    put('1.1.1.3',2,change(PS,[(5,15)],[(2,15)]))
    put('1.1.1.4',2,change(PS,[(2,3)]))
    put('1.1.2',2,change(G,[(4,5)]))
    put('1.1.3',2,change(G,delete=[15]),note='C14 topology as drawn; do not impose a universal C15 requirement.')
    put('1.1.4',2,change(G,[(9,10),(8,9)],[(8,10),(9,14)]),
        note='Contracted six-membered central ring with ethyl substituent.')
    put('1.2',3,E)
    put('1.2.2',3,change(E,[(1,10)],delete=[13]),bridges=[[[8,12]]],
        note='C14 seco topology; C11 oxidation does not change the carbon graph.')
    put('1.2.1',4,ER,active=False,
        note='Printed drawing has a carbon vertex where a lactone O would be required: literal drawing is a C16 carbocyclic ketone. Nominal eremophilane topology recorded but no exact code assigned without source clarification.')
    sp=change(ER,[(8,9),(7,11),(11,12),(11,13)],[(7,9),(8,11),(7,12),(8,13)])
    put('1.2.1.1',4,sp,bridges=[[[11,12]]])
    put('1.2.1.2',4,change(ER,[(5,6)]),bridges=[[[8,12]]],carbonyl=None,
        note='Also retain furanoid relatives without C12 carbonyl (Table 1 example 1348); label candidate_reason accordingly.')
    put('1.2.1.3',4,change(ER,[(6,7)]),bridges=[[[8,12]]])
    put('1.2.1.4',4,ER,active=False,
        note='Aromatic/double-bond drawing conflicts with substituted bridgehead valence and shares the nominal ER carbon topology. Do not invent a corrected structure or force the aromatic subtype.')
    put('1.5',5,change(E,[(2,3)]))
    put('1.7',5,change(P,[(3,4),(4,15)],[(3,5),(5,15)]))
    put('1.8',5,change(P,[(2,3)]))
    put('1.9',5,G|{edge(6,10)})
    # Bridged C14 graph, transcribed by vertices rather than hypothetical P homology.
    b={edge(a,b) for a,b in [(10,1),(1,2),(2,3),(3,4),(10,5),(5,4),
                            (10,9),(9,8),(8,7),(7,6),(6,4),(10,14),(8,11),(11,12),(11,13)]}
    put('1.10',5,b,bridges=[[[7,12]]],note='C14 bridged drawing; labels here are template positions, not precursor homology.')
    return sorted(templates,key=lambda t:(t['figure'],t['code']))


def carbon_query(t):
    labels=sorted({v for e in t['carbon_edges'] for v in e})
    rw=Chem.RWMol()
    for v in labels:
        atom=Chem.AtomFromSmarts('[#6]');atom.SetAtomMapNum(v);rw.AddAtom(atom)
    ix={v:i for i,v in enumerate(labels)}
    for a,b in t['carbon_edges']:rw.AddBond(ix[a],ix[b],Chem.BondType.UNSPECIFIED)
    return rw.GetMol(),labels


def export_templates():
    out=ROOT/'data/reference/skeletal_templates.json'
    ts=build_templates()
    out.write_text(json.dumps({'source':'Fig.1-5, pp.146-147, Emerenciano et al. 1985',
      'method':'exact induced carbon-component topology + cyclic oxygen bridges + carbonyl anchors + defining germacrane E/Z',
      'not_for_S_mapping':True,'templates':ts},ensure_ascii=False,indent=2),encoding='utf8')
    dest=ROOT/'results/npass_preparation/templates';dest.mkdir(parents=True,exist_ok=True)
    for t in ts:
        if not t['active']:continue
        q,labels=carbon_query(t)
        rw=Chem.RWMol()
        for label in labels:
            atom=Chem.Atom('C');atom.SetAtomMapNum(label);rw.AddAtom(atom)
        ix={v:i for i,v in enumerate(labels)}
        for a,b in t['carbon_edges']:rw.AddBond(ix[a],ix[b],Chem.BondType.SINGLE)
        for a,b in t['bridge_alternatives'][0]:
            o=rw.AddAtom(Chem.Atom('O'))
            rw.AddBond(ix[a],o,Chem.BondType.SINGLE);rw.AddBond(ix[b],o,Chem.BondType.SINGLE)
        if t['carbonyl_position']:
            o=rw.AddAtom(Chem.Atom('O'));rw.AddBond(ix[t['carbonyl_position']],o,Chem.BondType.DOUBLE)
        mol=rw.GetMol();Chem.SanitizeMol(mol)
        t['topology_reference_smiles']=Chem.MolToSmiles(mol)
        t['smarts']=Chem.MolToSmarts(q)
        Draw.MolToFile(mol,str(dest/(t['code'].replace('.','_')+'.png')),size=(900,650),
          legend=t['code']+' | generalized C-C orders; not a literal stereostructure')
    out.write_text(json.dumps({'source':'Fig.1-5, pp.146-147, Emerenciano et al. 1985',
        'not_for_S_mapping':True,'templates':ts},ensure_ascii=False,indent=2),encoding='utf8')
    print('Templates:',len(ts),'active',sum(t['active'] for t in ts),flush=True)
    return ts


if __name__=='__main__':export_templates()
