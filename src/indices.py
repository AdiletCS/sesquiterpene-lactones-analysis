"""Auditable Table-1 implementation, using manually curated precursor atom maps.

Expected numerical values are deliberately absent from this module.
S uses C--C adjacency, not bond-order differences. Cyclic C--heteroatom
bonds are counted at each carbon endpoint, including the acid-derived bond.
O uses Kekule bond orders and carbon-bound H only. For the loss correction,
opening a ring is distinguished from a cut that actually detaches a lost
moiety. A missing connected precursor fragment is treated as an intact unit;
its internal bonds are not hypothetical additional cleavage events.
"""
from collections import Counter
from fractions import Fraction

from rdkit import Chem


class MethodologyUnresolved(RuntimeError):
    pass


def molecule(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError("Invalid SMILES")
    maps = [a.GetAtomMapNum() for a in mol.GetAtoms()]
    if 0 in maps or len(maps) != len(set(maps)):
        raise ValueError("Every atom must have a unique nonzero map number")
    # Aromatic 1.5 orders are a representation, not oxidation contributions.
    for bond in mol.GetBonds():
        bond.SetBoolProp('originally_aromatic',bond.GetIsAromatic())
    Chem.Kekulize(mol, clearAromaticFlags=True)
    return mol


def carbons(mol):
    return {a.GetAtomMapNum(): a for a in mol.GetAtoms() if a.GetAtomicNum() == 6}


def cc_edges(mol, allowed):
    return {tuple(sorted((b.GetBeginAtom().GetAtomMapNum(),
                          b.GetEndAtom().GetAtomMapNum())))
            for b in mol.GetBonds()
            if b.GetBeginAtom().GetAtomicNum() == 6
            and b.GetEndAtom().GetAtomicNum() == 6
            and b.GetBeginAtom().GetAtomMapNum() in allowed
            and b.GetEndAtom().GetAtomMapNum() in allowed}


def cyclic_heterobonds(mol, core):
    result = []
    for b in mol.GetBonds():
        if not b.IsInRing():
            continue
        a, z = b.GetBeginAtom(), b.GetEndAtom()
        if a.GetAtomicNum() != 6:
            a, z = z, a
        if (a.GetAtomicNum() == 6 and a.GetAtomMapNum() in core
                and z.GetAtomicNum() not in (1, 6)):
            result.append([a.GetAtomMapNum(), z.GetAtomMapNum()])
    return sorted(result)


def number(frac):
    return {"fraction": str(frac), "numerator": frac.numerator,
            "denominator": frac.denominator, "value": float(frac)}


def _double(mol, a, b):
    bymap = {x.GetAtomMapNum(): x for x in mol.GetAtoms()}
    if a not in bymap or b not in bymap:
        return False
    bond = mol.GetBondBetweenAtoms(bymap[a].GetIdx(), bymap[b].GetIdx())
    return (bond is not None and bond.GetBondTypeAsDouble() == 2
            and not (bond.HasProp('originally_aromatic') and bond.GetBoolProp('originally_aromatic')))


def _environment(mol, a, b):
    bymap = {x.GetAtomMapNum(): x for x in mol.GetAtoms()}
    return tuple(tuple(sorted(x.GetAtomMapNum() for x in bymap[c].GetNeighbors()
                              if x.GetAtomMapNum() != other))
                 for c, other in [(a, b), (b, a)])


def _components(vertices, edges):
    remaining, groups = set(vertices), []
    while remaining:
        todo, group = [min(remaining)], set()
        while todo:
            a = todo.pop()
            if a in group:
                continue
            group.add(a)
            todo.extend(v if u == a else u for u, v in edges if a in (u, v)
                        and (v if u == a else u) not in group)
        remaining -= group
        groups.append(group)
    return groups


def loss_cuts(vertices, edges, retained, cut_order=None):
    """Count cuts that release a wholly absent moiety, not all boundary edges.

    Internal bonds of absent fragments remain intact. This avoids inventing
    degradation reactions that cannot be inferred from the final structure.
    The event count is invariant to the boundary-cut order; the identity of
    the last (releasing) bond can depend on order. No biosynthetic chronology
    is claimed. This is a structural realization of 'results in loss'.
    """
    missing = set(vertices) - set(retained)
    boundary = sorted(e for e in edges if (e[0] in missing) != (e[1] in missing))
    cuts = boundary if cut_order is None else list(cut_order)
    if set(cuts) != set(boundary) or len(cuts) != len(boundary):
        raise ValueError('cut_order must contain exactly the loss boundary edges')
    graph, audit, count = set(edges), [], 0
    for edge in cuts:
        before = next(g for g in _components(vertices, graph) if edge[0] in g)
        graph.remove(edge)
        new_groups = [g for g in _components(before, {e for e in graph if e[0] in before and e[1] in before})
                      if not (g & set(retained))]
        released = new_groups if before & set(retained) else []
        count += len(released)
        audit.append({'cut': list(edge), 'released_lost_fragments': [sorted(g) for g in released],
                      'contributes_to_c': len(released)})
    return count, audit


def _geometry(mol, a, b):
    bymap = {x.GetAtomMapNum(): x for x in mol.GetAtoms()}
    bond = mol.GetBondBetweenAtoms(bymap[a].GetIdx(), bymap[b].GetIdx())
    return {Chem.BondStereo.STEREOE: 'E', Chem.BondStereo.STEREOZ: 'Z'}.get(bond.GetStereo())


def calculate(precursor_smiles, smiles, geometry_policy='legacy', on_unknown_geometry='raise'):
    """Compute from structures and a supplied, manual biosynthetic mapping.

    Carbon map membership defines the homologous core. Accessory carbons
    are excluded, but their attachment does not remove the core C--O bond.
    E/Z is compared only for unchanged constitutional environments; an
    E/Z relabelling due to changed CIP priorities is not an isomerization.
    Geometry at a rearranged double bond is reported as a scope limitation.
    """
    p, m = molecule(precursor_smiles), molecule(smiles)
    pc, mc = carbons(p), carbons(m)
    core = set(pc) & set(mc)
    missing = set(pc) - set(mc)
    if not core:
        raise ValueError("No mapped precursor carbons")
    if cyclic_heterobonds(p, set(pc)):
        raise NotImplementedError("Precursor with heterocycles is outside this validation")
    pe, me = cc_edges(p, set(pc)), cc_edges(m, core)
    broken, formed = sorted(pe - me), sorted(me - pe)
    cyclic = cyclic_heterobonds(m, core)
    bcounts, fcounts = Counter(), Counter()
    for a, b in broken:
        bcounts.update([a, b])
    for a, b in formed:
        fcounts.update([a, b])
    for a, hetero in cyclic:
        fcounts[a] += 1
    geometry_audit, isomerizations = [], []
    unresolved_geometry=[]
    for a, b in sorted(pe):
        if not _double(p, a, b):
            continue
        # The terminal =CH2 of P cannot have E/Z stereochemistry.
        if pc[a].GetTotalNumHs() == 2 or pc[b].GetTotalNumHs() == 2:
            continue
        key = f'{a}-{b}'
        old = _geometry(p, a, b)
        if old is None:
            raise MethodologyUnresolved(f'Precursor geometry unspecified at {key}')
        if not _double(m, a, b):
            geometry_audit.append({"bond": key, "status": "not_a_conserved_double_bond"})
            continue
        if geometry_policy=='homologous_carbon':
            def carbon_environment(mol):
                by={x.GetAtomMapNum():x for x in mol.GetAtoms()}
                return tuple(tuple(sorted(x.GetAtomMapNum() for x in by[c].GetNeighbors()
                       if x.GetAtomicNum()==6 and x.GetAtomMapNum()!=other))
                       for c,other in [(a,b),(b,a)])
            same_environment=carbon_environment(p)==carbon_environment(m)
        else:
            same_environment=_environment(p,a,b)==_environment(m,a,b)
        if not same_environment:
            geometry_audit.append({"bond": key, "status": "constitutional_environment_changed",
                                   "note": "Not an isolated E/Z isomerization; article gives no separate convention."})
            continue
        if geometry_policy=='homologous_carbon':
            from .structure_screen import geometry
            refs=(2,9) if (a,b)==(1,10) else (3,6)
            def chain_geometry(mol):
                by={x.GetAtomMapNum():x.GetIdx() for x in mol.GetAtoms()}
                return geometry(mol,by[a],by[b],by[refs[0]],by[refs[1]],allow_implicit_small_ring=True)
            old,new=chain_geometry(p),chain_geometry(m)
        else:
            new = _geometry(m, a, b)
        if old not in ("E", "Z") or new not in ("E", "Z"):
            if on_unknown_geometry=='raise':
                raise MethodologyUnresolved(f"Unknown geometry at conserved double bond {key}")
            unresolved_geometry.append(key)
            geometry_audit.append({'bond':key,'status':'unknown_geometry','precursor':old,'product':new})
            continue
        geometry_audit.append({"bond": key, "status": "isomerized" if new != old else "unchanged",
                               "precursor": old, "product": new,
                               "geometry_source":"implicit_five_six_membered_ring" if geometry_policy=='homologous_carbon' and _geometry(m,a,b) is None else "explicit_SMILES"})
        if old != new:
            bcounts.update([a, b])
            fcounts.update([a, b])
            isomerizations.append([a, b])
    loss_edges = sorted(edge for edge in pe
                        if (edge[0] in missing) != (edge[1] in missing))
    c, loss_audit = loss_cuts(set(pc), pe, core)
    h, o, per_atom = 0, 0, []
    for pos in sorted(core):
        atom = mc[pos]
        hi = atom.GetTotalNumHs(includeNeighbors=True)
        obonds = []
        for bond in atom.GetBonds():
            other = bond.GetOtherAtom(atom)
            if other.GetAtomicNum() not in (1, 6):
                obonds.append({"hetero_map": other.GetAtomMapNum(),
                               "element": other.GetSymbol(),
                               "order": int(bond.GetBondTypeAsDouble())})
        oi = sum(x["order"] for x in obonds)
        h += hi
        o += oi
        per_atom.append({"P_carbon": pos, "product_map": pos,
                         "rdkit_index_zero_based": atom.GetIdx(), "h": hi,
                         "o": oi, "o_minus_h": oi-hi, "heterobonds": obonds})
    b, f, n = sum(bcounts.values()), sum(fcounts.values()), len(core)
    return {"N": n, "core_carbons": sorted(core), "missing_P_carbons": sorted(missing),
            "accessory_carbons": sorted(set(mc)-set(pc)), "broken_CC": broken,
            "formed_CC": formed, "cyclic_C_hetero": cyclic,
            "broken_carbon_positions": sorted(bcounts.elements()),
            "formed_carbon_positions": sorted(fcounts.elements()),
            "b": b, "f": f, "h": h, "o": o, "c": c,
            "loss_boundary_CC": loss_edges, "loss_cut_audit": loss_audit,
            "boundary_count_diagnostic_only": len(loss_edges), "geometry_audit": geometry_audit,
            "EZ_isomerizations": isomerizations,
            "unresolved_geometry":unresolved_geometry,
            "S_bounds": [number(Fraction(b+f,n)),number(Fraction(b+f+4*len(unresolved_geometry),n))],
            "S": None if unresolved_geometry else number(Fraction(b+f, n)),
            "O": number(Fraction(o+3*c-h, n)), "atoms": per_atom}


def require_validated(rows):
    """Prevent use of this method as a validated production implementation."""
    failures = [r["id"] for r in rows if not r["numerical_match"]]
    if failures:
        raise MethodologyUnresolved("Table 1 is not reproduced: " + ", ".join(failures))
