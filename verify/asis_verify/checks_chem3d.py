"""asis_verify.checks_chem3d — the 3D chemistry of the site, recomputed.

Pages: asis-kit-3d.html (ten-step kit walkthrough and its exports), asis-assembly-lab.html (census across
assembly states, descriptors, MOL/SDF and STL exports), asis-mirror.html (the L and D kits face to face), the
chemistry data embedded in index.html, the citations (asis-refs.js, asis-references.json) and what README.md says
about all of these.

Method. Every model the pages embed is rebuilt with RDKit and compared with the decoded drawing (ctx.picture()):
constitution (graph isomorphism with element labels and bond orders, hydrogens included), stereo perceived from the
coordinates, the reading of the bent marks that gives that stereo, MMFF94 energies and gradients, descriptors. The
export code of the pages is ported to Python (never executed) and its output parsed again with RDKit. The optical
rotations of the mirror page come from earlier DFT work that is NOT rerun: the numbers shown are compared with the
result files (work/ozma/rotation_summary.json, sign_robustness.json) and reported as provenance. Claims with
cost='online' query ChEMBL (EMBL-EBI), NCBI E-utilities, Crossref and RCSB through ctx.fetch only.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import re
import struct
import urllib.parse

import numpy as np

from .core import (ELEMENT, FAIL, INFO, PASS, SKIP, WARN, claim, expect, expect_eq, expect_rounds_to, mol_from_picture,
                   picture)

S_KIT, S_LAB, S_MIR, S_REF, S_HOME = 'Kit 3D page', 'Assembly lab page', 'Mirror page', 'References', 'Home page chemistry'
KITP, LABP, MIRP, IDXP, RD = 'asis-kit-3d.html', 'asis-assembly-lab.html', 'asis-mirror.html', 'index.html', 'README.md'
RJS, RJSON = 'asis-refs.js', 'asis-references.json'
CHAIN = ['Abu', 'Nva', 'mAsp', 'Dab', 'Nle']

# systematic meaning of the names the pages use (IUPAC nomenclature; aspartic acid = 2-aminobutanedioic acid)
NAME_SMILES = {
    '2-aminobutyric acid': 'CCC(N)C(=O)O', '2-aminobutanoic acid': 'CCC(N)C(=O)O',
    'norvaline': 'CCCC(N)C(=O)O', '2-aminopentanoic acid': 'CCCC(N)C(=O)O',
    'norleucine': 'CCCCC(N)C(=O)O', '2-aminohexanoic acid': 'CCCCC(N)C(=O)O',
    '3-methylaspartic acid': 'CC(C(=O)O)C(N)C(=O)O',
    '2,4-diaminobutyric acid': 'NCCC(N)C(=O)O', '2,4-diaminobutanoic acid': 'NCCC(N)C(=O)O',
}
# the 20 standard amino acids, selenocysteine and pyrrolysine (constitutions)
PROTEINOGENIC = ['NCC(=O)O', 'CC(N)C(=O)O', 'CC(C)C(N)C(=O)O', 'CC(C)CC(N)C(=O)O', 'CCC(C)C(N)C(=O)O', 'OC(=O)C1CCCN1',
                 'NC(Cc1ccccc1)C(=O)O', 'NC(Cc1ccc(O)cc1)C(=O)O', 'NC(Cc1c[nH]c2ccccc12)C(=O)O', 'NC(CO)C(=O)O',
                 'CC(O)C(N)C(=O)O', 'NC(CS)C(=O)O', 'CSCCC(N)C(=O)O', 'NC(=O)CC(N)C(=O)O', 'NC(=O)CCC(N)C(=O)O',
                 'NC(CC(=O)O)C(=O)O', 'NC(CCC(=O)O)C(=O)O', 'NCCCCC(N)C(=O)O', 'NC(=N)NCCCC(N)C(=O)O',
                 'NC(Cc1c[nH]cn1)C(=O)O', 'NC(C[SeH])C(=O)O', 'CC1CC=NC1C(=O)NCCCCC(N)C(=O)O']


# ====================================================================== small utilities
def rd_ok(ctx):
    return ctx.rd() is not None


def kabsch(P, Q, proper=True):
    """Best orthogonal map of P onto Q (proper rotation, or any orthogonal map). Returns (moved P, rms, R, pc, qc)."""
    P, Q = np.asarray(P, float), np.asarray(Q, float)
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    if proper:
        d = np.sign(np.linalg.det(Vt.T @ U.T)) or 1.0
        R = Vt.T @ np.diag([1, 1, d]) @ U.T
    else:
        R = Vt.T @ U.T
    out = (P - pc) @ R.T + qc
    return out, float(np.sqrt(((out - Q) ** 2).sum(1).mean())), R, pc, qc


def rms(A, B):
    A, B = np.asarray(A, float), np.asarray(B, float)
    return float(np.sqrt(((A - B) ** 2).sum(1).mean()))


def dihedral(p0, p1, p2, p3):
    p0, p1, p2, p3 = (np.asarray(p, float) for p in (p0, p1, p2, p3))
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    u = b1 / np.linalg.norm(b1)
    v, w = b0 - u * (b0 @ u), b2 - u * (b2 @ u)
    return math.degrees(math.atan2(np.cross(u, v) @ w, v @ w))


def signed_volume(X, a, ranked):
    """Substituents in CIP order; < 0 means R (x right, y up, z toward the viewer)."""
    X = np.asarray(X, float)
    v = [X[r] - X[a] for r in ranked]
    return float(np.dot(v[0] - v[3], np.cross(v[1] - v[3], v[2] - v[3])))


def qrot(q, v):
    """Rotate v by the quaternion q = [x, y, z, w] (the kit page's qrot)."""
    x, y, z, w = q
    vx, vy, vz = v
    cx, cy, cz = y * vz - z * vy, z * vx - x * vz, x * vy - y * vx
    t = (2 * cx, 2 * cy, 2 * cz)
    c2x, c2y, c2z = y * t[2] - z * t[1], z * t[0] - x * t[2], x * t[1] - y * t[0]
    return (vx + w * t[0] + c2x, vy + w * t[1] + c2y, vz + w * t[2] + c2z)


def hill_counts(formula):
    out = {}
    for sym, n in re.findall(r'([A-Z][a-z]?)(\d*)', formula):
        out[sym] = out.get(sym, 0) + (int(n) if n else 1)
    return out


def sub_digits(text):
    return text.translate(str.maketrans('0123456789', '₀₁₂₃₄₅₆₇₈₉'))


def convex_hull(points):
    """Andrew's monotone chain; returns the hull vertices (indices) of 2D points."""
    pts = sorted(range(len(points)), key=lambda i: (points[i][0], points[i][1]))

    def cross(o, a, b):
        return (points[a][0] - points[o][0]) * (points[b][1] - points[o][1]) - (points[a][1] - points[o][1]) * (points[b][0] - points[o][0])
    lower, upper = [], []
    for i in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], i) <= 0:
            lower.pop()
        lower.append(i)
    for i in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], i) <= 0:
            upper.pop()
        upper.append(i)
    return lower[:-1] + upper[:-1]


# ---------------------------------------------------------------------- JavaScript object literals (no JS is run)
class JSIdent(str):
    """An identifier used as a value in a JavaScript literal (a variable or a function name)."""


def js_literal(src, start):
    """Parse the JavaScript object or array literal that starts at src[start]; returns (value, end index).
    Handles comments, quoted and bare keys, single- or double-quoted strings joined with '+', numbers, null/true/false,
    and identifiers (returned as JSIdent)."""
    ident = re.compile(r'[A-Za-z_$][\w$.]*')
    number = re.compile(r'-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?')

    def ws(i):
        while i < len(src):
            if src[i] in ' \t\r\n':
                i += 1
            elif src.startswith('//', i):
                j = src.find('\n', i)
                i = len(src) if j < 0 else j + 1
            elif src.startswith('/*', i):
                i = src.index('*/', i) + 2
            else:
                break
        return i

    def string(i):
        q, i, out = src[i], i + 1, []
        while src[i] != q:
            if src[i] == '\\':
                nx = src[i + 1]
                if nx == 'u':
                    out.append(chr(int(src[i + 2:i + 6], 16)))
                    i += 6
                    continue
                out.append({'n': '\n', 't': '\t', 'r': '\r', '0': '\0'}.get(nx, nx))
                i += 2
                continue
            out.append(src[i])
            i += 1
        return ''.join(out), i + 1

    def value(i):
        i = ws(i)
        c = src[i]
        if c == '{':
            obj, i = {}, i + 1
            while True:
                i = ws(i)
                if src[i] == '}':
                    return obj, i + 1
                if src[i] in '\'"':
                    key, i = string(i)
                else:
                    m = ident.match(src, i)
                    key, i = m.group(0), m.end()
                i = ws(i)
                if src[i] != ':':
                    raise ValueError(f'expected ":" at {i}: {src[i:i + 30]!r}')
                v, i = value(i + 1)
                obj[key] = v
                i = ws(i)
                if src[i] == ',':
                    i += 1
        if c == '[':
            arr, i = [], i + 1
            while True:
                i = ws(i)
                if src[i] == ']':
                    return arr, i + 1
                v, i = value(i)
                arr.append(v)
                i = ws(i)
                if src[i] == ',':
                    i += 1
        if c in '\'"':
            s, i = string(i)
            while True:
                j = ws(i)
                if j < len(src) and src[j] == '+':
                    k = ws(j + 1)
                    if src[k] in '\'"':
                        s2, i = string(k)
                        s += s2
                        continue
                break
            return s, i
        m = number.match(src, i)
        if m:
            t = m.group(0)
            return (float(t) if re.search(r'[.eE]', t) else int(t)), m.end()
        m = ident.match(src, i)
        if not m:
            raise ValueError(f'cannot parse at {i}: {src[i:i + 30]!r}')
        w = m.group(0)
        return {'null': None, 'true': True, 'false': False}.get(w, JSIdent(w)) if w in ('null', 'true', 'false') else JSIdent(w), m.end()
    return value(start)


def js_object(src, pattern):
    """The literal that follows the first match of pattern (which must end just before '{' or '[')."""
    m = re.search(pattern, src)
    if not m:
        raise KeyError('no match for ' + pattern)
    i = m.end()
    while src[i] in ' \t\r\n':
        i += 1
    return js_literal(src, i)[0]


def page_sig(ctx, page):
    return ctx.data(('chem3d.sig', page), lambda: js_object(ctx.src(page), r'const SIG\s*=\s*'))


# ====================================================================== RDKit helpers
def mol_xyz(els, xyz, bonds):
    """RDKit molecule with every hydrogen an explicit atom, from elements, coordinates (or None) and (i, j, order)."""
    from rdkit import Chem
    from rdkit.Geometry import Point3D
    rw = Chem.RWMol()
    for e in els:
        a = Chem.Atom(e)
        a.SetNoImplicit(True)
        rw.AddAtom(a)
    for i, j, o in bonds:
        rw.AddBond(int(i), int(j), Chem.BondType.DOUBLE if o == 2 else Chem.BondType.SINGLE)
    m = rw.GetMol()
    Chem.SanitizeMol(m)
    if xyz is not None:
        conf = Chem.Conformer(m.GetNumAtoms())
        for k, p in enumerate(xyz):
            conf.SetAtomPosition(k, Point3D(float(p[0]), float(p[1]), float(p[2])))
        conf.Set3D(True)
        m.AddConformer(conf, assignId=True)
    return m


def site_mol(rec, zsign=1.0):
    """A model as the kit, lab and index pages store it: atoms [{el, x, y, z}], bonds [{a, b, order}]."""
    return mol_xyz([a['el'] for a in rec['atoms']], [(a['x'], a['y'], zsign * a['z']) for a in rec['atoms']],
                   [(b['a'], b['b'], b['order']) for b in rec['bonds']])


def stereo3d(m):
    """(copy with the stereo perceived from its 3D coordinates, canonical isomeric SMILES of the heavy graph)."""
    from rdkit import Chem
    mm = Chem.Mol(m)
    for a in mm.GetAtoms():
        a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    Chem.AssignStereochemistryFrom3D(mm)
    return mm, Chem.MolToSmiles(Chem.RemoveHs(mm))


def cip(m):
    """CIP labels (current rules, rdCIPLabeler) of a molecule that carries stereo."""
    from rdkit import Chem
    from rdkit.Chem import rdCIPLabeler
    mm = Chem.Mol(m)
    rdCIPLabeler.AssignCIPLabels(mm)
    return {a.GetIdx(): a.GetProp('_CIPCode') for a in mm.GetAtoms() if a.HasProp('_CIPCode')}


def can(smi, iso=True):
    from rdkit import Chem
    return Chem.MolToSmiles(Chem.MolFromSmiles(smi), isomericSmiles=iso)


def const_smiles(m):
    from rdkit import Chem
    return Chem.MolToSmiles(Chem.RemoveHs(m), isomericSmiles=False)


def iso_smiles(m):
    from rdkit import Chem
    return Chem.MolToSmiles(Chem.RemoveHs(m))


def hill(m):
    from rdkit.Chem.rdMolDescriptors import CalcMolFormula
    return CalcMolFormula(m)


def isomorphic(m1, m2):
    """Same graph: element labels and bond orders, every hydrogen included."""
    return (m1.GetNumAtoms() == m2.GetNumAtoms() and m1.GetNumBonds() == m2.GetNumBonds()
            and m1.HasSubstructMatch(m2) and m2.HasSubstructMatch(m1))


def chiral_centres(m):
    from rdkit import Chem
    return sorted(i for i, _ in Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False))


def descriptors(m):
    """The five descriptors the pages print, on the heavy-atom graph (RDKit)."""
    from rdkit import Chem
    from rdkit.Chem import Descriptors, rdMolDescriptors
    h = Chem.RemoveHs(m)
    return {'MW': round(Descriptors.MolWt(h), 2), 'TPSA': round(rdMolDescriptors.CalcTPSA(h), 1),
            'HBD': rdMolDescriptors.CalcNumHBD(h), 'HBA': rdMolDescriptors.CalcNumHBA(h),
            'RotB': rdMolDescriptors.CalcNumRotatableBonds(h)}


def mmff(m):
    """(MMFF94 energy, max |gradient|, energy of the nearest minimum, max atom displacement to reach it)."""
    from rdkit import Chem
    from rdkit.Chem import rdForceFieldHelpers as FFH
    mm = Chem.Mol(m)
    props = FFH.MMFFGetMoleculeProperties(mm)
    ff = FFH.MMFFGetMoleculeForceField(mm, props)
    e0, g = ff.CalcEnergy(), np.array(ff.CalcGrad()).reshape(-1, 3)
    x0 = mm.GetConformer().GetPositions()
    ff.Minimize(maxIts=20000)
    x1 = mm.GetConformer().GetPositions()
    return e0, float(np.abs(g).max()), ff.CalcEnergy(), float(np.sqrt(((x1 - x0) ** 2).sum(1)).max())


def neighbours(m, i):
    return [n.GetIdx() for n in m.GetAtomWithIdx(i).GetNeighbors()]


def el(m, i):
    return m.GetAtomWithIdx(i).GetSymbol()


def carboxyls(m):
    """[(C, =O, O of OH, H of OH, alpha?)] of a molecule with explicit hydrogens."""
    from rdkit import Chem
    out = []
    for a in m.GetAtoms():
        if a.GetSymbol() != 'C':
            continue
        os_ = [n.GetIdx() for n in a.GetNeighbors() if n.GetSymbol() == 'O']
        if len(os_) != 2:
            continue
        dbl = [o for o in os_ if m.GetBondBetweenAtoms(a.GetIdx(), o).GetBondType() == Chem.BondType.DOUBLE]
        sgl = [o for o in os_ if o not in dbl]
        if len(dbl) != 1 or len(sgl) != 1:
            continue
        hs = [n for n in neighbours(m, sgl[0]) if el(m, n) == 'H']
        if len(hs) != 1:
            continue
        cs = [n for n in neighbours(m, a.GetIdx()) if el(m, n) == 'C']
        alpha = bool(cs) and any(el(m, n) == 'N' for n in neighbours(m, cs[0]))
        out.append((a.GetIdx(), dbl[0], sgl[0], hs[0], alpha))
    return out


def amines(m):
    """[(N, [H, H], alpha?)]: NH2 groups; alpha if the carbon carrying it also carries a carboxyl."""
    out = []
    acid_c = {c for c, *_ in carboxyls(m)}
    for a in m.GetAtoms():
        if a.GetSymbol() != 'N':
            continue
        hs = [n for n in neighbours(m, a.GetIdx()) if el(m, n) == 'H']
        heavy = [n for n in neighbours(m, a.GetIdx()) if el(m, n) != 'H']
        if len(hs) != 2 or len(heavy) != 1:
            continue
        alpha = any(n in acid_c for n in neighbours(m, heavy[0]))
        out.append((a.GetIdx(), hs, alpha))
    return out


# ====================================================================== the drawing (ctx.picture())
def drawn(ctx, name, pol=None):
    return ctx.data(('chem3d.drawn', name, pol), lambda: mol_from_picture(ctx.picture(), name, pol))


def drawn_iso(ctx, name, pol):
    return iso_smiles(drawn(ctx, name, pol))


def drawn_const(ctx, name):
    return const_smiles(drawn(ctx, name))


def config_name(pic, name, pol):
    """'(S)-Abu', '(2S,3R)-mAsp' from the labels the picture reading gives under depth rule pol ('K' or 'W')."""
    cs = sorted((c for c in pic['centres'] if c['mol'] == name), key=lambda c: c['role'])
    key = 'label_' + pol
    if len(cs) == 1:
        return f'({cs[0][key]})-{name}'
    return '(' + ','.join(('2' if c['role'] == 'C2' else '3') + c[key] for c in cs) + f')-{name}'


def drawn_chain(ctx, pol, order=None, cyclic=False, links=None):
    """The drawn molecules joined by amide bonds, α-carboxyl of order[k] -> α-amine of order[k+1] (and the last to the
    first if cyclic); links=[(k, l), ...] overrides the pairs. Stereo as reading pol perceives it on the drawing
    (pol=None: constitution only). Returns an RDKit molecule (explicit H) with the lifted drawing as conformer."""
    from rdkit import Chem
    order = order or CHAIN
    mols = [drawn(ctx, n, pol) for n in order]
    combo, offs = None, []
    for m in mols:
        offs.append(0 if combo is None else combo.GetNumAtoms())
        combo = Chem.Mol(m) if combo is None else Chem.CombineMols(combo, m)
    pairs = links if links is not None else [(k, k + 1) for k in range(len(order) - 1)] + ([(len(order) - 1, 0)] if cyclic else [])
    rw, drop = Chem.RWMol(combo), []
    for i, j in pairs:
        c, _, oh, hoh, _ = next(x for x in carboxyls(mols[i]) if x[4])
        n, hs, _ = next(x for x in amines(mols[j]) if x[2])
        rw.AddBond(offs[i] + c, offs[j] + n, Chem.BondType.SINGLE)
        drop += [offs[i] + oh, offs[i] + hoh, offs[j] + hs[0]]
    for k in sorted(drop, reverse=True):
        rw.RemoveAtom(k)
    m = rw.GetMol()
    Chem.SanitizeMol(m)
    if pol:
        m, _ = stereo3d(m)
    return m


def drawn_peptide_smiles(ctx, pol=None, cyclic=False):
    key = ('chem3d.chain', pol, cyclic)
    return ctx.data(key, lambda: (iso_smiles if pol else const_smiles)(drawn_chain(ctx, pol, cyclic=cyclic)))


def mol_pixel_centroids(pic):
    return {k: (float(np.mean([p[0] for p in v])), float(np.mean([p[1] for p in v]))) for k, v in pic['mol_pixels'].items()}


def path_from_gaps(pic):
    adj = {}
    for r in pic['points']:
        a, b = r['gap'].split('-')
        adj.setdefault(a, set()).add(b)
        adj.setdefault(b, set()).add(a)
    ends = sorted(k for k, v in adj.items() if len(v) == 1)
    if len(ends) != 2:
        return None
    path, prev, cur = [], None, ends[0]
    while cur:
        path.append(cur)
        nxt = [x for x in adj[cur] if x != prev]
        prev, cur = cur, (nxt[0] if nxt else None)
    return path if path[0] == 'Abu' else path[::-1]


# ====================================================================== page data
def kitdata(ctx):
    return ctx.embedded_json(KITP)


def labdata(ctx):
    return ctx.embedded_json(LABP)


def mirdata(ctx):
    return ctx.embedded_json(MIRP)


def idxdata(ctx):
    return ctx.embedded_json(IDXP)


def kit_by_code(ctx):
    return {m['code']: m for m in kitdata(ctx)['monomers']}


def leaving(D):
    out = {m['code']: set() for m in D['monomers']}
    for j in D['junctions']:
        out[j['donor']].update([j['water']['donor_O'], j['water']['donor_H']])
        out[j['acceptor']].add(j['water']['acceptor_H'])
    return out


def kit_consts(ctx):
    def load():
        src = ctx.src(KITP)
        num = lambda name: float(re.search(r'\b' + name + r'\s*=\s*([-\d.]+)', src).group(1))
        return {'ENAMES': js_object(src, r'const ENAMES\s*=\s*'), 'RES3': js_object(src, r'const RES3\s*=\s*'),
                'EXPORT_ANCHOR': num('EXPORT_ANCHOR'), 'GRIDC': num('GRIDC'), 'SIG': page_sig(ctx, KITP)}
    return ctx.data('chem3d.kitconsts', load)


# ---------------------------------------------------------------------- the kit page's export code, ported
def kit_scene(ctx, peptide, mirror):
    """sceneMolecules(): the kit as 5 records laid out by EXPORT_ANCHOR, or the assembled pentapeptide (leaving atoms
    dropped, monomers moved by their assembly transforms, four C-N bonds added), z -> -z for the enantiomer."""
    D, K = kitdata(ctx), kit_consts(ctx)
    sgn = -1.0 if mirror else 1.0
    if not peptide:
        out = []
        for m in D['monomers']:
            ox, oz = (m['cx'] - K['GRIDC']) * K['EXPORT_ANCHOR'], (m['cy'] - K['GRIDC']) * K['EXPORT_ANCHOR']
            out.append({'name': f"{m['code']} {K['ENAMES'].get(m['code'], m['name'])}", 'code': m['code'], 'res': K['RES3'][m['code']],
                        'smiles': m['smiles_iso_mirror' if mirror else 'smiles_iso'], 'formula': m['formula'],
                        'atoms': [{'el': a['el'], 'x': a['x'] + ox, 'y': a['y'], 'z': sgn * a['z'] + oz} for a in m['atoms']],
                        'bonds': [(b['a'], b['b'], b['order']) for b in m['bonds']]})
        return out
    leave = leaving(D)
    atoms, idx = [], {}
    for mi, m in enumerate(D['monomers']):
        idx[m['code']] = {}
        for i, a in enumerate(m['atoms']):
            if i in leave[m['code']]:
                continue
            p = qrot(m['assembly']['quat'], (a['x'], a['y'], a['z']))
            t = m['assembly']['t']
            idx[m['code']][i] = len(atoms)
            atoms.append({'el': a['el'], 'x': p[0] + t[0], 'y': p[1] + t[1], 'z': sgn * (p[2] + t[2]),
                          'res': K['RES3'][m['code']], 'resSeq': mi + 1, 'code': m['code'], 'orig': i})
    bonds = []
    for m in D['monomers']:
        for b in m['bonds']:
            if b['a'] in leave[m['code']] or b['b'] in leave[m['code']]:
                continue
            bonds.append((idx[m['code']][b['a']], idx[m['code']][b['b']], b['order']))
    for j in D['junctions']:
        bonds.append((idx[j['donor']][j['donor_C']], idx[j['acceptor']][j['acceptor_N']], 1))
    return [{'name': 'Abu-Nva-mAsp-Dab-Nle pentapeptide', 'res': 'PEP',
             'smiles': D['peptide_smiles_iso_mirror' if mirror else 'peptide_smiles_iso'], 'formula': D['peptide_formula'],
             'atoms': atoms, 'bonds': bonds, 'peptide': True, 'index': idx}]


def scene_mol(rec):
    return mol_xyz([a['el'] for a in rec['atoms']], [(a['x'], a['y'], a['z']) for a in rec['atoms']], rec['bonds'])


ISO_NOW, CT_NOW = '2026-11-30T12:00:00.000Z', '1130261200'      # fixed stand-ins for the export time stamps


def sig_lines(pfx, S):
    return [f'{pfx}A Sign in Space — generation-6625 decode', f"{pfx}{S['author']} · {S['role']} <{S['email']}>",
            f"{pfx}{S['site']}", f"{pfx}{S['source']}", f"{pfx}{S['credit']}", f'{pfx}generated {ISO_NOW}']


def kit_sdf(mols, S):
    s = ''
    for m in mols:
        s += f"{m['name']}\n  ASIS-3D {CT_NOW}3D\n{S['author']} · {S['role']} <{S['email']}>  {S['site']}\n"
        s += f"{len(m['atoms']):3d}{len(m['bonds']):3d}  0  0  0  0  0  0  0  0999 V2000\n"
        for a in m['atoms']:
            s += f"{a['x']:10.4f}{a['y']:10.4f}{a['z']:10.4f} {a['el']:<3} 0  0  0  0  0  0  0  0  0  0  0  0\n"
        for i, j, o in m['bonds']:
            s += f'{i + 1:3d}{j + 1:3d}{o:3d}  0\n'
        s += 'M  END\n'
        s += f">  <author>\n{S['author']} · {S['role']} <{S['email']}>\n\n"
        s += f">  <source>\n{S['source']}\n\n>  <credit>\n{S['credit']}\n\n>  <site>\n{S['site']}\n\n"
        s += f">  <formula>\n{m['formula']}\n\n$$$$\n"
    return s


def kit_pdb(mols, S, peptide, mirror):
    s = 'HEADER    A SIGN IN SPACE DECODE, GENERATION 6625\n'
    s += 'TITLE     ' + ('PENTAPEPTIDE ABU-NVA-MASP-DAB-NLE' if peptide else 'FIVE FREE MONOMERS (KIT)') + '\n'
    s += 'AUTHOR    ' + S['author'].upper() + '\n'
    s += ''.join(l + '\n' for l in sig_lines('REMARK   1 ', S))
    s += f"REMARK   2 UNL = 3-methylaspartic acid as drawn, {'(2R,3S) D-erythro' if mirror else '(2S,3R) L-erythro'}\n"
    s += 'REMARK   2 (PDB chemical component 2AS is the (2S,3S) isomer)\n'
    serial = 1
    for mi, m in enumerate(mols):
        for a in m['atoms']:
            res, seq = a.get('res') or m['res'], a.get('resSeq') or (mi + 1)
            ch = 'A' if peptide else ('ABCDE'[mi] if mi < 5 else 'A')
            nm = (' ' + a['el'] if len(a['el']) == 1 else a['el']).ljust(3)
            s += ('HETATM' + str(serial).rjust(5) + ' ' + (' ' + nm).ljust(4) + ' ' + res.ljust(3) + ' ' + ch + str(seq).rjust(4) + '    '
                  + f"{a['x']:.3f}".rjust(8) + f"{a['y']:.3f}".rjust(8) + f"{a['z']:.3f}".rjust(8) + '  1.00  0.00' + ' ' * 10
                  + a['el'].rjust(2) + '\n')
            serial += 1
    return s + 'END\n'


def kit_xyz(mols, S):
    out = []
    for m in mols:
        L = [str(len(m['atoms'])), f"{m['name']} | {S['author']} · {S['role']} <{S['email']}> | {S['site']} | gen-6625 decode"]
        L += [f"{a['el']:<2} {a['x']:.4f} {a['y']:.4f} {a['z']:.4f}" for a in m['atoms']]
        out.append('\n'.join(L))
    return '\n'.join(out)


def kit_smi(mols, S):
    return '\n'.join(sig_lines('# ', S)) + '\n' + ''.join(f"{m['smiles']}\t{m['name']} {m['formula']}\n" for m in mols)


def kit_json(ctx, mols, peptide, mirror):
    D, K = kitdata(ctx), kit_consts(ctx)
    S = K['SIG']
    return {'signature': {'author': S['author'], 'role': S['role'], 'email': S['email'], 'site': S['site'], 'source': S['source'],
                          'credit': S['credit'], 'generated': ISO_NOW},
            'census': D['census'], 'mode': 'assembled pentapeptide' if peptide else 'unassembled monomer kit',
            'enantiomer': 'mirror image (z-inverted)' if mirror else 'reference',
            'monomers': [{'code': m['code'], 'name': K['ENAMES'].get(m['code'], m['name']), 'smiles': m['smiles_iso_mirror' if mirror else 'smiles_iso'],
                          'constitution': m['smiles'], 'formula': m['formula'], 'stereocenters': len(m['stereocenters']),
                          'decoded_center': {'y': m['cy'], 'x': m['cx']}} for m in D['monomers']],
            'assembly_path': D['assembly_path'], 'assembly_points': D['assembly_points'],
            'peptide': {'smiles': D['peptide_smiles_iso_mirror' if mirror else 'peptide_smiles_iso'], 'constitution': D['peptide_smiles'],
                        'formula': D['peptide_formula'], 'bonds': len(D['junctions'])},
            'structures': [{k: v for k, v in m.items() if k != 'index'} for m in mols]}


def read_sdf(text):
    from rdkit import Chem, rdBase
    out = []
    with rdBase.BlockLogs():
        for block in text.split('$$$$\n'):
            if block.strip():
                out.append((block, Chem.MolFromMolBlock(block, removeHs=False, sanitize=True)))
    return out


# ---------------------------------------------------------------------- the lab's export code, ported
LAB_VDW = {'C': 0.42, 'N': 0.40, 'O': 0.39, 'H': 0.26}


def lab_consts(ctx):
    def load():
        src = ctx.src(LABP)
        num = lambda name: float(re.search(r'\b' + name + r'\s*=\s*([-\d.]+)', src).group(1))
        return {'SIG': page_sig(ctx, LABP), 'MOLSCALE': num('MOLSCALE'), 'LAYSCALE': num('LAYSCALE'), 'GRIDC': num('GRIDC')}
    return ctx.data('chem3d.labconsts', load)


def lab_models(ctx, mode):
    D = labdata(ctx)
    if mode == 'kit':
        return [dict(m) for m in D['geom']['kit']]
    g = D['geom'][mode]
    return [dict(g, code='PEP' if mode == 'linear' else 'CYC', cy=128, cx=128)]


def lab_sdf(m, mode, mirror, S):
    sgn = -1.0 if mirror else 1.0
    s = f"ASIS {m.get('code') or mode}\n  ASIS-3D {CT_NOW}3D\n{S['author']} · {S['role']} <{S['email']}>  {S['site']}\n"
    s += f"{len(m['atoms']):3d}{len(m['bonds']):3d}  0  0  0  0  0  0  0  0999 V2000\n"
    for a in m['atoms']:
        s += f"{a['x']:10.4f}{a['y']:10.4f}{sgn * a['z']:10.4f} {a['el']:<3} 0  0  0  0  0  0  0  0  0  0  0  0\n"
    for b in m['bonds']:
        s += f"{b['a'] + 1:3d}{b['b'] + 1:3d}{b['order']:3d}  0\n"
    s += f"M  END\n>  <author>\n{S['author']} · {S['role']} <{S['email']}>\n\n>  <site>\n{S['site']}\n\n$$$$\n"
    return s


def _ico(c, r):
    t = (1 + math.sqrt(5)) / 2
    v = [[-1, t, 0], [1, t, 0], [-1, -t, 0], [1, -t, 0], [0, -1, t], [0, 1, t], [0, -1, -t], [0, 1, -t], [t, 0, -1], [t, 0, 1], [-t, 0, -1], [-t, 0, 1]]
    f = [[0, 11, 5], [0, 5, 1], [0, 1, 7], [0, 7, 10], [0, 10, 11], [1, 5, 9], [5, 11, 4], [11, 10, 2], [10, 7, 6], [7, 1, 8],
         [3, 9, 4], [3, 4, 2], [3, 2, 6], [3, 6, 8], [3, 8, 9], [4, 9, 5], [2, 4, 11], [6, 2, 10], [8, 6, 7], [9, 8, 1]]
    mid, nf = {}, []

    def m(a, b):
        k = (min(a, b), max(a, b))
        if k not in mid:
            mid[k] = len(v)
            v.append([(v[a][i] + v[b][i]) / 2 for i in range(3)])
        return mid[k]
    for a, b, cc in f:
        ab, bc, ca = m(a, b), m(b, cc), m(cc, a)
        nf += [[a, ab, ca], [b, bc, ab], [cc, ca, bc], [ab, bc, ca]]
    out = []
    for tri in nf:
        T = []
        for i in tri:
            p = v[i]
            L = math.sqrt(p[0] ** 2 + p[1] ** 2 + p[2] ** 2)
            T.append([c[0] + p[0] / L * r, c[1] + p[1] / L * r, c[2] + p[2] / L * r])
        out.append(T)
    return out


def _cyl(p, q, r, seg=8):
    d = np.subtract(q, p)
    L = float(np.linalg.norm(d))
    if L < 1e-6:
        return []
    dn = d / L
    up = np.array([0, 0, 1.0]) if abs(dn[2]) < 0.9 else np.array([1.0, 0, 0])
    u = np.cross(dn, up)
    u = u / np.linalg.norm(u)
    w = np.cross(dn, u)
    ring = lambda c: [np.asarray(c) + r * (math.cos(2 * math.pi * k / seg) * u + math.sin(2 * math.pi * k / seg) * w) for k in range(seg)]
    r0, r1 = ring(p), ring(q)
    tri = []
    for k in range(seg):
        a, b, c, e = r0[k], r0[(k + 1) % seg], r1[k], r1[(k + 1) % seg]
        tri += [[a, b, c], [b, e, c]]
    return tri


def lab_stl(ctx, mode, mirror):
    """exportSTL(): one icosphere (80 triangles) per atom, two 8-sided tubes per bond, 6 mm per Å; binary STL."""
    K = lab_consts(ctx)
    mols, S, sgn = lab_models(ctx, mode), 6.0, (-1.0 if mirror else 1.0)
    tris = []
    for m in mols:
        one = len(mols) == 1
        ox = 0 if one else (m['cx'] - K['GRIDC']) * K['LAYSCALE'] / K['MOLSCALE']
        oz = 0 if one else (m['cy'] - K['GRIDC']) * K['LAYSCALE'] / K['MOLSCALE']
        pos = [[(a['x'] + ox) * S, a['y'] * S, (sgn * a['z'] + oz) * S] for a in m['atoms']]
        for a, p in zip(m['atoms'], pos):
            tris += _ico(p, LAB_VDW.get(a['el'], 0.4) * S)
        for b in m['bonds']:
            a, c = pos[b['a']], pos[b['b']]
            mid = [(a[i] + c[i]) / 2 for i in range(3)]
            tris += _cyl(a, mid, 0.13 * S) + _cyl(mid, c, 0.13 * S)
    hdr = f"ASIS {mode} {K['SIG']['site']}"
    head = bytes((ord(ch) & 0xFF) if i < len(hdr) else 0 for i, ch in enumerate(hdr.ljust(80, '\0')[:80]))
    body = bytearray(head + struct.pack('<I', len(tris)))
    for t in tris:
        body += struct.pack('<3f', 0, 0, 0)
        for v in t:
            body += struct.pack('<3f', *[float(x) for x in v])
        body += struct.pack('<H', 0)
    return bytes(body), len(tris)


# ---------------------------------------------------------------------- the mirror page's computations, ported
def mir_targets(pic, m, pol, sc, lift):
    """targets(): the drawing in Å centred on the picture (x right, y up), marked substituents lifted by the reading."""
    loc = {a['pid']: k for k, a in enumerate(m['atoms'])}
    Q = np.array([[(pic['pos'][a['pid']][0] - 128) * sc, (128 - pic['pos'][a['pid']][1]) * sc, 0.0] for a in m['atoms']])
    for c in pic['centres']:
        if c['mol'] != m['name']:
            continue
        for g in c['glyphs']:
            front = (not g['apex_at_centre']) if pol == 'K' else g['apex_at_centre']
            Q[loc[g['substituent']], 2] = Q[loc[c['atom']], 2] + (lift if front else -lift)
    return Q


def mir_fit_index(pic, m):
    marked = {g['substituent'] for c in pic['centres'] if c['mol'] == m['name'] for g in c['glyphs']}
    return [k for k, a in enumerate(m['atoms']) if a['el'] != 'H' or a['pid'] in marked]


def mir_mol(m, which):
    """The L or D model of one molecule of the mirror page as an RDKit molecule."""
    X = None if which is None else m[which]
    return mol_xyz([a['el'] for a in m['atoms']], X, [(i, j, o) for i, j, o in m['bonds']])


# ######################################################################## Kit 3D page
@claim('kit3d.walkthrough', S_KIT, 'Ten steps, numbered 1 to 10 (the README lists their topics in another order)',
       quotes=[(KITP, 'A ten-step walkthrough of the five monomers decoded at generation 6625, from the atom census to chirality'),
               (KITP, "title:'10 · Interactive Ozma: wedge / dash'"),
               (RD, 'A ten-step interactive walkthrough of the kit: census → element assignment → the five monomers'),
               (RD, '→ assembly animation → chirality (wedges/rings) → why a kit and not a peptide.'),
               (RD, '10-step 3D kit walkthrough (PNG/SDF/JSON export)'), (KITP, 'Step 10 makes it interactive.'),
               (IDXP, 'The 5-monomer kit — 3D story'), (IDXP, 'Ten-step walkthrough: census, assembly, chirality, export.')])
def _(ctx):
    src = ctx.src(KITP)
    i = src.index('const STEPS = [')
    block = src[i:src.index('\n];', i)]
    titles = re.findall(r"title:'(\d+) · ([^']*)'", block)
    nums = [int(n) for n, _ in titles]
    last = block[block.index("title:'10 · "):]
    out = [expect(nums == list(range(1, 11)), f'{len(titles)} steps numbered ' + ', '.join(map(str, nums)), 'ten steps', item='steps'),
           expect('showChirality()' in last and 'mirrorBtn' in src and 'toggleWedge' in src, 'step 10 opens the wedge/dash buttons and the enantiomer switch',
                  'interactive', item='step 10')]
    topics = [('census', r'From pixel to atom'), ('element assignment', r'From pixel to atom'), ('the five monomers', r'five identities'),
              ('assembly animation', r'^Assembly'), ('chirality (wedges/rings)', r'undecidable|Interactive Ozma'), ('why a kit and not a peptide', r'Why a kit')]
    seq = [min(int(n) for n, t in titles if re.search(p, t)) for _, p in topics]
    shown = ' → '.join(f'{name} {s}' for (name, _), s in zip(topics, seq))
    if all(a <= b for a, b in zip(seq, seq[1:])):
        out.append(PASS(shown, 'README order', item='README order'))
    else:
        out.append(WARN(shown, 'census → … → chirality → why a kit and not a peptide', item='README order',
                        note='the page explains "why a kit and not a peptide" at step 6, before the assembly (9) and the chirality steps (8, 10); the README lists it last'))
    return out


@claim('kit3d.step1', S_KIT, 'Step 1: after 6625 generations, five free amino acids and six points; 625 pixels, conserved',
       quotes=[(KITP, 'Decoded at generation 6625 · MMFF94 force-field geometry'), (KITP, 'the 5 amino-acid kit in 3D (generation 6625)'),
               (KITP, 'Evolved 6625 generations under the reversible Margolus automaton'),
               (KITP, 'the ASIS message resolves five free amino acids and six points, at a conserved 625 active pixels'),
               (KITP, 'they are five unassembled monomers , a kit'),
               (KITP, '"generation": 6625, "total_pixels": 625')])
def _(ctx):
    D, pic, T = kitdata(ctx)['census'], ctx.picture(), ctx.frame()['T']
    pop0, popT = int(ctx.seed().sum()), int(ctx.decoded().sum())
    out = [expect_eq(T, 6625, note='product of the footer run lengths', item='generation (footer)'),
           expect_eq(D['generation'], T, item='page data: generation'),
           expect((pop0, popT, D['total_pixels']) == (625, 625, 625), f'{pop0} at generation 0, {popT} at {T}, page {D["total_pixels"]}', '625', item='active pixels'),
           expect_eq(len(pic['molecules']), 5, note='connected components of the drawn bond graph', item='molecules'),
           expect_eq(len(pic['points']), 6, item='isolated points')]
    if rd_ok(ctx):
        free = {n: (sum(1 for c in carboxyls(drawn(ctx, n)) if c[4]), sum(1 for a in amines(drawn(ctx, n)) if a[2])) for n in CHAIN}
        out.append(expect(all(v == (1, 1) for v in free.values()), {k: f'{a} α-COOH, {b} α-NH2' for k, (a, b) in free.items()},
                          'each an amino acid with free α-COOH and α-NH2 (no amide anywhere)', item='free amino acids'))
    return out


def _junction_locks(D):
    by = {m['code']: m for m in D['monomers']}
    locks = {c: [] for c in by}
    for j in D['junctions']:
        d, a = by[j['donor']], by[j['acceptor']]
        locks[j['donor']].append((d['backbone']['N'], d['backbone']['Ca'], j['donor_C'], d['backbone']['Oc']))
        keep = [h for h in a['backbone']['Hn'] if h != j['water']['acceptor_H']][0]
        locks[j['acceptor']].append((a['backbone']['C'], a['backbone']['Ca'], j['acceptor_N'], keep))
    return locks


def kit_mmff_report(ctx):
    """For each monomer of the kit page: free MMFF94 (energy, max gradient, nearest minimum, displacement) and the
    displacement when the junction rotors are held (constrained MMFF94 minimisation)."""
    def compute():
        from rdkit import Chem
        from rdkit.Chem import rdForceFieldHelpers as FFH, rdMolTransforms
        D = kitdata(ctx)
        locks, rows = _junction_locks(D), {}
        for mono in D['monomers']:
            m = site_mol(mono)
            e0, gmax, emin, dfree = mmff(m)
            mm = Chem.Mol(m)
            props = FFH.MMFFGetMoleculeProperties(mm)            # keep referenced while ff lives (RDKit points into it)
            ff = FFH.MMFFGetMoleculeForceField(mm, props)
            conf = mm.GetConformer()
            for t in locks[mono['code']]:
                ang = rdMolTransforms.GetDihedralDeg(conf, *t)
                ff.MMFFAddTorsionConstraint(*t, False, ang - 1.0, ang + 1.0, 500.0)
            x0, ec0 = conf.GetPositions(), ff.CalcEnergy()
            ff.Minimize(maxIts=5000)
            dcon = float(np.sqrt(((mm.GetConformer().GetPositions() - x0) ** 2).sum(1)).max())
            rows[mono['code']] = {'E': e0, 'gmax': gmax, 'Emin': emin, 'dfree': dfree, 'dcon': dcon, 'econ': ec0 - ff.CalcEnergy(),
                                  'locks': len(locks[mono['code']])}
        return rows
    return ctx.data('chem3d.kitmmff', compute)


@claim('kit3d.mmff94', S_KIT, 'The five monomer models are MMFF94 geometries (constrained minima, junction rotors set), the same on the kit, lab and home pages',
       quotes=[(KITP, 'Each molecule is shown with a 3D geometry from the MMFF94 force field.'),
               (KITP, 'with their carboxyl and amine rotors set for the junctions'),
               (RD, '(ChEMBL identities, MMFF94 geometries)'),
               (RD, '- **3D stage:** the five decoded monomers rendered from real MMFF94 geometry')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    K, L, I = kitdata(ctx)['monomers'], labdata(ctx)['geom']['kit'], idxdata(ctx)['kit']
    same = all(a['atoms'] == b['atoms'] == c['atoms'] and a['bonds'] == b['bonds'] == c['bonds'] for a, b, c in zip(K, L, I))
    rows = kit_mmff_report(ctx)
    out = [expect(same and [m['code'] for m in K] == [m['code'] for m in L] == [m['code'] for m in I], 'identical atoms and bonds' if same else 'differ',
                  'one set of models', item='kit page = lab = home page')]
    con = {k: f"{v['dcon']:.3f} Å, {v['econ']:.2f} kcal/mol" for k, v in rows.items()}
    ok = all(v['dcon'] < 0.05 and v['econ'] < 0.15 for v in rows.values())
    out.append(expect(ok, con, 'MMFF94 geometry', item='constrained MMFF94 minima',
                      note='MMFF94 relaxation with the junction torsions held (±1° about their present values: N–Cα–C–O of each donor, '
                           'C–Cα–N–H of each acceptor) moves no atom further and gains no more energy than this; the largest moves are the '
                           'junction O and H atoms the 1° window lets turn. Threshold 0.05 Å / 0.15 kcal/mol, against 0.3–0.6 Å and '
                           '0.35–2 kcal/mol for a free relaxation'))
    out.append(INFO('free MMFF94 (no constraint): ' + '; '.join(
        f"{k} {v['E'] - v['Emin']:.2f} kcal/mol above its nearest minimum, max gradient {v['gmax']:.1f} kcal/mol/Å, atoms move ≤ {v['dfree']:.2f} Å"
        for k, v in rows.items()) + ' (the rotors set for the junctions, as step 9 says)', item='free monomers'))
    return out


@claim('kit3d.census', S_KIT, 'Step 2: the 625-pixel census, the valence code (only one of six assignments) and the 42 heavy atoms',
       quotes=[(KITP, 'The 625-pixel census gives the exact size histogram {1:58, 3:95, 6:24, 7:6, 8:12}'),
               (KITP, 'size 6 → carbon (degree 4), 7 → nitrogen (3), 8 → oxygen (2). Only one of the 6 permutations holds.'),
               (KITP, 'size 6 → carbon (degree 4), 7 → nitrogen (3), 8 → oxygen (2).'),
               (KITP, 'Total: 42 heavy atoms — C₂₄N₆O₁₂'),
               (KITP, '"histogram": {"1": 58, "3": 95, "6": 24, "7": 6, "8": 12}, "heavy": 42, "C": 24, "N": 6, "O": 12, "H": 52, "bonds": 95, "points": 6, "stereocenters": 6, "aggregate": "C24N6O12"')])
def _(ctx):
    pic, D = ctx.picture(), kitdata(ctx)['census']
    hist = {str(k): v for k, v in sorted(pic['census'].items())}
    deg = {}
    for i, size in enumerate(pic['Z']):
        deg.setdefault(size, set()).add(sum(o for _, o in pic['nbr'][i]))
    holds = [p for p in itertools.permutations([('C', 4), ('N', 3), ('O', 2)])
             if all(deg.get(s) == {v} for s, (_, v) in zip((6, 7, 8), p))]
    n = {s: sum(1 for z in pic['Z'] if z == s) for s in (6, 7, 8)}
    agg = f'C{n[6]}N{n[7]}O{n[8]}'
    rec = {'histogram': hist, 'heavy': len(pic['Z']), 'C': n[6], 'N': n[7], 'O': n[8], 'H': len(pic['h_of']), 'bonds': len(pic['dashes']),
           'points': len(pic['points']), 'stereocenters': len(pic['centres']), 'aggregate': agg, 'generation': ctx.frame()['T'],
           'total_pixels': sum(int(k) * v for k, v in pic['census'].items())}
    return [expect_eq(hist, {'1': 58, '3': 95, '6': 24, '7': 6, '8': 12}, item='size histogram'),
            expect_eq(rec['total_pixels'], 625, item='pixels'),
            expect(len(holds) == 1 and [e for e, _ in holds[0]] == ['C', 'N', 'O'],
                   f'bond-order degree by blob size {dict((k, sorted(v)) for k, v in sorted(deg.items()))}; {len(holds)} of 6 assignments hold',
                   '6 → C (4), 7 → N (3), 8 → O (2); one of six', item='valence code'),
            expect((rec['heavy'], agg) == (42, 'C24N6O12'), f'{rec["heavy"]} heavy atoms, {agg}', '42 — C₂₄N₆O₁₂', item='heavy atoms'),
            expect_eq({k: D[k] for k in rec}, rec, item='page data "census" (also exported in the JSON)')]


@claim('kit3d.bonds', S_KIT, 'Step 3: 95 marks = 43 between heavy atoms (37 edges, 6 C=O doubles) + 52 to hydrogens; the amine on the α carbon',
       quotes=[(KITP, 'three-pixel dashes are the bonds: 43 join heavy atoms (37 edges, six of them C=O doubles , drawn as double sticks) and 52 join a hydrogen to its heavy atom (34 C–H, 12 N–H, 6 O–H)'),
               (KITP, 'Carbon degree fixes the skeletons; nitrogen at the α carbon excludes the δ/ε isomers.')])
def _(ctx):
    pic = ctx.picture()
    Z = pic['Zall']
    heavy_marks = [m for m in pic['marks'] if all(k == 'a' for k, _ in m['ends'])]
    h_marks = [m for m in pic['marks'] if sorted(k for k, _ in m['ends']) == ['a', 'd']]
    doubles = [p for p, n in pic['heavy_pairs'].items() if n == 2]
    co = all(sorted((Z[a], Z[b])) == [6, 8] for a, b in doubles)
    byel = {'C': 0, 'N': 0, 'O': 0}
    for d, a in pic['h_of'].items():
        byel[ELEMENT[Z[a]]] += 1
    out = [expect_eq(len(pic['dashes']), 95, item='three-pixel marks'),
           expect((len(heavy_marks), len(pic['heavy_pairs']), len(doubles), co) == (43, 37, 6, True),
                  f'{len(heavy_marks)} marks on {len(pic["heavy_pairs"])} atom pairs, {len(doubles)} pairs drawn twice' + (' (all C–O)' if co else ''),
                  '43 marks, 37 edges, 6 C=O doubles', item='between heavy atoms'),
           expect((len(h_marks), byel) == (52, {'C': 34, 'N': 12, 'O': 6}), f'{len(h_marks)} marks: {byel}', '52: 34 C–H, 12 N–H, 6 O–H', item='to hydrogens')]
    dbl3d = [(m['code'], m['atoms'][b['a']]['el'] + m['atoms'][b['b']]['el']) for m in kitdata(ctx)['monomers'] for b in m['bonds'] if b['order'] == 2]
    out.append(expect(len(dbl3d) == 6 and all(sorted(e) == ['C', 'O'] for _, e in dbl3d), f'{len(dbl3d)} order-2 bonds in the 3D data: ' + ', '.join(c for c, _ in dbl3d),
                      'six C=O, drawn as double sticks', item='3D models'))
    if rd_ok(ctx):
        from rdkit import Chem
        alpha = Chem.MolFromSmarts('[NX3;H2][CX4][CX3](=O)[OX2H1]')
        ok = {n: drawn(ctx, n).HasSubstructMatch(alpha) for n in CHAIN}
        out.append(expect(all(ok.values()), ok, 'N on the α carbon in every molecule', item='α-nitrogen'))
        out.append(expect(can('NCCCCC(=O)O', False) != drawn_const(ctx, 'Nva') and can('NCCCCCC(=O)O', False) != drawn_const(ctx, 'Nle'),
                          f"Nva {drawn_const(ctx, 'Nva')}, Nle {drawn_const(ctx, 'Nle')}", 'not 5-aminopentanoic / 6-aminohexanoic acid', item='δ/ε isomers excluded'))
    return out


@claim('kit3d.hydrogens', S_KIT, 'Step 4: 34 C–H + 12 N–H + 6 O–H = 52, the inventory of the five formulae; 6 COOH and 6 NH2 intact',
       quotes=[(KITP, '34 C–H, 12 N–H, 6 O–H = 52'), (KITP, 'the exact inventory of the five formulae'),
               (KITP, 'The 6 carboxyls and 6 amino groups are whole: no water removed'), (KITP, 'Hydrogens (52)'),
               (KITP, '4 · The 52 intact hydrogens')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    from rdkit import Chem
    D = kitdata(ctx)
    inv = {'C': 0, 'N': 0, 'O': 0}
    for mono in D['monomers']:                      # from the formulae alone: the constitution SMILES, hydrogens made explicit
        m = Chem.AddHs(Chem.MolFromSmiles(mono['smiles']))
        for a in m.GetAtoms():
            if a.GetSymbol() == 'H':
                inv[a.GetNeighbors()[0].GetSymbol()] += 1
    form_h = sum(hill_counts(m['formula'])['H'] for m in D['monomers'])
    drawn_inv = {'C': 0, 'N': 0, 'O': 0}
    for d, a in ctx.picture()['h_of'].items():
        drawn_inv[ELEMENT[ctx.picture()['Zall'][a]]] += 1
    cooh = sum(len(carboxyls(drawn(ctx, n))) for n in CHAIN)
    nh2 = sum(len(amines(drawn(ctx, n))) for n in CHAIN)
    h3d = sum(1 for m in D['monomers'] for a in m['atoms'] if a['el'] == 'H')
    return [expect_eq(inv, {'C': 34, 'N': 12, 'O': 6}, note='hydrogens implied by the five constitutions', item='formulae'),
            expect_eq(drawn_inv, inv, note='hydrogen dots by the atom their mark reaches', item='drawing'),
            expect_eq((form_h, h3d), (52, 52), note='H in the five formulae; H atoms of the 3D models', item='52'),
            expect_eq((cooh, nh2), (6, 6), note='COOH and NH2 groups of the drawn molecules', item='carboxyls, amines')]


@claim('kit3d.identities', S_KIT, 'Step 5: the five formulae, the +CH2 ladder, mAsp branched with 2 COOH, Dab with 2 NH2, and the names',
       quotes=[(KITP, 'Forced by the graph: Abu C₄H₉NO₂, Nva C₅H₁₁NO₂, Nle C₆H₁₃NO₂ (the +CH₂ ladder), mAsp C₅H₉NO₄ (branched, 2 COOH), Dab C₄H₁₀N₂O₂ (2 NH₂).'),
               (KITP, "const ENAMES = { Abu:'2-aminobutyric acid', Nva:'norvaline', Nle:'norleucine',"),
               (KITP, "mAsp:'3-methylaspartic acid', Dab:'2,4-diaminobutyric acid' };"),
               (RD, '| Abu | 2-aminobutyric acid | C₄H₉NO₂ | 1 |'), (RD, '| Nva | norvaline | C₅H₁₁NO₂ | 1 |'),
               (RD, '| Nle | norleucine | C₆H₁₃NO₂ | 1 |'), (RD, '| mAsp | 3-methylaspartic acid | C₅H₉NO₄ | 2 |'),
               (RD, '| Dab | 2,4-diaminobutyric acid | C₄H₁₀N₂O₂ | 1 |')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    pic, D, K = ctx.picture(), kitdata(ctx), kit_consts(ctx)
    text = {'Abu': 'C₄H₉NO₂', 'Nva': 'C₅H₁₁NO₂', 'Nle': 'C₆H₁₃NO₂', 'mAsp': 'C₅H₉NO₄', 'Dab': 'C₄H₁₀N₂O₂'}
    form = {m['name']: m['formula'] for m in pic['molecules']}
    out = [expect({k: sub_digits(form[k]) for k in text} == text and all(m['formula'] == form[m['code']] for m in D['monomers']),
                  {k: form[k] for k in CHAIN}, 'step 5 and page data', item='formulae')]
    c = {k: hill_counts(form[k]) for k in CHAIN}
    out.append(expect((c['Nva']['C'] - c['Abu']['C'], c['Nva']['H'] - c['Abu']['H'], c['Nle']['C'] - c['Nva']['C'], c['Nle']['H'] - c['Nva']['H']) == (1, 2, 1, 2),
                      'Abu → Nva → Nle: +CH2, +CH2', '+CH₂ ladder', item='ladder'))
    branched = lambda m: any(sum(1 for n in a.GetNeighbors() if n.GetSymbol() == 'C') >= 3 for a in m.GetAtoms() if a.GetSymbol() == 'C')
    out.append(expect(branched(drawn(ctx, 'mAsp')) and len(carboxyls(drawn(ctx, 'mAsp'))) == 2 and len(amines(drawn(ctx, 'Dab'))) == 2
                      and not any(branched(drawn(ctx, n)) for n in ('Abu', 'Nva', 'Nle', 'Dab')),
                      'mAsp branched with 2 COOH; Dab 2 NH2; the others unbranched', 'as stated', item='mAsp, Dab'))
    names = dict(K['ENAMES'])                                   # the names the page shows (step 5, labels, exports)
    readme = {}
    for line in ctx.src(RD).split('\n'):                        # the README table: | Code | Name | Formula | Stereocenters | Origin |
        cells = [c.strip() for c in line.strip().strip('|').split('|')]
        if len(cells) == 5 and cells[0] in CHAIN:
            readme[cells[0]] = cells[1]
    data = {m['code']: m['name'] for m in D['monomers']}
    ok = {k: can(NAME_SMILES[names[k]], False) == drawn_const(ctx, k) and names[k] == readme.get(k) == data[k] for k in CHAIN}
    out.append(expect(all(ok.values()), {k: names[k] for k in CHAIN}, 'names = drawn constitutions (IUPAC meaning)', item='names'))
    centres = {k: len(chiral_centres(drawn(ctx, k))) for k in CHAIN}
    out.append(expect_eq(centres, {'Abu': 1, 'Nva': 1, 'Nle': 1, 'mAsp': 2, 'Dab': 1}, note='RDKit stereocentres of the drawn graphs', item='README table: stereocenters'))
    return out


def refs_js(ctx):
    """The data of asis-refs.js, parsed from its source (no JavaScript is run)."""
    def load():
        src = ctx.src(RJS)
        return {'REFS': js_object(src, r'var REFS\s*=\s*'), 'MONOMERS': js_object(src, r'var MONOMERS\s*=\s*'),
                'GROUPS': js_object(src, r'var GROUPS\s*=\s*'), 'ABIOTIC_LABEL': js_object(src, r'var ABIOTIC_LABEL\s*=\s*'),
                'API': js_object(src, r'global\.ASIS_REFS\s*=\s*')}
    return ctx.data('chem3d.refsjs', load)


def literature_support(ctx):
    """Which statements of the pages are backed by a citation attached in asis-refs.js (content not recomputable)."""
    M = refs_js(ctx)['MONOMERS']
    cited = lambda code, rid: rid in M[code]['refs']
    meteoritic = ('kvenvolden1970', 'kvenvolden1971', 'pizzarello2000', 'engel1997', 'pizzarello1991', 'koga2017', 'meierhenrich2004', 'georgiou2018')
    return [('each of the five has a meteoritic citation', all(any(cited(c, r) for r in meteoritic) for c in CHAIN)),
            ('spark discharge: Abu, Nva, Nle, Dab cite Ring et al. 1972; mAsp does not', all(cited(c, 'ring1972') for c in ('Abu', 'Nva', 'Nle', 'Dab')) and not cited('mAsp', 'ring1972')),
            ('Dab in Murchison: Meierhenrich et al. 2004', cited('Dab', 'meierhenrich2004')),
            ('Dab made by cyanobacteria: Manolidi 2019 / Zhang 2020', cited('Dab', 'manolidi2019') and cited('Dab', 'zhang2020')),
            ('L-threo is the glutamate-mutase isomer: Wetmore 2001, Madhavapeddi 2001', cited('mAsp', 'wetmore2001') and cited('mAsp', 'madhavapeddi2001')),
            ('mAsp listed among meteoritic amino acids: Georgiou 2018', cited('mAsp', 'georgiou2018'))]


def erythro_check(ctx):
    pic = ctx.picture()
    K, W = config_name(pic, 'mAsp', 'K'), config_name(pic, 'mAsp', 'W')
    rel = lambda n: 'threo' if len(set(re.findall(r'[23]([RS])', n))) == 1 else 'erythro'   # L-threo = (2S,3S), like descriptors
    return K, W, rel(K) == rel(W) == 'erythro' and '(2S,3S)-mAsp' not in (K, W)


@claim('kit3d.origins', S_KIT, 'Step 5: non-proteinogenic; Dab a BMAA isomer; mAsp drawn erythro, not L-threo; origins cited; references on the home page',
       quotes=[(KITP, 'All non-proteinogenic, and all five listed among meteoritic amino acids.'),
               (KITP, 'with Dab they are spark-discharge products (Miller–Urey), and Dab was found in Murchison (it is also cyanobacterial, a BMAA isomer).'),
               (KITP, 'is drawn as the erythro isomer, not the L- threo glutamate-mutase metabolite.'),
               (KITP, 'Identities in ChEMBL; refs on the home page.')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    from rdkit import Chem
    prot = {can(s, False) for s in PROTEINOGENIC}
    hits = [k for k in CHAIN if drawn_const(ctx, k) in prot]
    bmaa = Chem.AddHs(Chem.MolFromSmiles('CNCC(N)C(=O)O'))
    K, W, ery = erythro_check(ctx)
    lit = literature_support(ctx)
    M = refs_js(ctx)['MONOMERS']
    idx = ctx.src(IDXP)
    out = [expect(not hits, hits or 'none of the 22 (20 standard, Sec, Pyl)', 'all non-proteinogenic', item='non-proteinogenic'),
           expect(hill(bmaa) == hill(drawn(ctx, 'Dab')) and const_smiles(bmaa) != drawn_const(ctx, 'Dab'),
                  f"BMAA {hill(bmaa)} {const_smiles(bmaa)}; Dab {hill(drawn(ctx, 'Dab'))} {drawn_const(ctx, 'Dab')}", 'isomers', item='Dab / BMAA'),
           expect(ery, f'{K} (reading K) or {W} (reading W): erythro either way', 'erythro, not L-threo (2S,3S)', item='mAsp erythro'),
           INFO('literature, not recomputable offline; the citations attached in asis-refs.js: ' + '; '.join(f'{t}: {"yes" if ok else "NO"}' for t, ok in lit), item='literature'),
           expect(all(M[c]['chembl'].get('drawn') for c in CHAIN), {c: M[c]['chembl'].get('drawn') for c in CHAIN}, 'a ChEMBL record per monomer', item='identities in ChEMBL'),
           expect('asis-refs.js' in idx and re.search(r'id=["\']refBlock', idx) is not None and 'ASIS_REFS.sectionHTML()' in idx,
                  'index.html loads asis-refs.js and renders ASIS_REFS.sectionHTML() into #refBlock', 'refs on the home page', item='home page references')]
    if not all(ok for _, ok in lit):
        out.append(FAIL([t for t, ok in lit if not ok], 'cited', item='citations missing'))
    return out


def assemblies(ctx):
    """(bonds, components, heavy, O, H) of the drawn kit joined by k α-amide bonds along the chain (k = 0..4) and the ring."""
    def compute():
        rows = []
        for k in range(0, 5):
            m = drawn_chain(ctx, None, links=[(i, i + 1) for i in range(k)])
            rows.append((k, m))
        rows.append(('ring', drawn_chain(ctx, None, cyclic=True)))
        out = []
        from rdkit import Chem
        for k, m in rows:
            c = hill_counts(hill(m))
            out.append({'bonds': 5 if k == 'ring' else k, 'name': 'cyclic' if k == 'ring' else f'{k} bond(s)', 'components': len(Chem.GetMolFrags(m)),
                        'C': c.get('C', 0), 'N': c.get('N', 0), 'O': c.get('O', 0), 'H': c.get('H', 0),
                        'heavy': c.get('C', 0) + c.get('N', 0) + c.get('O', 0), 'formula': hill(m)})
        return out
    return ctx.data('chem3d.assemblies', compute)


@claim('kit3d.kit-vs-peptide', S_KIT, 'Step 6: each amide costs one water; 5 molecules, 12 O, 52 H intact; a pentapeptide has 8 O / 44 H; only the kit matches',
       quotes=[(KITP, 'each amide removes one water (−1 O, −2 H) and fuses two components.'), (KITP, 'The decode shows 5 disjoint molecules'),
               (KITP, 'A pentapeptide would have only 8 O / 44 H. Only the free-monomer reading matches all four counts.'),
               (RD, 'is settled by the census (12 O / 52 H intact vs 8 O / 44 H for a linear'),
               (RD, 'pentapeptide). The kit is the zero-water maximum-composition fixed point.')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    from rdkit import Chem
    rows = assemblies(ctx)
    kit = rows[0]
    decode = (kit['components'], kit['heavy'], kit['O'], kit['H'])
    steps = [(b['components'] - a['components'], b['O'] - a['O'], b['H'] - a['H']) for a, b in zip(rows[:4], rows[1:5])]
    pep = hill_counts(hill(Chem.AddHs(Chem.MolFromSmiles(kitdata(ctx)['peptide_smiles']))))
    match = [r['name'] for r in rows if (r['components'], r['heavy'], r['O'], r['H']) == decode]
    return [expect_eq(decode, (5, 42, 12, 52), item='decode: molecules, heavy atoms, O, H'),
            expect(all(s == (-1, -1, -2) for s in steps), steps, 'each amide: one component fewer, −1 O, −2 H', item='condensation'),
            expect((pep['O'], pep['H'], rows[4]['O'], rows[4]['H']) == (8, 44, 8, 44), f"page peptide {pep}; drawn chain {rows[4]['formula']}", '8 O / 44 H', item='pentapeptide'),
            expect(match == ['0 bond(s)'], match, 'only the free kit', item='states matching all four counts'),
            expect(all(r['O'] < kit['O'] and r['H'] < kit['H'] for r in rows[1:]), 'every assembly has fewer O and H than the kit', 'zero-water maximum composition', item='fixed point')]


@claim('kit3d.points', S_KIT, 'Step 7: six points near the pairwise midpoints (13.5 px on average) mark the path Abu–Nva–mAsp–Dab–Nle (4 bonds, no direction)',
       quotes=[(KITP, 'sit near the pairwise midpoints of molecules (13.5 px away on average).'),
               (KITP, 'They trace the path Abu–Nva–mAsp–Dab–Nle — a topology, not a direction'),
               (KITP, 'nor which of the two carboxyls of mAsp and the two amines of Dab react.'), (KITP, '6 assembly points'),
               (KITP, '"chain": ["Abu", "Nva", "mAsp", "Dab", "Nle"]'), (KITP, '"assembly_points": [{"y": 59.0, "x": 110.0}')])
def _(ctx):
    pic, D = ctx.picture(), kitdata(ctx)
    res = {}
    for label, cen in (('molecule pixels', mol_pixel_centroids(pic)), ('heavy atoms', pic['centroid'])):
        d = []
        for r in pic['points']:
            a, b = r['gap'].split('-')
            d.append(math.hypot(r['x'] - (cen[a][0] + cen[b][0]) / 2, r['y'] - (cen[a][1] + cen[b][1]) / 2))
        res[label] = (float(np.mean(d)), [round(x, 1) for x in d])
    path = path_from_gaps(pic)
    pts = sorted((float(r['x']), float(r['y'])) for r in pic['points'])
    out = [expect_rounds_to(res['molecule pixels'][0], '13.5', item='mean distance to the pair midpoint',
                            note=f"midpoints of the centroids of each molecule's pixels; per point {res['molecule pixels'][1]} px"),
           INFO(f"with heavy-atom centroids instead: {res['heavy atoms'][0]:.2f} px", item='other centroid'),
           expect(path == CHAIN and len(pic['gaps']) == 4, '–'.join(path or []) + f', {len(pic["gaps"])} linked pairs', 'Abu–Nva–mAsp–Dab–Nle, four bonds', item='path'),
           expect(D['chain'] == D['assembly_path'] == CHAIN, D['chain'], 'page data chain', item='page data: chain'),
           expect_eq(sorted((p['x'], p['y']) for p in D['assembly_points']), pts, item='page data: the six points')]
    if rd_ok(ctx):
        out.append(expect((len(carboxyls(drawn(ctx, 'mAsp'))), len(amines(drawn(ctx, 'Dab')))) == (2, 2),
                          '2 COOH on mAsp, 2 NH2 on Dab', 'which carboxyl / amine reacts is open', item='mAsp, Dab'))
    return out


def hamiltonian_paths(pic):
    names = [m['name'] for m in pic['molecules']]
    cen = pic['centroid']
    pts = np.array([(r['x'], r['y']) for r in pic['points']], float)
    rows, seen = [], set()
    for p in itertools.permutations(names):
        if p[::-1] in seen:
            continue
        seen.add(p)
        r = 0.0
        for a, b in zip(p, p[1:]):
            mid = np.array([(cen[a][0] + cen[b][0]) / 2, (cen[a][1] + cen[b][1]) / 2])
            r += float(np.sqrt(((pts - mid) ** 2).sum(1)).min())
        rows.append((r, p))
    rows.sort()
    return rows


@claim('kit3d.hamiltonian', S_KIT, 'README: the decoded order is the best of the 60 Hamiltonian paths (residual 40.3 px vs 67.8); p ≈ 0.0014',
       quotes=[(RD, 'is the best-of-60 Hamiltonian path (residual 40.3'),
               (RD, 'px vs 67.8 for the runner-up; six points near pairwise midpoints, p ≈ 0.0014).')])
def _(ctx):
    pic = ctx.picture()
    rows = hamiltonian_paths(pic)
    best, second = rows[0], rows[1]
    best_path = list(best[1]) if best[1][0] == 'Abu' else list(best[1][::-1])
    out = [expect_eq(len(rows), 60, note='undirected orderings of five molecules', item='paths'),
           expect(best_path == CHAIN, '–'.join(best_path), 'Abu–Nva–mAsp–Dab–Nle', item='best path',
                  note='residual of a path: sum over its 4 links of the distance from the midpoint of the two heavy-atom centroids to the nearest of the six points'),
           expect_rounds_to(best[0], '40.3', item='best residual'),
           expect_rounds_to(second[0], '67.8', item='runner-up residual', note='runner-up ' + '–'.join(second[1]))]
    # chance of so good a best path for six points thrown at random over the 256 × 256 field (the site does not state its null)
    cen = pic['centroid']
    names = [m['name'] for m in pic['molecules']]
    pairs = sorted({tuple(sorted((a, b))) for _, p in rows for a, b in zip(p, p[1:])})
    mids = np.array([((cen[a][0] + cen[b][0]) / 2, (cen[a][1] + cen[b][1]) / 2) for a, b in pairs])
    E = np.array([[pairs.index(tuple(sorted((a, b)))) for a, b in zip(p, p[1:])] for _, p in rows])
    rng = np.random.default_rng(6625)
    n, hits = 200000, 0
    for _ in range(4):
        P = rng.uniform(0, 256, size=(n // 4, 6, 2))
        dmin = np.sqrt(((P[:, :, None, :] - mids[None, None]) ** 2).sum(-1)).min(1)
        hits += int((dmin[:, E].sum(-1).min(1) <= best[0] + 1e-9).sum())
    p = hits / n
    se = math.sqrt(p * (1 - p) / n)
    st = PASS if abs(p / 0.0014 - 1) <= 0.1 else WARN
    out.append(st(round(p, 5), 'p ≈ 0.0014', item='p-value',
                  note=f'six points uniform over the field, {n} draws: best residual ≤ {best[0]:.1f} px in {hits} (p = {p:.4f} ± {se:.4f}); '
                       'the null model behind 0.0014 is not stated; isolated-pixel or integer-pixel nulls give 0.0010–0.0011 as well'))
    return out


@claim('kit3d.stereo', S_KIT, 'Step 8: six stereocentres (one each, two in mAsp); twelve bent marks, two per centre, leave one mirror pair of 64',
       quotes=[(KITP, 'stereocenters (one each in Abu/Nva/Nle/Dab, two in mAsp), ringed in pink.'),
               (KITP, 'twelve bent bond marks , two per center, fix each center relative to the others and leave one mirror pair out of 64 stereoisomers'),
               (KITP, 'Stereocenter rings (6)'), (KITP, '"stereocenters": [1, 5]')])
def _(ctx):
    pic = ctx.picture()
    out = []
    if rd_ok(ctx):
        per = {k: len(chiral_centres(drawn(ctx, k))) for k in CHAIN}
        out.append(expect_eq(per, {'Abu': 1, 'Nva': 1, 'mAsp': 2, 'Dab': 1, 'Nle': 1}, note='RDKit, drawn graphs', item='stereocentres'))
        data = {m['code']: (sorted(m['stereocenters']), chiral_centres(site_mol(m))) for m in kitdata(ctx)['monomers']}
        out.append(expect(all(a == b for a, b in data.values()) and sum(len(a) for a, _ in data.values()) == 6,
                          {k: v[0] for k, v in data.items()}, 'RDKit centres of the 3D models; 6 rings', item='page data stereocenters'))
    bent = [m for m in pic['marks'] if m['bent']]
    per_centre = [len(c['glyphs']) for c in pic['centres']]
    mirror = all(c['label_K'] != c['label_W'] for c in pic['centres'])
    out += [expect((len(bent), per_centre, pic['stray_bent']) == (12, [2] * 6, 0), f'{len(bent)} bent marks, per centre {per_centre}, {pic["stray_bent"]} elsewhere',
                   'twelve, two per centre', item='bent marks'),
            expect(mirror and 2 ** len(pic['centres']) == 64, f'2^{len(pic["centres"])} = {2 ** len(pic["centres"])}; the two depth readings give opposite labels at all six centres',
                   'one mirror pair of 64', item='mirror pair')]
    return out


def kit_assembled(ctx):
    """The pentapeptide of step 9 (export coordinates) and its RDKit molecule (None, with the reason, if it is not a valid molecule)."""
    def compute():
        rec = kit_scene(ctx, True, False)[0]
        try:
            return rec, scene_mol(rec), ''
        except Exception as e:                      # e.g. a junction on the wrong atom leaves a pentavalent N
            return rec, None, f'{type(e).__name__}: {e}'
    return ctx.data('chem3d.kitpep', compute)


@claim('kit3d.assembly', S_KIT, 'Step 9: four peptide bonds along the chain, four waters out, C–N 1.33–1.38 Å, monomers superposed on the MMFF94 pentapeptide',
       quotes=[(KITP, 'form 4 peptide bonds along Abu–Nva–mAsp–Dab–Nle'), (KITP, 'Each bond expels one water'),
               (KITP, 'Drag the slider: watch the 4 H₂O leave and the census shift from kit to peptide.'), (KITP, '/ 4 H₂O'),
               (KITP, 'superposed on the MMFF94 pentapeptide; peptide bonds 1.33–1.38 Å.'),
               (KITP, 'kit C₂₄N₆O₁₂ · 52 H'), (KITP, 'peptide C₂₄N₆O₈ · 44 H')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    from rdkit import Chem
    D = kitdata(ctx)
    by = kit_by_code(ctx)
    J = D['junctions']
    order_ok = [(j['donor'], j['acceptor']) for j in J] == list(zip(CHAIN, CHAIN[1:]))
    # the leaving atoms: OH of the donor's α-carboxyl, its H, one H of the acceptor's α-amine
    roles = []
    for j in J:
        d, a = site_mol(by[j['donor']]), site_mol(by[j['acceptor']])
        c, _, oh, hoh, alpha = next(x for x in carboxyls(d) if x[0] == j['donor_C'])
        n, hs, alpha_n = next(x for x in amines(a) if x[0] == j['acceptor_N'])
        roles.append(alpha and alpha_n and (j['water']['donor_O'], j['water']['donor_H']) == (oh, hoh) and j['water']['acceptor_H'] in hs)
    rec, pep, err = kit_assembled(ctx)
    if pep is None:
        return FAIL(err, 'a pentapeptide', note='the assembled model (junction atoms of the page data) is not a valid molecule')
    X = np.array([[a['x'], a['y'], a['z']] for a in rec['atoms']])
    cn = [float(np.linalg.norm(X[rec['index'][j['donor']][j['donor_C']]] - X[rec['index'][j['acceptor']][j['acceptor_N']]])) for j in J]
    c = hill_counts(hill(pep))
    out = [expect(order_ok and all(roles), f"{len(J)} junctions {' → '.join([J[0]['donor']] + [j['acceptor'] for j in J])}; leaving atoms = OH of the α-carboxyl + 1 H of the α-amine: {all(roles)}",
                  '4 bonds along Abu–Nva–mAsp–Dab–Nle, one water each', item='junctions'),
           expect((round(min(cn), 2), round(max(cn), 2)) == (1.33, 1.38), [round(x, 4) for x in cn], '1.33–1.38 Å', item='C–N peptide bonds (export and screen)'),
           expect((hill(pep), len(Chem.GetMolFrags(pep)), c['O'], c['H']) == ('C24H44N6O8', 1, 8, 44),
                  f'{hill(pep)}, {len(Chem.GetMolFrags(pep))} component', 'C₂₄N₆O₈ · 44 H after 4 H₂O (kit C₂₄N₆O₁₂ · 52 H)', item='census after assembly')]
    # the enantiomer as drawn on screen (z -> -z of atoms, quaternion (-x, -y, z, w), translation (x, y, -z)) is the mirror of the assembly
    dev = 0.0
    for m in D['monomers']:
        q, t = m['assembly']['quat'], m['assembly']['t']
        for a in m['atoms']:
            p = np.add(qrot(q, (a['x'], a['y'], a['z'])), t)
            pm = np.add(qrot((-q[0], -q[1], q[2], q[3]), (a['x'], a['y'], -a['z'])), (t[0], t[1], -t[2]))
            dev = max(dev, float(np.linalg.norm(pm - p * np.array([1, 1, -1]))))
    out.append(expect(dev < 1e-9, f'largest deviation {dev:.1e} Å', 'mirror of the whole assembly (C–N unchanged)', item='enantiomer of the assembly'))
    # superposition on the MMFF94 pentapeptide (index.html / lab "linear"): per residue N, Cα, C' as placed
    lin = site_mol(idxdata(ctx)['linear'])
    heavy = [a.GetIdx() for a in pep.GetAtoms() if a.GetAtomicNum() > 1]
    match = Chem.RemoveHs(lin).GetSubstructMatches(Chem.RemoveHs(pep), uniquify=False)
    lin_heavy = [a.GetIdx() for a in lin.GetAtoms() if a.GetAtomicNum() > 1]
    Y = lin.GetConformer().GetPositions()
    if len(match) != 1:
        out.append(FAIL(f'{len(match)} heavy-atom matches', 'one', item='same constitution as the MMFF94 pentapeptide'))
        return out
    to_lin = {heavy[k]: lin_heavy[v] for k, v in enumerate(match[0])}
    bb, side = {}, {}
    for code in CHAIN:
        b = by[code]['backbone']
        ids = [rec['index'][code][b[k]] for k in ('N', 'Ca', 'C')]
        bb[code] = rms(X[ids], Y[[to_lin[i] for i in ids]])
        hv = [rec['index'][code][i] for i, a in enumerate(by[code]['atoms']) if a['el'] != 'H' and i in rec['index'][code]]
        side[code] = rms(X[hv], Y[[to_lin[i] for i in hv]])
    e0, gmax, emin, dmax = mmff(lin)
    out.append(expect(max(bb.values()) < 0.1 and dmax < 0.01, {k: round(v, 3) for k, v in bb.items()}, 'superposed', item='on the MMFF94 pentapeptide',
                      note=f'rms (Å) of N, Cα, C′ of each placed monomer against its residue in the MMFF94 linear pentapeptide of index.html / the lab '
                           f'(an MMFF94 minimum: re-minimisation moves no atom more than {dmax:.3f} Å); all heavy atoms: '
                           + ', '.join(f'{k} {v:.2f}' for k, v in side.items()) + ' Å (side chains keep the free-monomer conformations)'))
    # junction geometry as built (rigid bodies): angles O=C–N and closest contacts
    angs = []
    for j in J:
        d = by[j['donor']]
        cc, oo, nn = (X[rec['index'][j['donor']][d['backbone']['C']]], X[rec['index'][j['donor']][d['backbone']['Oc']]],
                      X[rec['index'][j['acceptor']][j['acceptor_N']]])
        v1, v2 = oo - cc, nn - cc
        angs.append(round(math.degrees(math.acos(np.dot(v1, v2) / np.linalg.norm(v1) / np.linalg.norm(v2))), 1))
    topo = Chem.GetDistanceMatrix(pep)
    dd = np.linalg.norm(X[:, None] - X[None], axis=-1)
    far = [(dd[i, k], i, k) for i in range(len(X)) for k in range(i + 1, len(X)) if topo[i, k] >= 3]
    near = min(far)
    out.append(INFO(f'O=C–N angles at the four junctions {angs}° (about 123° in a relaxed peptide; the monomers are placed as rigid bodies); '
                    f'closest atoms three or more bonds apart: {near[0]:.2f} Å ({rec["atoms"][near[1]]["el"]}–{rec["atoms"][near[2]]["el"]})', item='junction geometry'))
    return out


@claim('kit3d.chirality', S_KIT, 'Step 10: the models are (S)×4 and (2S,3R)-mAsp, the reading with each hydrogen toward the viewer; the mirror is the other reading',
       quotes=[(KITP, 'The models start as (S)-Abu, (S)-Nva, (S)-Nle, (S)-Dab, (2S,3R)-mAsp, the reading with each hydrogen toward the viewer; the enantiomer is the other member of the pair.'),
               (KITP, 'so only the global flip is compatible with it, not a flip of one center alone.')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    pic = ctx.picture()
    labels = {}
    for z, tag in ((1.0, 'models'), (-1.0, 'enantiomer')):
        names = []
        for code in CHAIN:
            m = kit_by_code(ctx)[code]
            mm, _ = stereo3d(site_mol(m, z))
            lab = cip(mm)
            ca = m['backbone']['Ca']
            if code == 'mAsp':
                c3 = next(s for s in m['stereocenters'] if s != ca)
                names.append(f'(2{lab[ca]},3{lab[c3]})-mAsp')
            else:
                names.append(f'({lab[ca]})-{code}')
        labels[tag] = names
    K = [config_name(pic, n, 'K') for n in CHAIN]
    W = [config_name(pic, n, 'W') for n in CHAIN]
    h_front = [(c['mol'], g['element']) for c in pic['centres'] for g in c['glyphs'] if g['element'] == 'H' and not g['apex_at_centre']]
    h_marked = [(c['mol'], g['element']) for c in pic['centres'] for g in c['glyphs'] if g['element'] == 'H']
    single_flips = 0
    for i in range(6):
        cfg = [c['label_K'] for c in pic['centres']]
        cfg[i] = 'R' if cfg[i] == 'S' else 'S'
        single_flips += cfg in ([c['label_K'] for c in pic['centres']], [c['label_W'] for c in pic['centres']])
    return [expect(labels['models'] == K and labels['models'] == ['(S)-Abu', '(S)-Nva', '(2S,3R)-mAsp', '(S)-Dab', '(S)-Nle'],
                   ', '.join(labels['models']), 'reading K (single pixel nearer)', item='CIP of the 3D models'),
            expect(len(h_front) == len(h_marked) == 6, f'reading K puts all {len(h_front)} marked hydrogens in front', 'each hydrogen toward the viewer', item='the reading'),
            expect(labels['enantiomer'] == W, ', '.join(labels['enantiomer']), 'reading W', item='enantiomer (z → −z)'),
            expect(single_flips == 0, f'{single_flips} of 6 single-centre flips give a configuration either reading allows', 'only the global flip', item='single flips')]


@claim('kit3d.models', S_KIT, 'The embedded monomers are the drawn molecules; their isomeric SMILES are the stereo of their coordinates and of reading K (mirror: W)',
       quotes=[(KITP, '"smiles_iso": "CC[C@H](N)C(=O)O", "smiles_iso_mirror": "CC[C@@H](N)C(=O)O"'),
               (KITP, '"name": "3-methylaspartic acid", "smiles": "CC(C(=O)O)C(N)C(=O)O", "formula": "C5H9NO4"')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    out = []
    for code in CHAIN:
        m = kit_by_code(ctx)[code]
        mol = site_mol(m)
        _, s3d = stereo3d(mol)
        _, s3m = stereo3d(site_mol(m, -1.0))
        cnt = {e: sum(1 for a in m['atoms'] if a['el'] == e) for e in 'CNOH'}
        checks = {'same graph as the drawing (all H)': isomorphic(mol, drawn(ctx, code)),
                  'constitution SMILES': can(m['smiles'], False) == drawn_const(ctx, code),
                  'formula and counts': m['formula'] == hill(mol) and cnt == m['counts'],
                  'smiles_iso = stereo of the coordinates': can(m['smiles_iso']) == s3d,
                  '= reading K of the drawing': s3d == drawn_iso(ctx, code, 'K'),
                  'smiles_iso_mirror = z-reflected coordinates = reading W': can(m['smiles_iso_mirror']) == s3m == drawn_iso(ctx, code, 'W')}
        bad = [k for k, v in checks.items() if not v]
        out.append(expect(not bad, s3d if not bad else 'fails: ' + '; '.join(bad), m['smiles_iso'], item=code))
    return out


@claim('kit3d.roles', S_KIT, 'Page data: backbone atoms, wedge hydrogens, stereocentres, junction atoms and the α/β labels of the step-10 buttons',
       quotes=[(KITP, '"backbone": {"N": 6, "Ca": 5, "C": 7, "Oc": 8, "Oh": 9, "Hoh": 18, "Hn": [16, 17]}'), (KITP, '"wedge": {"1": 13, "5": 15}'),
               (KITP, "s===m.backbone.Ca?'α':'β'")])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    out = []
    buttons = []
    for code in [m['code'] for m in kitdata(ctx)['monomers']]:
        m = kit_by_code(ctx)[code]
        mol, b = site_mol(m), m['backbone']
        acid = next((x for x in carboxyls(mol) if x[0] == b['C']), None)
        amine = next((x for x in amines(mol) if x[0] == b['N']), None)
        ok = {'α-carboxyl C, =O, OH, H': acid is not None and acid[4] and (acid[1], acid[2], acid[3]) == (b['Oc'], b['Oh'], b['Hoh']),
              'α-amine N and its two H': amine is not None and amine[2] and sorted(amine[1]) == sorted(b['Hn']),
              'Cα carries N and the α-carboxyl': b['Ca'] in neighbours(mol, b['N']) and b['Ca'] in neighbours(mol, b['C']),
              'stereocentres': sorted(m['stereocenters']) == chiral_centres(mol),
              'wedge = the H on each centre': all(el(mol, m['wedge'][str(s)]) == 'H' and m['wedge'][str(s)] in neighbours(mol, s) for s in m['stereocenters'])}
        for s in m['stereocenters']:
            label = 'α' if s == b['Ca'] else 'β'
            truth = 'α' if any(el(mol, n) == 'N' for n in neighbours(mol, s)) else ('β' if b['Ca'] in neighbours(mol, s) else '?')
            buttons.append((f'{code}·{label}', truth == label))
        bad = [k for k, v in ok.items() if not v]
        out.append(expect(not bad, 'consistent' if not bad else 'fails: ' + '; '.join(bad), 'backbone, stereocentres, wedges', item=code))
    J = kitdata(ctx)['junctions']
    by = kit_by_code(ctx)
    jok = all(j['donor_C'] == by[j['donor']]['backbone']['C'] and j['acceptor_N'] == by[j['acceptor']]['backbone']['N']
              and j['water']['donor_O'] == by[j['donor']]['backbone']['Oh'] and j['water']['donor_H'] == by[j['donor']]['backbone']['Hoh']
              and j['water']['acceptor_H'] in by[j['acceptor']]['backbone']['Hn'] for j in J)
    out.append(expect(jok, f'{len(J)} junctions use the α-carboxyl C, its OH and H, and one H of the α-amine', 'junction atoms', item='junctions'))
    out.append(expect(all(ok for _, ok in buttons), ', '.join(n for n, _ in buttons), 'α = carbon bearing N, β = its neighbour', item='step-10 buttons'))
    return out


@claim('kit3d.layout', S_KIT, 'Decoded layout: the page places each molecule at its centroid in the picture; the five form a ring (no molecule inside)',
       quotes=[(KITP, 'decoded layout (ring of five)'), (KITP, '"cy": 53, "cx": 64')])
def _(ctx):
    pic = ctx.picture()
    cen = pic['centroid']
    data = {m['code']: (m['cx'], m['cy']) for m in kitdata(ctx)['monomers']}
    rounded = {k: (int(round(cen[k][0])), int(round(cen[k][1]))) for k in data}
    names = list(cen)
    hull = convex_hull([cen[n] for n in names])
    return [expect_eq(data, rounded, note='heavy-atom centroid of each drawn molecule, rounded (x = column, y = row)', item='cx, cy'),
            expect(len(hull) == 5, f'{len(hull)} of 5 centroids on the convex hull', 'ring of five', item='ring')]


@claim('kit3d.peptide', S_KIT, 'Page data: the pentapeptide is the α-linked chain Abu→Nle of the drawn monomers, C24H44N6O8, with the stereo of reading K (mirror: W)',
       quotes=[(KITP, '"peptide_formula": "C24H44N6O8"'),
               (KITP, '"peptide_smiles": "NC(CC)C(=O)NC(CCC)C(=O)NC(C(C)C(=O)O)C(=O)NC(CCN)C(=O)NC(CCCC)C(=O)O"'),
               (KITP, '"peptide_smiles_iso": "CCCC[C@H](NC(=O)[C@H](CCN)NC(=O)[C@@H](NC(=O)[C@H](CCC)NC(=O)[C@@H](N)CC)[C@@H](C)C(=O)O)C(=O)O"')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    from rdkit import Chem
    D = kitdata(ctx)
    rec, pep, err = kit_assembled(ctx)
    if pep is None:
        return FAIL(err, D['peptide_formula'], note='the assembled model (junction atoms of the page data) is not a valid molecule')
    _, s3d = stereo3d(pep)
    recm = kit_scene(ctx, True, True)[0]
    _, s3m = stereo3d(scene_mol(recm))
    return [expect_eq(can(D['peptide_smiles'], False), drawn_peptide_smiles(ctx), note='drawn molecules joined α-COOH → α-NH2 from Abu to Nle', item='constitution'),
            expect((hill(Chem.AddHs(Chem.MolFromSmiles(D['peptide_smiles']))), D['peptide_formula']) == ('C24H44N6O8', 'C24H44N6O8'),
                   hill(Chem.AddHs(Chem.MolFromSmiles(D['peptide_smiles']))), D['peptide_formula'], item='formula'),
            expect(can(D['peptide_smiles_iso']) == drawn_peptide_smiles(ctx, 'K') == s3d, s3d, 'reading K = the assembled 3D model', item='isomeric SMILES'),
            expect(can(D['peptide_smiles_iso_mirror']) == drawn_peptide_smiles(ctx, 'W') == s3m, s3m, 'reading W = the mirrored 3D model', item='mirror')]


def kit_exports(ctx):
    """All text exports of the kit page for the four states (kit or peptide, reference or mirror)."""
    def compute():
        S = kit_consts(ctx)['SIG']
        out = {}
        for peptide in (False, True):
            for mirror in (False, True):
                mols = kit_scene(ctx, peptide, mirror)
                out[(peptide, mirror)] = {'mols': mols, 'sdf': kit_sdf(mols, S), 'pdb': kit_pdb(mols, S, peptide, mirror),
                                          'xyz': kit_xyz(mols, S), 'smi': kit_smi(mols, S), 'json': kit_json(ctx, mols, peptide, mirror)}
        return out
    return ctx.data('chem3d.kitexports', compute)


def masp_config(mol):
    """'(2S,3R)'-style label of the 3-methylaspartic unit of a molecule with stereo (C2 bears N, C3 bears the methyl)."""
    lab = cip(mol)
    c2 = c3 = None
    for i in lab:
        nb = [el(mol, n) for n in neighbours(mol, i)]
        hv = [n for n in neighbours(mol, i) if el(mol, n) == 'C']
        methyl = any(el(mol, n) == 'C' and sum(1 for x in neighbours(mol, n) if el(mol, x) != 'H') == 1 for n in hv)
        if 'N' in nb and any(i2 in lab and any(el(mol, x) == 'C' and sum(1 for y in neighbours(mol, x) if el(mol, y) != 'H') == 1 for x in neighbours(mol, i2)) for i2 in hv):
            c2 = i
        if methyl and 'N' not in nb:
            c3 = i
    return None if c2 is None or c3 is None else f'(2{lab[c2]},3{lab[c3]})'


@claim('kit3d.exports', S_KIT, 'The exports (ported): SDF in 3D with formula and stereo of the coordinates, PDB residue codes and REMARK, XYZ, SMILES, JSON',
       quotes=[(KITP, 'Structure — MOL/SDF'), (KITP, 'Structure — PDB'), (KITP, 'Coordinates — XYZ'), (KITP, 'Line notation — SMILES'), (KITP, 'Full data — JSON'),
               (KITP, 'keeps PDB REMARK lines within 80 columns'), (KITP, 'UNL = 3-methylaspartic acid as drawn'),
               (KITP, "'(2R,3S) D-erythro':'(2S,3R) L-erythro'"), (KITP, "RES3 = { Abu:'ABA', Nva:'NVA', Nle:'NLE', mAsp:'UNL', Dab:'DAB' }"),
               (RD, 'PNG (high-DPI), **SDF/MOL** (3D coordinates + bonds), JSON — all signed with embedded provenance.'),
               (KITP, 'Every file is signed:')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    out = []
    S = kit_consts(ctx)['SIG']
    E0 = kit_exports(ctx)[(True, False)]
    signed = {fmt: all(x in (E0[fmt] if fmt != 'json' else json.dumps(E0['json'], ensure_ascii=False)) for x in (S['author'], S['email'], S['site']))
              for fmt in ('sdf', 'pdb', 'xyz', 'smi', 'json')}
    out.append(expect(all(signed.values()), signed, 'author, e-mail and site in every file', item='signature (text exports)'))
    for (peptide, mirror), E in kit_exports(ctx).items():
        tag = ('peptide' if peptide else 'kit') + (' mirror' if mirror else '')
        recs = read_sdf(E['sdf'])
        parsed = [m for _, m in recs if m is not None]
        if len(parsed) != len(E['mols']):
            out.append(FAIL(f'{len(parsed)} of {len(E["mols"])} records readable by RDKit', 'valid SDF', item=f'SDF {tag}'))
            continue
        three_d = all(b.split('\n')[1][20:22] == '3D' and m.GetConformer().Is3D() for b, m in recs if m is not None)
        forms = all(hill(m) == r['formula'] for m, r in zip(parsed, E['mols']))
        stereo = [stereo3d(m)[1] for m in parsed]
        smi_ok = all(s == can(r['smiles']) for s, r in zip(stereo, E['mols']))
        out.append(expect(len(parsed) == len(E['mols']) and three_d and forms and smi_ok,
                          f'{len(parsed)} records parsed, 3D flag {three_d}, formula field = atoms {forms}, SMILES = stereo of the coordinates {smi_ok}',
                          'SDF (3D coordinates + bonds)', item=f'SDF {tag}'))
        lines = E['pdb'].split('\n')
        het = [l for l in lines if l.startswith('HETATM')]
        resn = sorted({l[17:20] for l in het})
        width = max(len(l) for l in lines)
        wbytes = max(len(l.encode('utf-8')) for l in lines)
        remark = ' '.join(l for l in lines if l.startswith('REMARK   2'))
        if peptide:
            masp = masp_config(stereo3d(parsed[0])[0])
        else:
            k = [r['code'] for r in E['mols']].index('mAsp')
            masp = masp_config(stereo3d(parsed[k])[0])
        want = '(2R,3S) D-erythro' if mirror else '(2S,3R) L-erythro'
        out.append(expect(len(het) == sum(len(r['atoms']) for r in E['mols']) and resn == ['ABA', 'DAB', 'NLE', 'NVA', 'UNL'] and width <= 80
                          and want in remark and masp == want.split()[0],
                          f'{len(het)} atoms, residues {resn}, widest line {width} characters ({wbytes} bytes: REMARK 1 carries "—" and "·"), REMARK 2 "{want}", '
                          f'mAsp in the file {masp}', 'PDB', item=f'PDB {tag}'))
        frames = E['xyz'].split('\n')
        nat, k, ok = [], 0, True
        while k < len(frames):
            n = int(frames[k])
            nat.append(n)
            ok &= all(len(l.split()) == 4 for l in frames[k + 2:k + 2 + n])
            k += 2 + n
        out.append(expect(nat == [len(r['atoms']) for r in E['mols']] and ok, f'{len(nat)} frames of {nat} atoms', 'XYZ', item=f'XYZ {tag}'))
        smi = [l.split('\t')[0] for l in E['smi'].split('\n') if l and not l.startswith('#')]
        J = E['json']
        jsmi = [J['peptide']['smiles']] if peptide else [m['smiles'] for m in J['monomers']]
        jcent = [m['stereocenters'] for m in J['monomers']]
        out.append(expect([can(x) for x in smi] == stereo and [can(x) for x in jsmi] == stereo and J['peptide']['bonds'] == 4
                          and jcent == [len(chiral_centres(site_mol(m))) for m in kitdata(ctx)['monomers']],
                          f'.smi lines {len(smi)}, JSON SMILES = coordinates, peptide bonds {J["peptide"]["bonds"]}, stereocentres {jcent}',
                          'SMILES and JSON', item=f'SMILES/JSON {tag}'))
    same = sorted({l[17:20] for l in kit_exports(ctx)[(False, True)]['pdb'].split('\n') if l.startswith('HETATM')}) == \
        sorted({l[17:20] for l in kit_exports(ctx)[(False, False)]['pdb'].split('\n') if l.startswith('HETATM')})
    out.append(INFO('the enantiomer export uses the same residue names (ABA, NVA, NLE, DAB, UNL) as the reference export, on (R) coordinates; '
                    'only REMARK 2 changes for mAsp. Which isomer each PDB code denotes is checked online (kit3d.pdb-codes)'
                    if same else 'residue names differ between the two exports', item='PDB residue names of the enantiomer'))
    src = ctx.src(KITP)
    png = src[src.index('function exportPNG'):src.index('function doExport')]
    out.append(expect('SIG.author' in png and 'SIG.email' in png and 'Math.min(devicePixelRatio,2)' in png,
                      'the PNG is the WebGL canvas (device pixel ratio up to 2) plus a bar with the title and the signature', 'PNG (high-DPI), signed', item='PNG'))
    return out


@claim('kit3d.readme', S_KIT, 'README: the controls and the export menu the kit page offers',
       quotes=[(RD, '**Controls:** ‹ Prev / Next › steps, Settings,'),
               (RD, '**▶ Assemble** animation, **↔ View the enantiomer**, drag-orbit / wheel-zoom, ← → to step.')])
def _(ctx):
    src = ctx.src(KITP)
    have = {'‹ Prev': '‹ Prev' in src, 'Next ›': 'Next ›' in src, 'Settings': '>Settings<' in src, '▶ Assemble': '▶ Assemble' in src,
            '↔ View the enantiomer': '↔ View the enantiomer' in src, 'drag-orbit': "addEventListener('pointermove'" in src,
            'wheel-zoom': "addEventListener('wheel'" in src, '← → keys': "'ArrowLeft'" in src and "'ArrowRight'" in src}
    fmts = re.findall(r'data-fmt="(\w+)"', src)
    return [expect(all(have.values()), [k for k, v in have.items() if v], 'all controls present', item='controls'),
            expect(fmts == ['png', 'pdb', 'sdf', 'xyz', 'smi', 'json'], fmts, 'PNG, PDB, SDF, XYZ, SMILES, JSON', item='export menu')]


def rcsb_component(ctx, code):
    """(name, canonical isomeric SMILES) of a PDB chemical component, from its standard InChI (the CCD SMILES of some
    components, 2AS among them, are not valid SMILES)."""
    from rdkit import Chem, rdBase
    j = json.loads(ctx.fetch(f'https://data.rcsb.org/rest/v1/core/chemcomp/{code}'))
    name = j.get('chem_comp', {}).get('name', '')
    desc = j.get('rcsb_chem_comp_descriptor') or {}
    inchi = desc.get('InChI') or next((d.get('descriptor') for d in j.get('pdbx_chem_comp_descriptor', []) if d.get('type') == 'InChI'), None)
    with rdBase.BlockLogs():
        m = Chem.MolFromInchi(inchi) if inchi else None
    return name, (Chem.MolToSmiles(m) if m is not None else None)


@claim('kit3d.pdb-codes', S_KIT, 'Online (RCSB): ABA, NVA, NLE, DAB are the drawn amino acids; 2AS is (2S,3S)-3-methylaspartic acid', cost='online',
       quotes=[(KITP, 'PDB chemical-component codes; mAsp: see the PDB REMARK'), (KITP, '(PDB chemical component 2AS is the (2S,3S) isomer)')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    out, lstate = [], {}
    for code, mono in (('ABA', 'Abu'), ('NVA', 'Nva'), ('NLE', 'Nle'), ('DAB', 'Dab')):
        name, smi = rcsb_component(ctx, code)
        same = smi is not None and can(smi, False) == drawn_const(ctx, mono)
        iso = can(smi) if smi else None
        lstate[code] = 'K' if iso == drawn_iso(ctx, mono, 'K') else 'W' if iso == drawn_iso(ctx, mono, 'W') else '?'
        out.append(expect(same, f'{name}: {smi}', f'{mono} constitution', item=code))
    name, smi = rcsb_component(ctx, '2AS')
    lab = masp_config(Chem_from(smi)) if smi else None
    out.append(expect(smi is not None and can(smi, False) == drawn_const(ctx, 'mAsp') and lab == '(2S,3S)', f'{name}: {smi} → {lab}', '(2S,3S)', item='2AS'))
    if all(v == 'K' for v in lstate.values()):
        out.append(WARN(lstate, 'PDB residue names', item='enantiomer export',
                        note='these four codes are the (S) amino acids (reading K); the enantiomer export writes them on (R) coordinates'))
    else:
        out.append(INFO(f'stereo of the four codes against the readings: {lstate}', item='stereo of the codes'))
    return out



# ######################################################################## Assembly lab page
def lab_model_mol(ctx, mode, zsign=1.0):
    return ctx.data(('chem3d.labmol', mode, zsign), lambda: site_mol(labdata(ctx)['geom'][mode], zsign))


@claim('lab.census-table', S_LAB, 'Census table: kit, linear and cyclic pentapeptides, 1 and 2 bonds, and the decoded pixels; only the kit matches',
       quotes=[(LABP, 'Atom census — kit or chain?'),
               (LABP, '"name": "free-monomer kit (decoded)", "components": 5, "C": 24, "N": 6, "O": 12, "heavy": 42, "H": 52, "match": true'),
               (LABP, '"name": "cyclic pentapeptide", "components": 1, "C": 24, "N": 6, "O": 7, "heavy": 37, "H": 42'),
               (LABP, '"name": "partial, 2 bonds", "components": 3, "C": 24, "N": 6, "O": 10, "heavy": 40, "H": 48'),
               (RD, 'Atom-exact census across assembly states: **Kit (5 free monomers)**, **Linear pentapeptide**,'),
               (RD, '**Cyclic pentapeptide**, and partial assemblies (1 or 2 bonds) — each with its C/N/O/H/heavy'),
               (RD, 'counts, so you can watch condensation move the composition off the kit.')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    from rdkit import Chem
    D, pic = labdata(ctx), ctx.picture()
    A = {r['bonds'] if r['name'] != 'cyclic' else 'ring': r for r in assemblies(ctx)}

    def row_of(m):
        c = hill_counts(hill(m))
        return {'components': len(Chem.GetMolFrags(m)), 'C': c['C'], 'N': c['N'], 'O': c['O'], 'heavy': c['C'] + c['N'] + c['O'], 'H': c['H']}
    tot = {k: sum(m['count'][k] for m in pic['molecules']) for k in 'CNOH'}
    decode = {'components': len(pic['molecules']), 'heavy': tot['C'] + tot['N'] + tot['O'], 'O': tot['O'], 'H': tot['H']}
    want = {'free-monomer kit (decoded)': {k: A[0][k] for k in ('components', 'C', 'N', 'O', 'heavy', 'H')},
            'linear pentapeptide': row_of(lab_model_mol(ctx, 'linear')), 'cyclic pentapeptide': row_of(lab_model_mol(ctx, 'cyclic')),
            'partial, 1 bond': {k: A[1][k] for k in ('components', 'C', 'N', 'O', 'heavy', 'H')},
            'partial, 2 bonds': {k: A[2][k] for k in ('components', 'C', 'N', 'O', 'heavy', 'H')}}
    out = [expect_eq(D['decode'], decode, note='five drawn molecules', item='decoded pixels')]
    for r in D['rows']:
        w = dict(want[r['name']])
        w['match'] = all(w[k] == decode[k] for k in decode)
        out.append(expect_eq({k: r[k] for k in w}, w, item=r['name'],
                             note={'linear pentapeptide': 'RDKit on the 3D model', 'cyclic pentapeptide': 'RDKit on the 3D model'}.get(r['name'], 'drawn molecules joined along the chain')))
    I = idxdata(ctx)
    out.append(expect(I['rows'] == D['rows'] and I['decode'] == D['decode'], 'identical' if I['rows'] == D['rows'] else 'differ', 'same table on the home page', item='index.html rows'))
    src = ctx.src(LABP)
    head = re.search(r"let html=`(<tr><th[^`]*?</tr>)`", src)
    cols = re.findall(r'<th[^>]*>([^<]*)</th>', head.group(1)) if head else []
    shown = [c for c in cols if c not in ('reading',)]
    out.append((PASS if {'C', 'N'} <= set(shown) else WARN)(shown, 'C/N/O/H/heavy', item='columns shown',
               note='' if {'C', 'N'} <= set(shown) else 'the table shows components (·), heavy, O and H; C and N are in the data but not displayed (they never change: 24 and 6)'))
    return out


def library_sets(ctx):
    """Five-monomer multisets with the kit's aggregate formula C24H52N6O12, from a library of real amino acids."""
    from rdkit import Chem
    lib = {'Gly': 'NCC(=O)O', 'Ala': 'CC(N)C(=O)O', 'Val': 'CC(C)C(N)C(=O)O', 'Leu': 'CC(C)CC(N)C(=O)O', 'Ile': 'CCC(C)C(N)C(=O)O',
           'Ser': 'NC(CO)C(=O)O', 'Thr': 'CC(O)C(N)C(=O)O', 'Asp': 'NC(CC(=O)O)C(=O)O', 'Glu': 'NC(CCC(=O)O)C(=O)O', 'Asn': 'NC(=O)CC(N)C(=O)O',
           'Gln': 'NC(=O)CCC(N)C(=O)O', 'Lys': 'NCCCCC(N)C(=O)O', 'Abu': 'CCC(N)C(=O)O', 'Nva': 'CCCC(N)C(=O)O', 'Nle': 'CCCCC(N)C(=O)O',
           'mAsp': 'CC(C(=O)O)C(N)C(=O)O', 'Dab': 'NCCC(N)C(=O)O', 'Orn': 'NCCCC(N)C(=O)O', 'bAla': 'NCCC(=O)O', 'GABA': 'NCCCC(=O)O',
           'Aib': 'CC(C)(N)C(=O)O', 'Iva': 'CCC(C)(N)C(=O)O', 'Sar': 'CNCC(=O)O', 'Hse': 'NC(CCO)C(=O)O', 'Aad': 'NC(CCCC(=O)O)C(=O)O',
           'BMAA': 'CNCC(N)C(=O)O', 'Dpr': 'NCC(N)C(=O)O'}
    form = {}
    for k, s in lib.items():
        c = hill_counts(hill(Chem.AddHs(Chem.MolFromSmiles(s))))
        form[k] = (c.get('C', 0), c.get('H', 0), c.get('N', 0), c.get('O', 0))
    target = (24, 52, 6, 12)
    sets = [combo for combo in itertools.combinations_with_replacement(sorted(lib), 5)
            if tuple(sum(form[k][i] for k in combo) for i in range(4)) == target]
    return lib, sets


@claim('lab.census-note', S_LAB, 'Each amide is a condensation (−1 O, −2 H, joins two parts); only the free kit matches; the census is a coarse invariant',
       quotes=[(LABP, 'Each amide bond is a condensation ( −1 O, −2 H ) and joins two parts.'),
               (LABP, 'only the free kit matches the decode on all four counts'),
               (LABP, 'the census is a coarse invariant many monomer sets share'),
               (LABP, 'Five disconnected monomers — the census proves it is a kit, not a peptide.'),
               (LABP, 'the census never returns to the kit once a bond forms.')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    rows = assemblies(ctx)
    kit = rows[0]
    decode = (kit['components'], kit['heavy'], kit['O'], kit['H'])
    steps = [(b['components'] - a['components'], b['O'] - a['O'], b['H'] - a['H']) for a, b in zip(rows[:4], rows[1:5])]
    # every assembly state: k amide bonds (any topology, branches through the second COOH of mAsp or NH2 of Dab, rings)
    # removes k O and 2k H; with k >= 1 the O count is no longer 12
    states = [(k, 12 - k, 52 - 2 * k) for k in range(0, 13)]
    lib, sets = library_sets(ctx)
    others = [s for s in sets if sorted(s) != sorted(CHAIN)]
    return [expect(all(s == (-1, -1, -2) for s in steps), steps, '(−1 component, −1 O, −2 H) per amide', item='condensation (RDKit, drawn molecules)'),
            expect([k for k, o, h in states if (o, h) == (12, 52)] == [0], 'O = 12 − k, H = 52 − 2k for k amide bonds: only k = 0 gives 12 and 52',
                   'only the free kit', item='all assembly states'),
            expect(decode == (5, 42, 12, 52) and kit['components'] == 5, decode, 'five disconnected monomers', item='decoded kit'),
            expect(len(others) >= 1, f'{len(sets)} multisets of five amino acids from a library of {len(lib)} have the kit formula C24H52N6O12, e.g. '
                   + '; '.join('+'.join(s) for s in others[:3]), 'many monomer sets share the census', item='coarse invariant')]


@claim('lab.ozma-card', S_LAB, 'Ozma card: 6 stereocentres of one 2D constitution give 64 forms; the twelve bent marks leave one mirror pair',
       quotes=[(LABP, '3D forms of the same 2D constitution'), (LABP, 'left by the twelve bent bond marks of the drawing: one mirror pair.'),
               (LABP, '"diastereomers": {"centers": 6, "count": 64}')])
def _(ctx):
    D, pic = labdata(ctx), ctx.picture()
    out = []
    if rd_ok(ctx):
        n_lin, n_cyc = len(chiral_centres(lab_model_mol(ctx, 'linear'))), len(chiral_centres(lab_model_mol(ctx, 'cyclic')))
        out.append(expect((n_lin, n_cyc, D['diastereomers']['centers']) == (6, 6, 6), f'linear {n_lin}, cyclic {n_cyc}, kit {len(pic["centres"])}', '6', item='stereocentres'))
    out += [expect_eq(D['diastereomers']['count'], 2 ** D['diastereomers']['centers'], item='64 = 2^6'),
            expect(sum(1 for m in pic['marks'] if m['bent']) == 12 and all(c['label_K'] != c['label_W'] for c in pic['centres']),
                   '12 bent marks; the two readings are mirror images', 'one mirror pair', item='marks')]
    return out


@claim('lab.kit-card', S_LAB, 'Kit descriptor card: C24N6O12, 5 free molecules, 42 heavy atoms, 52 hydrogens, 6 stereocentres',
       quotes=[(LABP, "rows=[['aggregate','C₂₄N₆O₁₂'],['molecules','5 free'],['heavy atoms','42'],['hydrogens','52'],['stereocenters','6']]")])
def _(ctx):
    pic = ctx.picture()
    n = {s: sum(1 for z in pic['Z'] if z == s) for s in (6, 7, 8)}
    got = [sub_digits(f'C{n[6]}N{n[7]}O{n[8]}'), f"{len(pic['molecules'])} free", str(len(pic['Z'])), str(len(pic['h_of'])), str(len(pic['centres']))]
    return expect_eq(got, ['C₂₄N₆O₁₂', '5 free', '42', '52', '6'])


@claim('lab.descriptors', S_LAB, 'Descriptor cards: linear (544.65 / 243.0 / 8 / 8 / 19) and cyclic (526.64 / 208.8 / 7 / 7 / 10) pentapeptides, and the monomer rows',
       quotes=[(LABP, '"code": "CYC", "name": "cyclic pentapeptide", "formula": "C24H42N6O7", "MW": 526.64, "TPSA": 208.8, "HBD": 7, "HBA": 7, "RotB": 10'),
               (LABP, '"code": "PEP", "name": "linear pentapeptide", "formula": "C24H44N6O8", "MW": 544.65, "TPSA": 243.0, "HBD": 8, "HBA": 8, "RotB": 19'),
               (LABP, "['MW',d.MW+' g/mol'],['TPSA',d.TPSA+' Å²']"),
               (LABP, '"code": "Abu", "name": "2-aminobutyric acid", "formula": "C4H9NO2", "MW": 103.12, "TPSA": 63.3')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    out = []
    for d in labdata(ctx)['descriptors']:
        if d['code'] in ('PEP', 'CYC'):
            mode = 'linear' if d['code'] == 'PEP' else 'cyclic'
            m = lab_model_mol(ctx, mode)
            indep = drawn_chain(ctx, None, cyclic=(mode == 'cyclic'))
            got = dict(descriptors(m), formula=hill(m))
            same = descriptors(indep) == descriptors(m) and const_smiles(indep) == const_smiles(m)
            note = 'RDKit on the 3D model; the same from the drawn molecules joined ' + ('head to tail' if mode == 'cyclic' else 'along the chain') + (': yes' if same else ': NO')
        else:
            m = drawn(ctx, d['code'])
            got = dict(descriptors(m), formula=hill(m))
            note = 'RDKit on the drawn molecule (these monomer rows are in the data, not displayed by the lab)'
            same = True
        want = {k: d[k] for k in ('formula', 'MW', 'TPSA', 'HBD', 'HBA', 'RotB')}
        out.append(expect(got == want and same, got, want, note=note, item=d['code']))
    return out


@claim('lab.models', S_LAB, 'The 3D models: the kit = the kit page; linear = α-chain Abu→Nle (4 amides); cyclic = head-to-tail ring (5 amides, one more water); L reading, MMFF94',
       quotes=[(LABP, 'Reference assembly: 4 peptide bonds along Abu–Nva–mAsp–Dab–Nle.'), (LABP, 'Head-to-tail ring: 5 bonds, one more water than linear.'),
               (LABP, 'The 6 points give this topology, not a direction'),
               (RD, 'The 3D models (the five monomers, the linear and the cyclic pentapeptide) show the first of'),
               (RD, 'these two; **View the enantiomer** shows the other.')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    from rdkit import Chem
    D = labdata(ctx)
    amide = Chem.MolFromSmarts('[CX3](=O)[NX3;H1][CX4]')
    out = [expect(all(a['atoms'] == b['atoms'] and a['bonds'] == b['bonds'] for a, b in zip(D['geom']['kit'], kitdata(ctx)['monomers'])),
                  'identical atoms and bonds', 'the kit page models', item='kit')]
    lin, cyc = lab_model_mol(ctx, 'linear'), lab_model_mol(ctx, 'cyclic')
    gaps = sorted(ctx.picture()['gaps'])
    rev = drawn_chain(ctx, None, order=CHAIN[::-1])
    out.append(expect(len(gaps) == 4 and const_smiles(rev) != drawn_peptide_smiles(ctx), f'the points mark 4 unordered pairs {gaps}; the chain read Nle→Abu is another constitution',
                      'a topology, not a direction', item='six points'))
    ring = max((len(r) for r in cyc.GetRingInfo().AtomRings()), default=0)
    dl, dc = hill_counts(hill(lin)), hill_counts(hill(cyc))
    out.append(expect(const_smiles(lin) == drawn_peptide_smiles(ctx) and len(lin.GetSubstructMatches(amide)) == 4,
                      f'{len(lin.GetSubstructMatches(amide))} amide bonds; constitution = drawn monomers joined α-COOH → α-NH2 from Abu to Nle',
                      '4 peptide bonds along Abu–Nva–mAsp–Dab–Nle', item='linear'))
    out.append(expect(const_smiles(cyc) == drawn_peptide_smiles(ctx, cyclic=True) and len(cyc.GetSubstructMatches(amide)) == 5 and ring == 15
                      and (dl['O'] - dc['O'], dl['H'] - dc['H']) == (1, 2),
                      f'{len(cyc.GetSubstructMatches(amide))} amide bonds, 15-membered backbone ring {ring == 15}, linear − cyclic = '
                      f"O{dl['O'] - dc['O']}H{dl['H'] - dc['H']}", 'head-to-tail ring, 5 bonds, one more water', item='cyclic'))
    for mode, m in (('linear', lin), ('cyclic', cyc)):
        g = D['geom'][mode]
        _, s = stereo3d(m)
        _, sm = stereo3d(lab_model_mol(ctx, mode, -1.0))
        e0, gmax, emin, dmax = mmff(m)
        wedge = all(el(m, g['wedge'][str(c)]) == 'H' and g['wedge'][str(c)] in neighbours(m, c) for c in g['stereocenters'])
        out.append(expect(s == drawn_peptide_smiles(ctx, 'K', cyclic=(mode == 'cyclic')) and sm == drawn_peptide_smiles(ctx, 'W', cyclic=(mode == 'cyclic'))
                          and sorted(g['stereocenters']) == chiral_centres(m) and wedge and hill(m) == g['formula'],
                          f'stereo of the coordinates = reading K, mirrored = W; stereocentres, wedges and formula {g["formula"]} consistent', 'first of the two; the enantiomer the other',
                          item=f'{mode}: stereo'))
        out.append(expect(dmax < 0.01, f'MMFF94 {e0:.2f} kcal/mol; re-minimisation moves no atom more than {dmax:.3f} Å', 'MMFF94 minimum', item=f'{mode}: MMFF94'))
    return out


@claim('lab.sandbox', S_LAB, 'Sandbox: the five building blocks (C/N/O/H, COOH, NH2) and the census arithmetic of any composed chain',
       quotes=[(LABP, '"code": "mAsp", "C": 5, "N": 1, "O": 4, "H": 9, "COOH": 2, "NH2": 1'),
               (LABP, 'does not match the decoded kit (5 / 42 / 12 / 52)'),
               (LABP, 'Ostensive sandbox — compose a chain from the 5 building blocks'),
               (LABP, '3D view: the free kit. Only a chain of the five decoded monomers, each used once, is modelled.'),
               (LABP, '3D model shown for the decoded order Abu–Nva–mAsp–Dab–Nle; this order has the same census but is not modelled.')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    from rdkit import Chem
    units = {u['code']: u for u in labdata(ctx)['monomer_units']}
    got = {}
    for k in CHAIN:
        m = drawn(ctx, k)
        c = hill_counts(hill(m))
        got[k] = {'code': k, 'C': c['C'], 'N': c['N'], 'O': c['O'], 'H': c['H'], 'COOH': len(carboxyls(m)), 'NH2': len(amines(m))}
    out = [expect_eq({k: units[k] for k in CHAIN}, got, item='building blocks')]

    def page_rule(seq, cyclic):          # sbCensus(), ported
        C = sum(units[s]['C'] for s in seq); N = sum(units[s]['N'] for s in seq)
        O = sum(units[s]['O'] for s in seq); H = sum(units[s]['H'] for s in seq)
        bonds = len(seq) if cyclic else len(seq) - 1
        return {'C': C, 'N': N, 'O': O - bonds, 'H': H - 2 * bonds}
    tests = [(CHAIN, False), (CHAIN, True), (['Abu', 'Abu'], False), (['Dab', 'mAsp', 'Dab'], True), (['Nle', 'Abu', 'mAsp'], False)]
    ok = []
    for seq, cyc in tests:
        m = drawn_chain(ctx, None, order=seq, cyclic=cyc)
        c = hill_counts(hill(m))
        ok.append(page_rule(seq, cyc) == {k: c[k] for k in 'CNOH'} and len(Chem.GetMolFrags(m)) == 1)
    out.append(expect(all(ok), f'{sum(ok)} of {len(ok)} compositions (linear and cyclic) give the RDKit formula of the built chain', 'the page rule', item='census rule'))
    other = ['Nle', 'Dab', 'Abu', 'mAsp', 'Nva']
    mo = drawn_chain(ctx, None, order=other)
    src = ctx.src(LABP)
    rule = "if(codes==='Abu,Dab,Nle,Nva,mAsp') return [{code:'PEP', ...(sbTopo==='cyclic'?D.geom.cyclic:D.geom.linear)" in src
    out.append(expect(hill(mo) == 'C24H44N6O8' and const_smiles(mo) != drawn_peptide_smiles(ctx) and rule,
                      'Nle–Dab–Abu–mAsp–Nva: C24H44N6O8 like the decoded order, another constitution; the page shows the decoded-order model for any '
                      'chain of the five, the free kit otherwise', 'same census, not modelled', item='other orders'))
    tot = {k: sum(got[c][k] for c in CHAIN) for k in 'CNOH'}
    out.append(expect((5, tot['C'] + tot['N'] + tot['O'], tot['O'], tot['H']) == (5, 42, 12, 52), (5, tot['C'] + tot['N'] + tot['O'], tot['O'], tot['H']),
                      '5 / 42 / 12 / 52; a composed chain is one component, so it never matches', item='decoded kit'))
    return out


def lab_exports(ctx):
    def compute():
        S = lab_consts(ctx)['SIG']
        out = {}
        for mode in ('kit', 'linear', 'cyclic'):
            for mirror in (False, True):
                mols = lab_models(ctx, mode)
                out[(mode, mirror)] = ''.join(lab_sdf(m, mode, mirror, S) for m in mols)
        return out
    return ctx.data('chem3d.labexports', compute)


@claim('lab.exports', S_LAB, 'MOL/SDF and STL exports (ported): 3D records with the stereo of the reading shown; signed; STL a binary mesh',
       quotes=[(LABP, 'Every file signed:'), (RD, 'PNG, **MOL/SDF**, **STL** (3D-printable mesh).'),
               (LABP, 'An atom-exact census across assembly states: the kit of five free monomers, linear and cyclic pentapeptides and partial assemblies, in 3D, with MOL/SDF and STL exports.')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    S = lab_consts(ctx)['SIG']
    out = []
    for (mode, mirror), text in lab_exports(ctx).items():
        recs = read_sdf(text)
        mols = [m for _, m in recs if m is not None]
        pol = 'W' if mirror else 'K'
        if mode == 'kit':
            want = [drawn_iso(ctx, m['code'], pol) for m in labdata(ctx)['geom']['kit']]
        else:
            want = [drawn_peptide_smiles(ctx, pol, cyclic=(mode == 'cyclic'))]
        got = [stereo3d(m)[1] for m in mols]
        three = all(b.split('\n')[1][20:22] == '3D' for b, _ in recs)
        signed = all(S['author'] in b and S['email'] in b and S['site'] in b for b, _ in recs)
        out.append(expect(len(mols) == len(recs) == len(want) and got == want and three and signed,
                          f'{len(mols)} record(s) parsed, 3D {three}, stereo = reading {pol} {got == want}, author/e-mail/site in each {signed}',
                          'MOL/SDF', item=f'SDF {mode}{" mirror" if mirror else ""}'))
    data, ntri = lab_stl(ctx, 'kit', False)
    n_at = sum(len(m['atoms']) for m in labdata(ctx)['geom']['kit'])
    n_b = sum(len(m['bonds']) for m in labdata(ctx)['geom']['kit'])
    count = struct.unpack('<I', data[80:84])[0]
    head = data[:80].rstrip(b'\0').decode('latin-1')
    tri = np.frombuffer(data[84:], dtype=np.dtype([('f', '<f4', 12), ('attr', '<u2')]))
    finite = bool(len(tri) == count and np.isfinite(tri['f']).all())
    out.append(expect(len(data) == 84 + 50 * count and count == ntri == 80 * n_at + 32 * n_b and finite,
                      f'binary STL, {count} triangles = 80 per atom × {n_at} + 32 per bond × {n_b}, {len(data)} bytes; header "{head}"',
                      'STL', item='STL kit'))
    out.append(INFO('the mesh is a union of closed icospheres (one per atom, 6 mm per Å) and open 8-sided tubes whose ends lie inside the '
                    'atom spheres, with zero normals; the shells overlap and must be merged by the slicer. Printability itself is not tested here',
                    item='STL mesh'))
    signed_stl = S['author'] in head or S['email'] in head
    out.append((PASS if signed_stl else WARN)(f'STL header: "{head}"', 'Every file signed: author · role · e-mail · site', item='STL signature',
               note='' if signed_stl else 'the STL carries the site address only (an 80-byte header); the author name and e-mail are not in the file'))
    src = ctx.src(LABP)
    png = src[src.index('function exportPNG'):src.index('/* ================= UI')]
    out.append(expect('SIG.author' in png and 'SIG.email' in png, 'the PNG gets a bar with the author, role, e-mail and site', 'signed', item='PNG signature'))
    return out


@claim('lab.chembl-card', S_LAB, 'Kit card: each monomer shows the ChEMBL record of the isomer drawn (the L kit) and its first reference',
       quotes=[(LABP, 'ChEMBL record of the isomer drawn · origin (PubMed)'), (LABP, 'ChEMBL record of the isomer the drawing gives (community reading)')])
def _(ctx):
    R = refs_js(ctx)
    out = []
    for code in CHAIN:
        m = R['MONOMERS'][code]
        ch = m['chembl']
        drawn_id = ch.get('drawn')
        expected = ch.get('L_erythro') if code == 'mAsp' else ch.get('L')
        out.append(expect(drawn_id == expected and m['refs'][0] in R['REFS'] and m['abiotic'] in R['ABIOTIC_LABEL'],
                          f"{drawn_id} ({'L-erythro' if code == 'mAsp' else 'L'} record); first reference {m['refs'][0]}: {R['REFS'].get(m['refs'][0], {}).get('cite')}",
                          'record of the isomer drawn (reading K: the L kit)', item=code))
    out.append(INFO('that each record has the stereo of reading K is checked online (refs.chembl)', item='structures'))
    return out


@claim('lab.readme', S_LAB, 'README: the lab controls (Kit / Linear / Cyclic, Clear, sandbox) and exports (PNG / MOL / STL)',
       quotes=[(RD, '**Controls:** Kit / Linear / Cyclic toggles, Clear, an ostensive sandbox.'), (RD, 'Kit ⇌ peptide atom-exact census (PNG/MOL/STL)'),
               (IDXP, 'Kit ⇌ peptide, atom-exact census, Ozma × assembly, sandbox.')])
def _(ctx):
    src = ctx.src(LABP)
    modes = re.findall(r'data-m="(\w+)"', src)
    ex = re.findall(r'data-x="(\w+)"', src)
    return [expect(modes == ['kit', 'linear', 'cyclic', 'sandbox'] and 'id="sbClear"' in src, modes + ['Clear'], 'Kit / Linear / Cyclic, Clear, sandbox', item='controls'),
            expect(sorted(ex) == ['png', 'sdf', 'stl'], ex, 'PNG, MOL/SDF, STL', item='exports')]


# ######################################################################## Mirror page
def with_coords(base, X):
    from rdkit import Chem
    from rdkit.Geometry import Point3D
    m = Chem.Mol(base)
    m.RemoveAllConformers()
    conf = Chem.Conformer(m.GetNumAtoms())
    for k, p in enumerate(X):
        conf.SetAtomPosition(k, Point3D(float(p[0]), float(p[1]), float(p[2])))
    conf.Set3D(True)
    m.AddConformer(conf, assignId=True)
    return m


@claim('mirror.readings', S_MIR, 'Reading K (single pixel nearer) gives the L kit (S)×4 + (2S,3R)-mAsp; reading W the D kit; the models carry these SMILES',
       quotes=[(MIRP, 'reading K, single pixel nearer: the L kit'), (MIRP, "'(S)-Abu · (S)-Nva · (2S,3R)-mAsp · (S)-Dab · (S)-Nle'"),
               (MIRP, "'(R)-Abu · (R)-Nva · (2R,3S)-mAsp · (R)-Dab · (R)-Nle'"),
               (RD, 'the **L kit** (reading K, single pixel nearer) floats in front of'),
               (RD, 'it and the **D kit** (reading W, wide end nearer) behind it, each molecule registered on its drawing.'),
               (MIRP, 'Read from the front, the way screens show images, it gives the L kit, the handedness of the amino acids in Earth')])
def _(ctx):
    D, pic = mirdata(ctx), ctx.picture()
    K = ' · '.join(config_name(pic, n, 'K') for n in D['chain'])
    W = ' · '.join(config_name(pic, n, 'W') for n in D['chain'])
    out = [expect_eq(K, '(S)-Abu · (S)-Nva · (2S,3R)-mAsp · (S)-Dab · (S)-Nle', item='reading K'),
           expect_eq(W, '(R)-Abu · (R)-Nva · (2R,3S)-mAsp · (R)-Dab · (R)-Nle', item='reading W')]
    bad = []
    for m in D['molecules']:
        pids = [a['pid'] for a in m['atoms']]
        for c in m['centres']:
            pc = next((x for x in pic['centres'] if x['atom'] == pids[c['atom']]), None)
            if pc is None or (c['labelK'], c['labelW']) != (pc['label_K'], pc['label_W']) or [pids[r] for r in c['ranked']] != pc['ranked'] \
                    or sorted((pids[g['sub']], g['apexAtCentre']) for g in c['glyphs']) != sorted((g['substituent'], g['apex_at_centre']) for g in pc['glyphs']):
                bad.append(f"{m['name']} {c['role']}")
    out.append(expect(not bad, 'labels, CIP ranking and marks of the six centres = the drawing read here' if not bad else bad, 'page data centres', item='page data'))
    if rd_ok(ctx):
        from rdkit import Chem
        sm = {m['name']: (can(m['smiles_L']) == drawn_iso(ctx, m['name'], 'K'), can(m['smiles_D']) == drawn_iso(ctx, m['name'], 'W')) for m in D['molecules']}
        out.append(expect(all(a and b for a, b in sm.values()), sm, 'smiles_L = reading K, smiles_D = reading W', item='SMILES'))
        L_template = Chem.MolFromSmarts('N[C@@H](C)C(=O)O')        # L-α-amino acid (as in L-alanine N[C@@H](C)C(=O)O)
        lk = {n: Chem.RemoveHs(drawn(ctx, n, 'K')).HasSubstructMatch(L_template, useChirality=True) for n in CHAIN}
        lw = {n: Chem.RemoveHs(drawn(ctx, n, 'W')).HasSubstructMatch(L_template, useChirality=True) for n in CHAIN}
        out.append(expect(all(lk.values()) and not any(lw.values()), f'reading K: every α-carbon has the L-alanine arrangement ({sum(lk.values())}/5); reading W: none',
                          'K = the L kit (the hand of the amino acids in proteins)', item='L, not by CIP'))
    return out


@claim('mirror.registration', S_MIR, 'Each model atom is a drawn atom or hydrogen dot of its molecule (94 = 42 + 52), bonded as drawn',
       quotes=[(MIRP, 'each model atom is one drawn atom or hydrogen dot of its molecule, and none is missing'), (MIRP, '42 drawn atoms, 52 hydrogen dots'),
               (RD, 'built from the drawn graph itself (every model atom is a drawn'), (RD, 'atom or H dot).')])
def _(ctx):
    D, pic = mirdata(ctx), ctx.picture()
    members = {m['name']: set(m['atoms']) for m in pic['molecules']}
    n = ok = 0
    bonds_ok, missing = True, []
    for m in D['molecules']:
        pids = [a['pid'] for a in m['atoms']]
        n += len(pids)
        ok += sum(1 for a in m['atoms'] if a['pid'] in members[m['name']] and ELEMENT[pic['Zall'][a['pid']]] == a['el'])
        if set(pids) != members[m['name']]:
            missing.append(m['name'])
        loc = {p: k for k, p in enumerate(pids)}
        drawn_b = {(min(loc[p], loc[q]), max(loc[p], loc[q]), o) for p in pids for q, o in pic['nbr'][p]}
        bonds_ok &= drawn_b == {(min(i, j), max(i, j), o) for i, j, o in m['bonds']}
    heavy = sum(1 for m in D['molecules'] for a in m['atoms'] if a['el'] != 'H')
    return [expect((ok, n, heavy, n - heavy) == (94, 94, 42, 52) and not missing, f'{ok} of {n} atoms ({heavy} drawn atoms, {n - heavy} hydrogen dots); missing in {missing or "none"}',
                   '94 = 42 + 52', item='atoms'),
            expect(bonds_ok, 'every bond of each model is a drawn bond (with its order), and conversely', 'drawn graph', item='bonds')]


@claim('mirror.handedness', S_MIR, 'The L and D models have the handedness of their reading at all six centres (signed volumes; RDKit CIP from the coordinates)',
       quotes=[(MIRP, 'the 3D models have the handedness of their reading at all six centers (signed volumes, CIP order from the engine)')])
def _(ctx):
    D = mirdata(ctx)
    out = []
    for m in D['molecules']:
        for c in m['centres']:
            vL, vD = signed_volume(m['L'], c['atom'], c['ranked']), signed_volume(m['D'], c['atom'], c['ranked'])
            lL, lD = ('R' if vL < 0 else 'S'), ('R' if vD < 0 else 'S')
            res = [lL == c['labelK'], lD == c['labelW']]
            text = f'L {vL:+.2f} Å³ → {lL}, D {vD:+.2f} Å³ → {lD}'
            if rd_ok(ctx):
                cl, cd = cip(stereo3d(mir_mol(m, 'L'))[0]), cip(stereo3d(mir_mol(m, 'D'))[0])
                res += [cl.get(c['atom']) == c['labelK'], cd.get(c['atom']) == c['labelW']]
                text += f'; RDKit CIP {cl.get(c["atom"])}/{cd.get(c["atom"])}'
            out.append(expect(all(res), text, f"{c['labelK']}/{c['labelW']}", item=f"{m['name']} {'C' + ('2' if c['role'] == 'C2' else '3') if m['name'] == 'mAsp' else 'Cα'}"))
    return out


def mirror_fits(ctx):
    def compute():
        D, pic = mirdata(ctx), ctx.picture()
        rows = {}
        for m in D['molecules']:
            idx = mir_fit_index(pic, m)
            QK, QW = (mir_targets(pic, m, p, D['scale'], D['lift'])[idx] for p in 'KW')
            L, Dm = np.array(m['L'])[idx], np.array(m['D'])[idx]
            rows[m['name']] = {'LK': kabsch(L, QK)[1], 'LW': kabsch(L, QW)[1], 'DW': kabsch(Dm, QW)[1], 'DK': kabsch(Dm, QK)[1],
                               'asPlaced': rms(L, QK), 'data': m['fit'], 'n': len(idx)}
        return rows
    return ctx.data('chem3d.mirfits', compute)


@claim('mirror.fit', S_MIR, 'Each model lies closer to its own reading of the drawing (L to K, D to W), placed at its best rotation',
       quotes=[(MIRP, 'each model lies closer to its own reading of the drawing (L to K, D to W; rms in Å, best rotation)'),
               (MIRP, 'marked substituents at ±1.0 Å'), (MIRP, '"scale":0.17053,"lift":1.0,"zoff":8.0')])
def _(ctx):
    out = []
    for name, r in mirror_fits(ctx).items():
        d = r['data']
        ok = r['LK'] < r['LW'] and r['DW'] < r['DK'] and abs(r['asPlaced'] - r['LK']) < 2e-3 and all(
            abs(r[k] - d[k2]) < 2e-3 for k, k2 in (('LK', 'L_K'), ('LW', 'L_W'), ('DW', 'D_W'), ('DK', 'D_K')))
        out.append(expect(ok, f"L→K {r['LK']:.3f} vs L→W {r['LW']:.3f}; D→W {r['DW']:.3f} vs D→K {r['DK']:.3f}; L as placed {r['asPlaced']:.3f} ({r['n']} atoms)",
                          f"{d['L_K']} vs {d['L_W']} (page data)", item=name))
    return out


@claim('mirror.reflection', S_MIR, 'The D models are the L models reflected through the picture (rms < 0.001 Å): same projection, same distances',
       quotes=[(MIRP, 'the D models, from their own conformer search, are the L models reflected through the picture'),
               (MIRP, 'face-on, the two kits cast the same picture'), (MIRP, 'every interatomic distance is the same in both kits'),
               (MIRP, 'Face-on they cast the same picture, so from here they look like one.'),
               (RD, 'D models, from their own conformer search, coincide with the reflected L models (rms < 0.001 Å);'),
               (RD, 'Lifting the drawing into 3D by one reading or the other gives two kits that are reflections of each other through the picture plane: seen face-on they cast the same picture, so no computation on the bytes can tell them apart.')])
def _(ctx):
    D, pic = mirdata(ctx), ctx.picture()
    lifted = all(np.allclose(mir_targets(pic, m, 'K', D['scale'], D['lift'])[:, :2], mir_targets(pic, m, 'W', D['scale'], D['lift'])[:, :2])
                 and np.allclose(mir_targets(pic, m, 'K', D['scale'], D['lift'])[:, 2], -mir_targets(pic, m, 'W', D['scale'], D['lift'])[:, 2])
                 for m in D['molecules'])
    out = [expect(lifted, 'the two liftings share x, y and have opposite depths', 'reflections through the picture plane', item='the two readings lifted')]
    worst = {'mirror': 0.0, 'inplane': 0.0, 'dist': 0.0}
    for m in mirdata(ctx)['molecules']:
        L, Dm = np.array(m['L']), np.array(m['D'])
        mir = rms(Dm, L * np.array([1, 1, -1]))
        inplane = float(np.abs(L[:, :2] - Dm[:, :2]).max())
        dL = np.linalg.norm(L[:, None] - L[None], axis=-1)
        dD = np.linalg.norm(Dm[:, None] - Dm[None], axis=-1)
        dist = float(np.abs(dL - dD).max())
        worst = {'mirror': max(worst['mirror'], mir), 'inplane': max(worst['inplane'], inplane), 'dist': max(worst['dist'], dist)}
        out.append(expect(mir < 1e-3 and inplane < 1e-3 and dist < 1e-3, f'rms to reflected L {mir:.5f} Å, in-plane offset {inplane:.5f} Å, '
                          f'{len(L) * (len(L) - 1) // 2} distances, largest difference {dist:.5f} Å', '< 0.001 Å', item=m['name']))
    return out


@claim('mirror.superposition', S_MIR, 'No rotation superposes D on L (best 1.37–2.03 Å); a reflection does',
       quotes=[(MIRP, 'no rotation superposes a D molecule on its L twin; allowing a reflection does'), (RD, 'the best rotation leaves 1.37–2.03 Å.'),
               (MIRP, 'with a reflection 0.000 Å'),
               (IDXP, 'The L and D kits face to face through the picture, in MMFF94 geometry: mirror images no rotation superposes, checked live.'),
               (MIRP, 'Mirror images that no rotation superposes: that is what chiral means.')])
def _(ctx):
    out, rots = [], []
    for m in mirdata(ctx)['molecules']:
        L, Dm = np.array(m['L']), np.array(m['D'])
        rot = kabsch(Dm, L, proper=True)[1]
        ref = kabsch(Dm * np.array([1, 1, -1]), L, proper=True)[1]
        rots.append(rot)
        out.append(expect(rot > 1.0 and ref < 1e-3 and abs(rot - m['superpose']['rotation']) < 2e-3, f'best rotation {rot:.3f} Å, after a reflection {ref:.5f} Å',
                          f"{m['superpose']['rotation']} (page data)", item=m['name']))
    out.append(expect((round(min(rots), 2), round(max(rots), 2)) == (1.37, 2.03), f'{min(rots):.3f}–{max(rots):.3f}', '1.37–2.03 Å', item='README range'))
    return out


@claim('mirror.trade-places', S_MIR, 'Step 3: a D molecule turned onto its L twin by its stereocentre and two carbons: NH2 and H trade places',
       quotes=[(MIRP, "its NH₂ and its H land on each other's places"),
               (RD, 'a D molecule turned onto its L twin: NH₂ and H trade places; only a reflection superposes them')])
def _(ctx):
    D = mirdata(ctx)
    out = []
    for m in D['molecules']:
        L = np.array(m['L']) + [0, 0, D['zoff']]
        Dm = np.array(m['D']) - [0, 0, D['zoff']]
        c = next(x for x in m['centres'] if x['role'] == 'C2')['atom']
        nb = sorted({j for i, j, _ in m['bonds'] if i == c} | {i for i, j, _ in m['bonds'] if j == c})
        anchor = [c] + [i for i in nb if m['atoms'][i]['el'] == 'C']
        iN = next(i for i in nb if m['atoms'][i]['el'] == 'N')
        iH = next(i for i in nb if m['atoms'][i]['el'] == 'H')
        _, r, R, pc, qc = kabsch(Dm[anchor], L[anchor])
        moved = (Dm - pc) @ R.T + qc
        NN, NH = np.linalg.norm(moved[iN] - L[iN]), np.linalg.norm(moved[iN] - L[iH])
        HH, HN = np.linalg.norm(moved[iH] - L[iH]), np.linalg.norm(moved[iH] - L[iN])
        out.append(expect(len(anchor) == 3 and NH < NN and HN < HH,
                          f'anchor rms {r:.2f} Å; D\'s N {NH:.2f} Å from L\'s H, {NN:.2f} Å from L\'s N; D\'s H {HN:.2f} Å from L\'s N', 'traded places', item=m['name']))
    return out


@claim('mirror.lines', S_MIR, 'Each dashed line joins an atom to its image and is cut in half by the picture',
       quotes=[(MIRP, 'Each dashed line joins an atom to its image and is cut in half by the picture'),
               (RD, 'two readings (dashed lines join each atom to its image across the picture)')])
def _(ctx):
    D = mirdata(ctx)
    worst_mid, worst_xy = 0.0, 0.0
    for sep in (0.0, 1.0, 1.25, 2.0):
        for m in D['molecules']:
            for i, a in enumerate(m['atoms']):
                if a['el'] == 'H':
                    continue
                pL = np.array(m['L'][i]) + [0, 0, sep * D['zoff']]
                pD = np.array(m['D'][i]) - [0, 0, sep * D['zoff']]
                worst_mid = max(worst_mid, abs((pL[2] + pD[2]) / 2))
                worst_xy = max(worst_xy, float(np.abs(pL[:2] - pD[:2]).max()))
    return expect(worst_mid < 1e-3 and worst_xy < 1e-3, f'midpoints at z = 0 within {worst_mid:.1e} Å, lines perpendicular to the picture within {worst_xy:.1e} Å',
                  'bisected by the picture', note='all heavy atoms, at the separations 0, 1, 1.25 and 2 × 8 Å the page uses or allows')


@claim('mirror.back-view', S_MIR, 'Step 5: from behind, columns run the other way and the single-pixel-nearer rule gives the D kit',
       quotes=[(MIRP, 'From behind, rows still run down but columns run to your left: the same pixels draw the mirror image, and the single-pixel-nearer rule now gives the'),
               (RD, '(from behind, the same pixels give the D kit).')])
def _(ctx):
    pic = ctx.picture()
    back = ctx.data('chem3d.backpic', lambda: picture(np.ascontiguousarray(ctx.decoded()[:, ::-1])))
    got = {n: config_name(back, n, 'K') for n in CHAIN}
    want = {n: config_name(pic, n, 'W') for n in CHAIN}
    return expect(got == want and not back['problems'], ' · '.join(got[n] for n in CHAIN), 'the D kit (reading W of the front view)',
                  note='the image mirrored left-right and read again from scratch with the single-pixel-nearer rule')


@claim('mirror.orientation', S_MIR, 'Step 5: of the 8 orientations of the raster, only the published one puts the first full 2×2 block at row 40, column 65',
       quotes=[(MIRP, 'of its eight orientations, only the published one puts the first full 2×2 block at row 40, column 65')])
def _(ctx):
    hdr = ctx.frame()['header']

    def first_full(g):
        a = g.astype(np.int16)
        s = a[:-1, :-1] + a[1:, :-1] + a[:-1, 1:] + a[1:, 1:]
        ys, xs = np.nonzero(s == 4)
        k = np.lexsort((xs, ys))[0]
        return int(ys[k]), int(xs[k])
    res = {}
    for k in range(4):
        for flip in (False, True):
            g = np.rot90(ctx.decoded(), k)
            res[(k, flip)] = first_full(np.fliplr(g) if flip else g)
    hits = [o for o, p in res.items() if p == (hdr[4], hdr[5])]
    return expect(hits == [(0, False)] and (hdr[4], hdr[5]) == (40, 65), f'header bytes 5–6 = ({hdr[4]}, {hdr[5]}); orientations giving it: {hits}; others {sorted(set(res.values()) - {(40, 65)})}',
                  'only the published orientation')


@claim('mirror.energies', S_MIR, 'MMFF94 energies of the models shown, equal for L and D; each model within 1 kcal/mol of the lowest minimum found',
       quotes=[(MIRP, 'Energies of the models shown (kcal/mol, the same for L and D)'), (MIRP, 'MMFF94 energy, model shown'),
               (MIRP, 'lowest energy, separate searches'),
               (RD, 'the model is the minimum within 1 kcal/mol of the lowest that lies closest to that reading of the drawing.')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    out = []
    for m in mirdata(ctx)['molecules']:
        eL, gL, _, dL = mmff(mir_mol(m, 'L'))
        eD, gD, _, dD = mmff(mir_mol(m, 'D'))
        e = m['energy']
        ok = abs(eL - e['L']) < 2e-3 and abs(eD - e['D']) < 2e-3 and abs(eL - eD) < 2e-3 and max(dL, dD) < 0.01 \
            and 0 <= e['above_lowest'] <= 1.0 and abs(e['L'] - e['lowest_L'] - e['above_lowest']) < 2e-3 and e['lowest_L'] == e['lowest_D']
        out.append(expect(ok, f'L {eL:.3f}, D {eD:.3f} kcal/mol (minima: atoms move ≤ {max(dL, dD):.3f} Å); {e["above_lowest"]:.3f} above the lowest {e["lowest_L"]:.3f}',
                          f"{e['L']:.3f} / {e['D']:.3f}", item=m['name']))
    return out


def mirror_search(ctx):
    """Rerun the two conformer searches per molecule exactly as stated (ETKDGv3, 400 conformers, seeds 23121 and 3341, MMFF94),
    then the model choice: the minimum within 1 kcal/mol of the lowest that fits its lifted drawing best."""
    def compute():
        from rdkit import Chem
        from rdkit.Chem import AllChem
        D, pic = mirdata(ctx), ctx.picture()
        seeds = {'K': int(re.search(r'seeds (\d+) \(L\)', D['method']['search']).group(1)),
                 'W': int(re.search(r'and (\d+) \(D\)', D['method']['search']).group(1))}
        n_conf = int(re.search(r'ETKDGv3, (\d+) conformers', D['method']['search']).group(1))
        res = {}
        for m in D['molecules']:
            base = mir_mol(m, None)
            for pol in 'KW':
                mm, want = stereo3d(with_coords(base, mir_targets(pic, m, pol, 0.16, 1.0)))
                x = Chem.Mol(mm)
                x.RemoveAllConformers()
                ps = AllChem.ETKDGv3()
                ps.randomSeed = seeds[pol]
                ps.enforceChirality = True
                ps.numThreads = 4
                cids = list(AllChem.EmbedMultipleConfs(x, numConfs=n_conf, params=ps))
                opt = AllChem.MMFFOptimizeMoleculeConfs(x, maxIters=20000, numThreads=4)
                confs = []
                for cid, (nc, e) in zip(cids, opt):
                    xyz = x.GetConformer(cid).GetPositions()
                    if nc or stereo3d(with_coords(base, xyz))[1] != want:
                        continue
                    confs.append((e, xyz))
                confs.sort(key=lambda t: t[0])
                uniq, seen = [], set()
                for e, xyz in confs:
                    if round(e, 3) not in seen:
                        seen.add(round(e, 3))
                        uniq.append((e, xyz))
                res[(m['name'], pol)] = {'converged': len(confs), 'uniq': uniq}
        # the scale: drawn heavy-atom bonds (px) against the bonds of the lowest L conformers (Å), least squares
        num = den = 0.0
        for m in D['molecules']:
            xyz = res[(m['name'], 'K')]['uniq'][0][1]
            for i, j, _ in m['bonds']:
                if 'H' in (m['atoms'][i]['el'], m['atoms'][j]['el']):
                    continue
                dpx = math.dist(pic['pos'][m['atoms'][i]['pid']], pic['pos'][m['atoms'][j]['pid']])
                num += dpx * float(np.linalg.norm(xyz[i] - xyz[j]))
                den += dpx * dpx
        scale = num / den
        models = {}
        for m in D['molecules']:
            idx = mir_fit_index(pic, m)
            for pol in 'KW':
                Q = mir_targets(pic, m, pol, scale, D['lift'])
                uniq = res[(m['name'], pol)]['uniq']
                e0 = uniq[0][0]
                rows = []
                for k, (e, xyz) in enumerate(uniq):
                    if e - e0 <= 1.0:
                        _, r, R, pc, qc = kabsch(xyz[idx], Q[idx])
                        rows.append((r, e - e0, k, (xyz - pc) @ R.T + qc))
                rows.sort(key=lambda t: (t[0], t[1], t[2]))
                models[(m['name'], pol)] = (rows[0][3], uniq[rows[0][2]][0], rows[0][1], len(rows))
        return {'res': res, 'scale': scale, 'models': models, 'seeds': seeds, 'n_conf': n_conf}
    return ctx.data('chem3d.mirsearch', compute)


@claim('mirror.searches', S_MIR, 'The two conformer searches per molecule, rerun as stated: same minima, same lowest energies, same models; D from its own search',
       quotes=[(MIRP, 'ETKDGv3, 400 conformers per molecule and per reading, seeds 23121 (L) and 3341 (D)'),
               (RD, 'For each reading, a separate conformer search (400 ETKDG conformers)'),
               (MIRP, 'MMFF94, up to 20 000 iterations; converged minima of the right stereoisomer kept'),
               (RD, 'are not reflections of the L ones; the page checks that they are mirror images.'),
               (MIRP, 'The D models come from their own conformer search; they were not made by reflecting the L ones.')], cost='slow')
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    from rdkit import Chem, rdBase
    S = mirror_search(ctx)
    D = mirdata(ctx)
    out = [expect_rounds_to(S['scale'], f"{D['scale']}", item='scale (Å per pixel)',
                            note='least squares of the drawn heavy-atom bonds (px) against the bonds of the lowest L conformers (Å)')]
    for m in D['molecules']:
        e = m['energy']
        rK, rW = S['res'][(m['name'], 'K')], S['res'][(m['name'], 'W')]
        XL, eL, dEL, nL = S['models'][(m['name'], 'K')]
        XD, eD, dED, nD = S['models'][(m['name'], 'W')]
        base = mir_mol(m, None)
        autos = base.GetSubstructMatches(base, uniquify=False, useChirality=False, maxMatches=100000)
        target = np.array(m['D'])
        perm = list(min(autos, key=lambda p: float(((XD[list(p)] - target) ** 2).sum())))
        XD = XD[perm]
        found = (rK['converged'], rW['converged'], len(rK['uniq']), len(rW['uniq']), round(rK['uniq'][0][0], 4), round(rW['uniq'][0][0], 4))
        stated = (e['converged_L'], e['converged_D'], e['minima_L'], e['minima_D'], e['lowest_L'], e['lowest_D'])
        same_models = rms(XL, m['L']) < 2e-3 and rms(XD, m['D']) < 2e-3 and abs(eL - e['L']) < 2e-3 and abs(dEL - e['above_lowest']) < 2e-3
        out.append(expect(found == stated and same_models,
                          f'converged {found[0]}/{found[1]}, minima {found[2]}/{found[3]}, lowest {found[4]}/{found[5]} kcal/mol; '
                          f'models: L rms {rms(XL, m["L"]):.4f} Å, D (own search, equivalent H renumbered) rms {rms(XD, m["D"]):.4f} Å; '
                          f'{nL} L candidates within 1 kcal/mol',
                          f'{stated[0]}/{stated[1]}, {stated[2]}/{stated[3]}, {stated[4]}/{stated[5]}', item=m['name']))
    out.append(INFO(f"RDKit {rdBase.rdkitVersion} here, {D['method']['rdkit']} on the page; seeds {S['seeds']['K']} (L) and {S['seeds']['W']} (D), "
                    f"{S['n_conf']} conformers each", item='versions'))
    return out


@claim('mirror.signed', S_MIR, 'Step 4: only signed quantities differ — torsions and signed volumes change sign, energies and distances do not',
       quotes=[(MIRP, 'Mirror images share every property that does not depend on handedness: the force field sees the same molecule.'),
               (MIRP, 'Only signed quantities change sign.'), (MIRP, 'torsion N–Cα–C–OH'),
               (RD, '(energies, distances, signed volumes, torsions, CIP labels, computed [α]D)')])
def _(ctx):
    out = []
    for m in mirdata(ctx)['molecules']:
        t = m['torsion']['atoms']
        names = [m['atoms'][i]['el'] for i in t]
        tL, tD = dihedral(*(m['L'][i] for i in t)), dihedral(*(m['D'][i] for i in t))
        vols = [(signed_volume(m['L'], c['atom'], c['ranked']), signed_volume(m['D'], c['atom'], c['ranked'])) for c in m['centres']]
        ok = names == ['N', 'C', 'C', 'O'] and abs(tL + tD) < 0.05 and abs(tL - m['torsion']['L']) < 0.01 and abs(tD - m['torsion']['D']) < 0.01 \
            and all(abs(a + b) < 1e-3 for a, b in vols) and m['energy']['L'] == m['energy']['D']
        out.append(expect(ok, f'torsion N–Cα–C–OH {tL:+.1f}° / {tD:+.1f}°; signed volumes ' + ', '.join(f'{a:+.2f}/{b:+.2f}' for a, b in vols)
                          + f" Å³; energy {m['energy']['L']} / {m['energy']['D']}", f"{m['torsion']['L']} / {m['torsion']['D']}", item=m['name']))
    return out


def ozma(ctx):
    def load():
        base = ctx.work / 'ozma'
        return {'summary': {r['run']: r for r in json.loads((base / 'rotation_summary.json').read_text())},
                'robust': json.loads((base / 'sign_robustness.json').read_text()),
                'protocol': (base / 'ozma_protocol.md').read_text(encoding='utf-8'),
                'validate': (base / 'validate_optrot.json').exists()}
    return ctx.data('chem3d.ozma', load)


@claim('mirror.rotation', S_MIR, 'Optical rotations shown: the numbers of the earlier DFT work (not rerun), and what the page says about them',
       quotes=[(MIRP, '[α]D computed (acid, implicit water)'),
               (MIRP, 'On the controls the sign is right for alanine, norvaline and norleucine but wrong for aspartic acid, and magnitudes run 1.4–3× high; a sign kept in under ~80 % of trials (Dab) is not reliable.'),
               (MIRP, 'The D column is the L value with its sign changed, as symmetry requires, not a separate calculation.'),
               (RD, 'optical rotation ((2S,3R)-mAsp +92, its mirror image −92; earlier work, not a measurement).'),
               (MIRP, '"level":"B3LYP/aug-cc-pVDZ linear response, 589.3 nm, C-PCM water, protonated (acid) form'),
               (MIRP, 'B3LYP/aug-cc-pVDZ linear response, 589.3 nm, C-PCM water, protonated (acid) form, B3LYP/6-31+G(d)/C-PCM geometries, Boltzmann average at 298 K; engine validated on (S)-methyloxirane'),
               (MIRP, 'probability that the sign of the average survives a random 1 kcal/mol error on each conformer energy'),
               (MIRP, 'vendor specification quoted in f037: +24.5, c 10, 6 N HCl'),
               (MIRP, 'vendor specifications quoted in f037: +22 (c 2, 6 N HCl) / +23 (c 5, 5 N HCl)')])
def _(ctx):
    try:
        if not (ctx.work / 'ozma' / 'rotation_summary.json').exists():
            return SKIP('needs the DFT result files of work/ozma (--work)')
        Z = ozma(ctx)
    except FileNotFoundError as e:
        return SKIP(f'result files of the earlier work missing: {e}')
    R = mirdata(ctx)['rotation']
    run = {'Abu': 'L-Abu', 'Nva': 'L-Nva', 'Nle': 'L-Nle', 'Dab': 'L-Dab', 'mAsp': 'mAsp-2S3R', 'Ala': 'L-Ala', 'Asp': 'L-Asp'}
    out, diffs = [], []
    for code, rec in list(R['L'].items()) + list(R['controls'].items()):
        s = Z['summary'][run[code] + '_dftgeom']
        want = {'calc': round(s['boltzmann_LGOI'], 1), 'stability': round(Z['robust'][run[code]]['p_same_sign']['1.0'], 2), 'measured': s['experiment']}
        if code in R['L']:
            want.update(conformers=s['n_conformers'], measured_source=s['experiment_source'] or None)
        got = {k: rec.get(k) for k in want}
        if got != want:
            diffs.append(code)
        out.append((INFO if got == want else FAIL)(computed=want, claimed=got, item=code,
                   note='as in work/ozma/rotation_summary.json (boltzmann_LGOI, n_conformers, experiment) and sign_robustness.json (p_same_sign at 1 kcal/mol)'))
    # independent re-derivation from the per-conformer results (work/ozma/rot/*_dftgeom.json): Boltzmann mean at 298.15 K and
    # the sign's survival under a Gaussian 1 kcal/mol error on each conformer energy (own random draws)
    kT = 0.0019872041 * 298.15
    rng = np.random.default_rng(6625)
    redo = {}
    for code in list(R['L']) + list(R['controls']):
        f = ctx.work / 'ozma' / 'rot' / f'{run[code]}_dftgeom.json'
        if not f.exists():
            continue
        c = json.loads(f.read_text())['conformers']
        e = np.array([x['e_dft_rel_kcal'] for x in c])
        a = np.array([x['alpha_LGOI'] for x in c])
        w = np.exp(-e / kT)
        mean = float(w @ a / w.sum())
        E = e[None, :] + rng.normal(0, 1.0, (20000, len(e)))
        W = np.exp(-(E - E.min(1, keepdims=True)) / kT)
        st = float((np.sign((W / W.sum(1, keepdims=True)) @ a) == np.sign(mean)).mean())
        rec = R['L'].get(code) or R['controls'][code]
        redo[code] = (round(mean, 1), round(st, 2), len(c), abs(round(mean, 1) - rec['calc']) < 0.051 and abs(st - rec['stability']) < 0.02)
    out.append(expect(len(redo) == 7 and all(v[3] for v in redo.values()), {k: v[:3] for k, v in redo.items()}, 'calc and stability shown',
                      item='recomputed from the conformers', note='Boltzmann mean of the per-conformer rotations at 298.15 K; sign kept under N(0, 1 kcal/mol) '
                      'energy errors, 20 000 draws of our own (agreement within 0.02)'))
    ctrl = {'Ala': R['controls']['Ala'], 'Nva': R['L']['Nva'], 'Nle': R['L']['Nle'], 'Asp': R['controls']['Asp']}
    right = [k for k, v in ctrl.items() if (v['calc'] > 0) == (v['measured'] > 0)]
    ratios = [ctrl[k]['calc'] / ctrl[k]['measured'] for k in right]
    weak = [k for k, v in R['L'].items() if v['stability'] < 0.8]
    out.append(expect(right == ['Ala', 'Nva', 'Nle'] and (round(min(ratios), 1), round(max(ratios))) == (1.4, 3) and weak == ['Dab'],
                      f'sign right for {right}, wrong for Asp; calculated/measured {[round(r, 2) for r in ratios]}; stability < 0.8: {weak}',
                      'right for Ala, Nva, Nle, wrong for Asp; 1.4–3× high; Dab unreliable', item='what the page says about the controls'))
    m = R['L']['mAsp']['calc']
    out.append(expect(f'{m:+.0f}' == '+92', f'(2S,3R)-mAsp {m:+.1f}, mirror {-m:+.1f} (the page shows the D value as −L)', '+92 / −92', item='README mAsp'))
    prot = Z['protocol']
    terms = ['aug-cc-pVDZ', '589,3 nm', 'C-PCM', '6-31+G*', '298 K', 'méthyloxirane']
    out.append(INFO(f"level stated on the page; the protocol file work/ozma/ozma_protocol.md names {[t for t in terms if t in prot]} "
                    f"and the validation file validate_optrot.json {'exists' if Z['validate'] else 'is missing'}", item='method'))
    return out


@claim('mirror.method', S_MIR, 'Method stated: built from binaire.bin (its SHA-256), RDKit 2026.09, MMFF94; the build scripts exist outside the repository',
       quotes=[(MIRP, 'binaire.bin (sha256 3239ac27d714bc4490959027e1e6adde51b091c7b0cfda5270ec80d47c589984)'), (MIRP, '"rdkit":"2026.09.2"'),
               (RD, 'RDKit 2026.09 / MMFF94'), (RD, '`work/mirror_pair/build_mirror_pair.py` and `make_page.py` (outside this repository).'),
               (MIRP, 'checked in this browser from the 8212 bytes'), (MIRP, 'all its checks print ok')])
def _(ctx):
    D = mirdata(ctx)
    sha = hashlib.sha256(ctx.message()).hexdigest()
    files = {f: (ctx.work / 'mirror_pair' / f).exists() for f in ('build_mirror_pair.py', 'make_page.py')}
    out = [expect(sha in D['method']['source'] and len(ctx.message()) == 8212, f'{len(ctx.message())} bytes, sha256 {sha[:16]}…', 'the 8212 bytes the page names', item='source'),
           expect(D['method']['rdkit'].startswith('2026.09'), D['method']['rdkit'], 'RDKit 2026.09', item='RDKit version stated'),
           INFO(f'build scripts in work/mirror_pair: {files}. The script is not run here (it rewrites its output files); what its checks '
                'assert is re-derived independently: readings and CIP (mirror.readings, .handedness), separate searches and equal lowest energies '
                '(mirror.searches), reflection and superposition (mirror.reflection, .superposition), energies, volumes and torsions '
                '(mirror.energies, .signed)', item='provenance')]
    if rd_ok(ctx):
        from rdkit import rdBase
        out.append(INFO(f'RDKit here: {rdBase.rdkitVersion}', item='RDKit here'))
    return out


@claim('mirror.checks', S_MIR, 'The page runs ten checks in the browser, the ones the README lists; each is recomputed by the claims above',
       quotes=[(RD, 'ten statements recomputed in the browser'), (MIRP, 'Verified in this browser'),
               (RD, "(the engine's statements, both readings, atom-by-atom registration, handedness from the coordinates, fit to each reading, reflection, same projection, non-superposability, distances)"),
               (MIRP, 'binaire.bin decodes and every statement of the stereo engine holds')])
def _(ctx):
    src = ctx.src(MIRP)
    body = src[src.index('function runChecks()'):src.index("const ok = CHECKS.every")]
    names = re.findall(r"check\('([^']+)'", body)
    pic = ctx.picture()
    engine = (ctx.frame()['T'] == 6625 and int(ctx.decoded().sum()) == 625 and len(pic['centres']) == 6 and not pic['problems']
              and pic['valence_ok'] and pic['stray_bent'] == 0 and all(len(c['glyphs']) == 2 for c in pic['centres']))
    readme = {"the engine's statements": 'stereo engine', 'both readings': 'reading K', 'both readings (W)': 'reading W',
              'atom-by-atom registration': 'each model atom', 'handedness from the coordinates': 'handedness', 'fit to each reading': 'closer to its own reading',
              'reflection': 'reflected through the picture', 'same projection': 'cast the same picture', 'non-superposability': 'no rotation superposes',
              'distances': 'interatomic distance'}
    mapped = {k: [n for n in names if v in n] for k, v in readme.items()}
    return [expect(len(names) == 10, f'{len(names)} checks: ' + ' | '.join(names), 'ten statements', item='count'),
            expect(all(len(v) == 1 for v in mapped.values()) and len({v[0] for v in mapped.values()}) == 10, 'each README item is one check of the page',
                   'the README list', item='README list'),
            expect(engine, 'decoded at 6625, 625 pixels, every valence satisfied, six stereocentres with two bent marks each, none elsewhere',
                   'the engine statements the mirror page relies on', item='engine (recomputed here, see also the stereo claims)'),
            INFO('recomputed here: both readings (mirror.readings), registration (mirror.registration), handedness (mirror.handedness), fit '
                 '(mirror.fit), reflection, projection and distances (mirror.reflection), non-superposability (mirror.superposition)', item='mapping')]


@claim('mirror.sdf', S_MIR, 'The two SDF exports: five records each, the models shown at ±8 Å from the picture, with their SMILES, CIP labels and energies',
       quotes=[(MIRP, 'L kit — SDF'), (MIRP, 'D kit — SDF'), (MIRP, 'x right, y up in the picture plane, z toward the viewer; picture centre at the origin')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    D = mirdata(ctx)
    out = []
    for kit, z, pol in (('L', D['zoff'], 'K'), ('D', -D['zoff'], 'W')):
        recs = read_sdf(D['sdf'][kit])
        bad = []
        for (block, mol), m in zip(recs, D['molecules']):
            if mol is None:
                bad.append(f"{m['name']} unreadable")
                continue
            X = mol.GetConformer().GetPositions()
            props = dict(re.findall(r'>  <([^>]+)>\n([^\n]*)', block))
            labels = ', '.join(f"{c['role']} {c['label' + pol]}" for c in m['centres'])
            if rms(X, np.array(m[kit]) + [0, 0, z]) > 2e-3:
                bad.append(f"{m['name']} coordinates")
            if stereo3d(mol)[1] != can(m['smiles_' + kit]) or props.get('isomeric_SMILES') != m['smiles_' + kit]:
                bad.append(f"{m['name']} stereo")
            if props.get('CIP') != labels:
                bad.append(f"{m['name']} CIP {props.get('CIP')}")
            if abs(float(props.get('MMFF94_kcal_per_mol', 'nan')) - m['energy'][kit]) > 1e-3:
                bad.append(f"{m['name']} energy")
        out.append(expect(len(recs) == 5 and not bad, f'{len(recs)} records' + ('; ' + '; '.join(bad) if bad else ': coordinates = models + (0, 0, ' + f'{z:+g}' + ' Å), stereo, CIP and energy as stated'),
                          f'{kit} kit SDF', item=f'{kit} kit'))
    return out


@claim('mirror.signature', S_MIR, 'Signed exports: the mirror page writes its signature, the source and the export time into its SDF, JSON and PNG',
       quotes=[(MIRP, 'signature (embedded in every export)'), (MIRP, 'A Sign in Space (SETI Institute / ESA, 2023) — generation-6625 decode'),
               (KITP, 'A Sign in Space (SETI Institute / ESA, 2023) — generation-6625 decode'),
               (MIRP, 'every record carries the signature, the source and the export time'),
               (RD, "stereo and mirror pages, like the mirror page's SDF, also record the source and an ISO 8601 export time.")])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('needs RDKit (the SDF records are read back with it)')
    from rdkit import Chem
    iso = re.compile(r'\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}')
    S_k, S_m = kit_consts(ctx)['SIG'], page_sig(ctx, MIRP)
    src = ctx.src(MIRP)
    exp = src[src.index('const nowISO'):src.index('/* ================= UI')]
    sig_fn = exp[exp.index('function signedSDF'):exp.index('function exportPNG')]
    png_fn = exp[exp.index('function exportPNG'):exp.index('function doExport')]
    do = exp[exp.index('function doExport'):]
    # port of signedSDF(): four SD data items appended to every record, before its $$$$ line
    stamp = '2026-11-30T12:00:00.000Z'                 # what nowISO() writes at export time

    def signed(text, kit):
        f = (f">  <exported_by>\n{S_m['author']} · {S_m['role']} <{S_m['email']}> · {S_m['site']}\n\n"
             f">  <source>\n{S_m['source']}; {S_m['credit']}\n\n>  <page>\n{S_m['site']}/asis-mirror.html ({kit} kit)\n\n"
             f">  <exported_at>\n{stamp}\n\n")
        return re.sub(r'^\$\$\$\$$', lambda m: f + '$$$$', text, flags=re.M)
    code_ok = all(k in sig_fn for k in ('>  <exported_by>', '>  <source>', '>  <page>', '>  <exported_at>', '${nowISO()}', 'SIG.author', 'SIG.source',
                                         "text.replace(/^\\$\\$\\$\\$$/gm"))
    out = [expect(code_ok and "signedSDF(DATA.sdf.L, 'L')" in do and "signedSDF(DATA.sdf.D, 'D')" in do,
                  'both SDF downloads go through signedSDF()', 'signed SDF', item='SDF export code')]
    for kit in ('L', 'D'):
        text = signed(mirdata(ctx)['sdf'][kit], kit)
        sup = Chem.SDMolSupplier()
        sup.SetData(text, removeHs=False)
        mols = [m for m in sup]
        props = [(m.GetProp('exported_by'), m.GetProp('source'), m.GetProp('exported_at')) for m in mols if m is not None]
        ok = (len(mols) == 5 and len(props) == 5 and all(S_m['author'] in a and S_m['site'] in a and S_m['source'] in b and iso.match(c) for a, b, c in props))
        out.append(expect(ok, f'{len(props)} of {len(mols)} records read by RDKit with exported_by, source and exported_at', 'author, site, source, ISO time',
                          item=f'{kit} kit SDF as exported'))
    out.append(expect("exported: nowISO()" in do and "source: SIG.source" in do and "signature: SIG" in do, 'signature, source and ISO time in the JSON',
                      'signed, timestamped JSON', item='JSON export'))
    out.append(expect(all(k in png_fn for k in ('SIG.author', 'SIG.email', 'SIG.site', 'nowISO()', 'drawImage(src')) and 'exportPNG()' in do,
                      'the PNG is the scene plus a bar with author, e-mail, site and time', 'signed PNG', item='PNG export'))
    kit_json = json.dumps(kit_exports(ctx)[(False, False)]['json'], ensure_ascii=False)
    out.append(expect(S_k['author'] in kit_json and S_k['source'] in kit_json and iso.search(kit_json) is not None, 'author, source and ISO time',
                      'author, source, ISO time', item='kit page JSON (README)'))
    return out


@claim('mirror.readme', S_MIR, 'README: five steps, the deep links, the exports',
       quotes=[(RD, 'one picture (face-on, the two kits cast the same image)'), (RD, 'Deep links: `?step=1…5`,'),
               (RD, '`&mol=Abu|Nva|mAsp|Dab|Nle`, and on step 3 `&do=rotate|reflect`.'), (RD, 'SDF for each kit, JSON (models and checks), PNG.'),
               (RD, 'equal in all but handedness')])
def _(ctx):
    src = ctx.src(MIRP)
    i = src.index('const STEPS = [')
    titles = re.findall(r"title: '(\d+) · ([^']*)'", src[i:src.index('\n];', i)])
    st = src[src.index('function start()'):]
    links = ("q.get('step')" in st and 's <= STEPS.length' in st and "q.get('mol') && BY[q.get('mol')]" in st
             and "stepIdx === 2 && q.get('do') === 'rotate'" in st and "stepIdx === 2 && q.get('do') === 'reflect'" in st)
    fmts = re.findall(r'data-fmt="(\w+)"', src)
    return [expect([int(n) for n, _ in titles] == [1, 2, 3, 4, 5], [t for _, t in titles], 'five steps', item='steps'),
            expect(links and mirdata(ctx)['chain'] == ['Abu', 'Nva', 'mAsp', 'Dab', 'Nle'], 'step 1–5, mol = one of the chain, do = rotate|reflect on step 3', 'deep links', item='deep links'),
            expect(fmts == ['sdfL', 'sdfD', 'json', 'png'], fmts, 'SDF ×2, JSON, PNG', item='exports')]


@claim('mirror.community-rule', S_MIR, 'The single-pixel-nearer reading is the community rule posted on the ASIS Discord on 13 June 2024',
       quotes=[(MIRP, '(the community rule, ASIS Discord, 13 June 2024)')])
def _(ctx):
    base = ctx.work / 'discord'
    if not base.exists():
        return SKIP('no local Discord dump')
    pat = re.compile(r"\[2024-06-13 [\d:]+\][^\[]{0,120}?__kaycee__:[^\[]{0,900}?single dot represents what.s in front", re.S)
    for p in sorted(base.glob('*.txt')):
        t = p.read_text(encoding='utf-8', errors='replace')
        m = pat.search(t)
        if m:
            snip = re.sub(r'\s+', ' ', m.group(0))
            return INFO(note=f'provenance located in a dump of the Discord channel, work/discord/{p.name}: “{snip[:60]}… {snip[-70:]}”',
                        computed=snip[1:17], claimed='13 June 2024')
    return WARN(note='no post of 13 June 2024 with the rule found in work/discord', claimed='13 June 2024')


# ######################################################################## References
@claim('refs.agree', S_REF, 'asis-references.json holds exactly the data of asis-refs.js (monomers, references, groups, provenance)',
       quotes=[(RD, '(generated from `asis-refs.js`)'), (RJS, 'single source of truth for the five decoded monomers'),
               (RJSON, '"chemistry": "ChEMBL v34 (EMBL-EBI)"')])
def _(ctx):
    R, J = refs_js(ctx), ctx.json_file(RJSON)
    pairs = [('monomers', R['MONOMERS'], J.get('monomers')), ('references', R['REFS'], J.get('references')),
             ('groups', R['GROUPS'], J.get('groups')), ('provenance', R['API']['provenance'], J.get('provenance'))]
    out = []
    for name, js, js_on in pairs:
        diff = [] if js == js_on else (sorted(set(js) ^ set(js_on)) if isinstance(js, dict) and isinstance(js_on, dict) else 'differs')
        if isinstance(js, dict) and isinstance(js_on, dict) and not diff and js != js_on:
            diff = [k for k in js if js[k] != js_on.get(k)]
        out.append(expect(js == js_on, f'{len(js)} entries, identical' if js == js_on else f'differ: {diff}', 'asis-refs.js', item=name))
    out.append(expect(set(J) == {'monomers', 'references', 'groups', 'provenance'}, sorted(J), 'the four blocks', item='keys'))
    return out


@claim('refs.cited', S_REF, 'Every reference cited exists: monomer citations, the groups of the references block, the README sources',
       quotes=[(RD, 'Sources: Kvenvolden et al. 1971 and Meierhenrich et al. 2004 (Murchison), Ring et al. 1972'),
               (RD, '(spark discharge), Georgiou 2018, Table 1 (meteoritic α-amino acids) — see `asis-refs.js`.')])
def _(ctx):
    R = refs_js(ctx)
    REFS, M, G = R['REFS'], R['MONOMERS'], R['GROUPS']
    cited = sorted({r for m in M.values() for r in m['refs']})
    grouped = [r for g in G for r in g['ids']]
    readme = {'Kvenvolden et al. 1971': 'kvenvolden1971', 'Meierhenrich et al. 2004': 'meierhenrich2004', 'Ring et al. 1972': 'ring1972', 'Georgiou 2018': 'georgiou2018'}
    rd_ok_ = {k: v in REFS and REFS[v]['cite'].split(' ')[0].rstrip(',') == k.split(' ')[0] and k.split(' ')[-1] in REFS[v]['cite'] for k, v in readme.items()}
    pm = [r['pmid'] for r in REFS.values()]
    dois = [r['doi'].lower() for r in REFS.values() if r['doi']]
    return [expect(set(cited) <= set(REFS), f'{len(cited)} ids cited by the five monomers, all defined', 'all exist', item='monomer citations'),
            expect(sorted(grouped) == sorted(REFS) and len(grouped) == len(set(grouped)), f'{len(grouped)} ids in {len(G)} groups; each of the {len(REFS)} references once',
                   'references block lists every reference', item='groups'),
            expect(all(rd_ok_.values()), rd_ok_, 'README sources defined in asis-refs.js', item='README sources'),
            expect(len(set(pm)) == len(pm) and len(set(dois)) == len(dois) and all(re.fullmatch(r'\d{6,9}', p) for p in pm)
                   and all(re.fullmatch(r'10\.\d{4,9}/\S+', d) for d in dois),
                   f'{len(pm)} distinct PMIDs, {len(dois)} distinct DOIs, well formed', 'identifiers', item='identifiers')]


@claim('refs.api', S_REF, 'README: asis-refs.js exposes window.ASIS_REFS with monomers, refs, groups, abioticLabel and the four functions',
       quotes=[(RD, '`window.ASIS_REFS` — `monomers`, `refs`, `groups`, `abioticLabel`, `refLink()`, `monomerLine()`, `sectionHTML()`, `chemblURL()`')])
def _(ctx):
    api = refs_js(ctx)['API']
    src = ctx.src(RJS)
    funcs = {f: re.search(r'function ' + f + r'\s*\(', src) is not None for f in ('refLink', 'monomerLine', 'sectionHTML', 'chemblURL')}
    want = ['monomers', 'refs', 'groups', 'abioticLabel', 'refLink', 'monomerLine', 'sectionHTML', 'chemblURL']
    return expect(all(k in api for k in want) and all(funcs.values()) and 'global.ASIS_REFS' in src,
                  sorted(api), 'the README names', note='keys of the object assigned to global.ASIS_REFS (window in a browser); the functions are defined')


@claim('refs.monomers', S_REF, 'asis-refs.js monomer records: names, formulas, MW and computed properties recomputed (RDKit); status lines',
       quotes=[(RJS, "Abu: { name: '2-aminobutyric acid', formula: 'C4H9NO2', mw: 103.12,"),
               (RJS, "props: { alogp: -0.19, psa: 63.3, hbd: 2, hba: 2, rotb: 2, qed: 0.51 }"),
               (RJS, "status: 'Meteoritic (Murchison) + spark-discharge · C4 rung of the +CH₂ ladder',"),
               (RJS, 'the glutamate-mutase metabolite is L-threo (2S,3S); D-erythro occurs in microcystins')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    from rdkit import Chem
    from rdkit.Chem import Crippen, QED
    M = refs_js(ctx)['MONOMERS']
    out = []
    for code in CHAIN:
        rec, m = M[code], drawn(ctx, code)
        h = Chem.RemoveHs(m)
        d = descriptors(m)
        got = {'name': can(NAME_SMILES[rec['name']], False) == drawn_const(ctx, code), 'formula': hill(m), 'mw': d['MW'],
               'props': {'alogp': round(Crippen.MolLogP(h), 2), 'psa': d['TPSA'], 'hbd': d['HBD'], 'hba': d['HBA'], 'rotb': d['RotB'], 'qed': round(QED.qed(h), 2)}}
        want = {'name': True, 'formula': rec['formula'], 'mw': rec['mw'], 'props': rec['props']}
        out.append(expect(got == want, got, want, item=code, note='name read as IUPAC; RDKit MolWt, Crippen logP, TPSA, HBD, HBA, rotatable bonds, QED'))
    rung = {c: re.search(r'C(\d) rung', M[c]['status']) for c in ('Abu', 'Nva', 'Nle')}
    out.append(expect(all(int(rung[c].group(1)) == hill_counts(hill(drawn(ctx, c)))['C'] for c in rung), {c: rung[c].group(0) for c in rung},
                      'carbon counts', item='rungs'))
    K, W, ery = erythro_check(ctx)
    out.append(expect(ery and 'erythro' in M['mAsp']['status'] and '(2S,3S)' in M['mAsp']['status'], f'{K} / {W}: erythro; L-threo is (2S,3S)',
                      'drawn erythro; L-threo (2S,3S)', item='mAsp status'))
    bmaa = Chem.AddHs(Chem.MolFromSmiles('CNCC(N)C(=O)O'))
    out.append(expect('BMAA isomer' in M['Dab']['status'] and hill(bmaa) == hill(drawn(ctx, 'Dab')), 'C4H10N2O2 both', 'Dab a BMAA isomer', item='Dab status'))
    return out


@claim('refs.roles', S_REF, 'ChEMBL roles and origin labels are consistent: "drawn" is the L (L-erythro) record; strong = meteoritic + Ring 1972; mAsp listed only',
       quotes=[(RJS, 'ChEMBL: `drawn` is the record of the isomer the drawing gives under the'),
               (RJS, 'strong — meteoritic AND a spark-discharge product (Abu, Nva, Nle, Dab):'),
               (RJS, 'listed — listed among meteoritic α-amino acids (Georgiou 2018, Table 1)'),
               (RJS, 'ChEMBL has no stereo-free record for Nva, Nle or mAsp.'),
               (RJS, "L_threo: 'CHEMBL76739', L_erythro: 'CHEMBL77388', drawn: 'CHEMBL77388'"),
               (RD, '| meteoritic + spark-discharge |'), (RD, '| Nle | norleucine | C₆H₁₃NO₂ | 1 | listed as meteoritic + spark-discharge |'),
               (RD, '| listed as meteoritic; not a spark-discharge product. Drawn as the erythro isomer (the glutamate-mutase metabolite is L-threo) |'),
               (RD, '| meteoritic (Murchison) + spark-discharge; also cyanobacterial |')])
def _(ctx):
    R = refs_js(ctx)
    readme = {}
    for line in ctx.src(RD).split('\n'):
        cells = [c.strip() for c in line.strip().strip('|').split('|')]
        if len(cells) == 5 and cells[0] in CHAIN:
            readme[cells[0]] = cells[4]
    M0 = R['MONOMERS']
    agree = {c: (('not a spark-discharge' in readme[c]) == (M0[c]['abiotic'] == 'listed') and 'spark-discharge' in readme[c]
                 and ('listed as meteoritic' in readme[c]) == M0[c]['status'].lower().startswith('listed')
                 and ('cyanobacterial' in readme[c]) == ('cyanobacteria' in M0[c]['status'])) for c in CHAIN}
    M, LAB = R['MONOMERS'], R['ABIOTIC_LABEL']
    drawn_ok = {c: M[c]['chembl']['drawn'] == (M[c]['chembl'].get('L_erythro') if c == 'mAsp' else M[c]['chembl'].get('L')) for c in CHAIN}
    nostereo = {c: M[c]['chembl'].get('constitution') for c in ('Nva', 'Nle', 'mAsp')}
    lit = dict(literature_support(ctx))
    labels = {c: M[c]['abiotic'] for c in CHAIN}
    return [expect(all(drawn_ok.values()), {c: M[c]['chembl']['drawn'] for c in CHAIN}, 'the L kit (mAsp L-erythro, (2S,3R))', item='drawn records'),
            expect(all(v is None for v in nostereo.values()), nostereo, 'no constitution record given', item='Nva, Nle, mAsp'),
            expect(labels == {'Abu': 'strong', 'Nva': 'strong', 'Nle': 'strong', 'mAsp': 'listed', 'Dab': 'strong'} and all(lit.values()) and set(labels.values()) <= set(LAB),
                   labels, 'strong ×4 (meteoritic + Ring 1972), mAsp listed', item='origin labels and their citations'),
            expect(len(agree) == 5 and all(agree.values()), agree, 'README origin column = asis-refs.js status', item='README table, origin column')]


# ---------------------------------------------------------------------- online: ChEMBL, PubMed, Crossref
def chembl_record(ctx, cid):
    return json.loads(ctx.fetch(f'https://www.ebi.ac.uk/chembl/api/data/molecule/{cid}.json'))


def standardised(smi):
    """(isomeric, non-isomeric) canonical SMILES of the parent: largest fragment, neutralised."""
    from rdkit import Chem
    from rdkit.Chem.MolStandardize import rdMolStandardize
    m = Chem.MolFromSmiles(smi)
    m = rdMolStandardize.Uncharger().uncharge(rdMolStandardize.LargestFragmentChooser().choose(m))
    return Chem.MolToSmiles(m), Chem.MolToSmiles(m, isomericSmiles=False)


def masp_isomer(config):
    from rdkit import Chem
    from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers
    for iso in EnumerateStereoisomers(Chem.MolFromSmiles('CC(C(=O)O)C(N)C(=O)O')):
        if masp_config(iso) == config:
            return Chem.MolToSmiles(iso)


@claim('refs.chembl', S_REF, 'Online (ChEMBL): every ChEMBL id is the compound and stereoisomer its role says; the "drawn" records are the drawing read by K',
       quotes=[(RJS, "L: 'CHEMBL1230782', D: 'CHEMBL553426', drawn: 'CHEMBL1230782'"),
               (RJS, "L_threo: 'CHEMBL76739', L_erythro: 'CHEMBL77388', drawn: 'CHEMBL77388'"),
               (IDXP, 'Each card carries the ChEMBL record of the isomer drawn and its primary literature.'),
               (IDXP, 'Monomer chemistry & literature: verified against ChEMBL (EMBL-EBI) and PubMed')], cost='online')
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    M = refs_js(ctx)['MONOMERS']
    out = []
    for code in CHAIN:
        rec = M[code]
        want = {'constitution': ('flat', drawn_const(ctx, code)), 'L': ('iso', drawn_iso(ctx, code, 'K')), 'D': ('iso', drawn_iso(ctx, code, 'W')),
                'drawn': ('iso', drawn_iso(ctx, code, 'K')), 'L_erythro': ('iso', drawn_iso(ctx, code, 'K')),
                'L_threo': ('iso', masp_isomer('(2S,3S)') if code == 'mAsp' else None)}
        for role, cid in rec['chembl'].items():
            if not cid:
                continue
            j = chembl_record(ctx, cid)
            smi = (j.get('molecule_structures') or {}).get('canonical_smiles')
            if not smi:
                out.append(FAIL(None, cid, note='no structure in the record', item=f'{code} {role}'))
                continue
            iso, flat = standardised(smi)
            kind, w = want[role]
            ok = (flat == w and '@' not in iso) if kind == 'flat' else iso == can(w)
            label = masp_config(Chem_from(iso)) if code == 'mAsp' else ''
            out.append(expect(ok, f"{cid} {j.get('pref_name')}: {iso} {label}".strip(), f'{role}: ' + ('no stereo' if kind == 'flat' else w), item=f'{code} {role}'))
        j = chembl_record(ctx, rec['chembl']['drawn'])
        p = j.get('molecule_properties') or {}
        got = {'mw': float(p.get('full_mwt') or 'nan'), 'alogp': float(p.get('alogp') or 'nan'), 'psa': float(p.get('psa') or 'nan'),
               'hbd': p.get('hbd'), 'hba': p.get('hba'), 'rotb': p.get('rtb'), 'qed': float(p.get('qed_weighted') or 'nan')}
        stated = dict(rec['props'], mw=rec['mw'])
        tol = {'mw': 0.006, 'alogp': 0.006, 'psa': 0.06, 'qed': 0.006}
        bad = [k for k in stated if (abs(got[k] - stated[k]) > tol[k] if k in tol else got[k] != stated[k])]
        out.append(expect(not bad, got, stated, note='molecule_properties of the drawn record' + (f'; differ: {bad}' if bad else ''), item=f'{code} properties'))
    return out


def Chem_from(smi):
    from rdkit import Chem
    return Chem.MolFromSmiles(smi)


@claim('refs.chembl-nostereo', S_REF, 'Online (ChEMBL): no stereo-free record exists for Nva, Nle or mAsp', cost='online',
       quotes=[(RJS, 'ChEMBL has no stereo-free record for Nva, Nle or mAsp.')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    from rdkit import Chem
    out = []
    for code in ('Nva', 'Nle', 'mAsp'):
        key = Chem.MolToInchiKey(Chem.MolFromSmiles(drawn_const(ctx, code)))
        j = json.loads(ctx.fetch('https://www.ebi.ac.uk/chembl/api/data/molecule.json?limit=100&molecule_structures__standard_inchi_key__startswith=' + key[:14]))
        recs = [(m['molecule_chembl_id'], (m.get('molecule_structures') or {}).get('standard_inchi_key', '')) for m in j.get('molecules', [])]
        flat = [cid for cid, k in recs if k == key]
        out.append(expect(not flat, f'{len(recs)} records with skeleton {key[:14]}: ' + ', '.join(f'{c} ({k[15:25]})' for c, k in recs),
                          'none stereo-free (' + key[15:25] + ')', item=code))
    return out


def parse_cite(cite):
    m = re.match(r'^(?P<authors>.+?) (?P<year>\d{4}), (?P<journal>.+?) (?P<vol>\(?\w+\)?):(?P<page>\w+)(?: \(review\))?$', cite)
    if not m:
        return None
    first = re.split(r',| & | et al\.', m.group('authors'))[0].strip()
    return {'first': first, 'year': int(m.group('year')), 'journal': m.group('journal'), 'vol': m.group('vol').strip('()'), 'page': m.group('page')}


def fold(s):
    import unicodedata
    return ''.join(c for c in unicodedata.normalize('NFKD', s) if not unicodedata.combining(c)).lower()


@claim('refs.pubmed', S_REF, 'Online (NCBI E-utilities): each PMID is the article cited — first author, year, volume, first page, and its DOI',
       quotes=[(RJS, "kvenvolden1970: { cite: 'Kvenvolden et al. 1970, Nature 228:923', doi: '10.1038/228923a0', pmid: '5482102' },"),
               (RD, 'Single source of truth for chemistry (ChEMBL, EMBL-EBI) and literature (PubMed/DOI) citations.')], cost='online')
def _(ctx):
    REFS = refs_js(ctx)['REFS']
    ids = ','.join(r['pmid'] for r in REFS.values())
    res = json.loads(ctx.fetch(f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id={ids}'))['result']
    out = []
    for rid, r in REFS.items():
        c, s = parse_cite(r['cite']), res.get(r['pmid'])
        if not s or 'error' in s:
            out.append(FAIL(None, r['pmid'], note='PMID not found', item=rid))
            continue
        first = s['authors'][0]['name'].rsplit(' ', 1)[0] if s.get('authors') else ''
        years = {int(x[:4]) for x in (s.get('pubdate', ''), s.get('epubdate', '')) if re.match(r'\d{4}', x or '')}
        pages = (s.get('pages') or '').split('-')[0]
        doi = next((a['value'] for a in s.get('articleids', []) if a['idtype'] == 'doi'), None)
        checks = {'author': fold(first) == fold(c['first']), 'year': c['year'] in years,
                  'volume': c['vol'] in (s.get('volume'), s.get('issue')), 'page': pages == c['page'] or pages.lstrip('e') == c['page'].lstrip('e'),
                  'doi': (doi or '').lower() == (r['doi'] or '').lower() if r['doi'] else True}
        bad = [k for k, v in checks.items() if not v]
        got = f"{first} {sorted(years)}, {s.get('source')} {s.get('volume') or s.get('issue')}:{s.get('pages')} doi {doi} — “{s.get('title', '')[:90]}”"
        out.append(expect(not bad, got, r['cite'], note=f'differs: {bad}' if bad else '', item=rid))
    return out


@claim('refs.crossref', S_REF, 'Online (Crossref): each DOI resolves to the article cited — first author, year, volume, first page', cost='online',
       quotes=[(RJS, "ring1972: { cite: 'Ring, Wolman, Friedmann & Miller 1972, PNAS 69:765', doi: '10.1073/pnas.69.3.765', pmid: '4501592' },")])
def _(ctx):
    import time
    REFS = refs_js(ctx)['REFS']
    out = []
    for rid, r in REFS.items():
        if not r['doi']:
            out.append(INFO('no DOI given (PMID only)', item=rid))
            continue
        c = parse_cite(r['cite'])
        try:
            msg = json.loads(ctx.fetch('https://api.crossref.org/works/' + urllib.parse.quote(r['doi'], safe='/')))['message']
        except Exception as e:                                    # a DOI unknown to Crossref answers 404
            out.append(FAIL(None, r['doi'], note=f'Crossref: {type(e).__name__}: {e}', item=rid))
            continue
        time.sleep(0.2)
        fam = (msg.get('author') or [{}])[0].get('family', '')
        years = {d['date-parts'][0][0] for k in ('issued', 'published-print', 'published-online') for d in [msg.get(k) or {}] if d.get('date-parts') and d['date-parts'][0][0]}
        page = (msg.get('page') or msg.get('article-number') or '').split('-')[0]
        checks = {'author': fold(fam) == fold(c['first']), 'year': c['year'] in years, 'volume': c['vol'] in (msg.get('volume'), msg.get('issue')),
                  'page': page.lstrip('e') == c['page'].lstrip('e') if page else True}
        bad = [k for k, v in checks.items() if not v]
        if not page:
            bad_note = 'Crossref gives no page or article number (checked on PubMed)'
        else:
            bad_note = ''
        got = f"{fam} {sorted(years)}, {(msg.get('container-title') or [''])[0]} {msg.get('volume') or msg.get('issue')}:{page or '-'} — “{(msg.get('title') or [''])[0][:90]}”"
        out.append(expect(not bad, got, r['cite'], note=(f'differs: {bad}' if bad else bad_note), item=rid))
    return out


@claim('refs.chembl-version', S_REF, 'Online (ChEMBL): the release the identifiers were pulled from, against the current one', cost='online',
       quotes=[(RJS, "provenance: { chemistry: 'ChEMBL v34 (EMBL-EBI)', literature: 'PubMed', pulled: '2026-07-08', revised: '2026-11-30' }")])
def _(ctx):
    j = json.loads(ctx.fetch('https://www.ebi.ac.uk/chembl/api/data/status.json'))
    return INFO(f"the API serves {j.get('chembl_db_version')}, released {j.get('chembl_release_date')}; the page says v34, pulled 2026-07-08 "
                '(a local v34 copy cannot be told apart from here). Every identifier and property was checked against the current release (refs.chembl)',
                computed=j.get('chembl_db_version'), claimed='ChEMBL v34')


# ######################################################################## Home page chemistry (index.html)
@claim('homechem.descriptors', S_HOME, 'index.html data: descriptors of the five monomers and of the linear pentapeptide (RDKit)',
       quotes=[(IDXP, '"code": "PEP", "name": "linear pentapeptide", "formula": "C24H44N6O8", "MW": 544.65, "TPSA": 243.0, "HBD": 8, "HBA": 8, "RotB": 19')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    out = []
    for d in idxdata(ctx)['descriptors']:
        m = site_mol(idxdata(ctx)['linear']) if d['code'] == 'PEP' else drawn(ctx, d['code'])
        got = dict(descriptors(m), formula=hill(m))
        nm = d['name'] == 'linear pentapeptide' if d['code'] == 'PEP' else can(NAME_SMILES[d['name']], False) == drawn_const(ctx, d['code'])
        want = {k: d[k] for k in ('formula', 'MW', 'TPSA', 'HBD', 'HBA', 'RotB')}
        out.append(expect(got == want and nm, got, want, item=d['code'], note='RDKit; ' + ('the 3D model of index.html' if d['code'] == 'PEP' else 'the drawn molecule')))
    return out


@claim('homechem.units', S_HOME, 'index.html data: the five building blocks (C, N, O, H, COOH, NH2) are the drawn molecules',
       quotes=[(IDXP, '"monomer_units": [{"code": "Abu", "C": 4, "N": 1, "O": 2, "H": 9, "COOH": 1, "NH2": 1}')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    got = {}
    for k in CHAIN:
        m = drawn(ctx, k)
        c = hill_counts(hill(m))
        got[k] = {'code': k, 'C': c['C'], 'N': c['N'], 'O': c['O'], 'H': c['H'], 'COOH': len(carboxyls(m)), 'NH2': len(amines(m))}
    units = {u['code']: u for u in idxdata(ctx)['monomer_units']}
    return [expect_eq({k: units[k] for k in CHAIN}, got), expect(idxdata(ctx)['monomer_units'] == labdata(ctx)['monomer_units'], 'same as the lab', 'one table', item='lab')]


@claim('homechem.kit', S_HOME, 'index.html 3D stage: the kit models (drawn molecules, L kit), all 52 hydrogens, the six C=O as double rods',
       quotes=[(RD, '**all 52 hydrogens shown**, and **double bonds drawn as double rods** (the 6 carbonyls).')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    kit = idxdata(ctx)['kit']
    ok = {m['code']: isomorphic(site_mol(m), drawn(ctx, m['code'])) and stereo3d(site_mol(m))[1] == drawn_iso(ctx, m['code'], 'K') for m in kit}
    nH = sum(1 for m in kit for a in m['atoms'] if a['el'] == 'H')
    dbl = [m['atoms'][b['a']]['el'] + m['atoms'][b['b']]['el'] for m in kit for b in m['bonds'] if b['order'] == 2]
    src = ctx.src(IDXP)
    draws_all = 'm.atoms.forEach((a,i)=>' in src and 'if(order>=2)' in src and 'one(0.06, off); one(0.06, off.clone().negate());' in src
    return [expect(all(ok.values()), ok, 'drawn graphs with the stereo of reading K', item='models'),
            expect(nH == 52 and len(dbl) == 6 and all(sorted(x) == ['C', 'O'] for x in dbl) and draws_all,
                   f'{nH} H atoms, all rendered; {len(dbl)} order-2 bonds, all C=O, drawn as two parallel rods', '52 H; 6 carbonyls as double rods', item='stage')]


@claim('homechem.linear', S_HOME, 'index.html data: the linear pentapeptide model (C24H44N6O8, 82 atoms, 81 bonds, 6 stereocentres with their hydrogens)',
       quotes=[(IDXP, '"linear": {"formula": "C24H44N6O8"'), (IDXP, '"stereocenters": [1, 7, 14, 15, 23, 30]')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    g = idxdata(ctx)['linear']
    m = site_mol(g)
    wedge = all(el(m, g['wedge'][str(c)]) == 'H' and g['wedge'][str(c)] in neighbours(m, c) for c in g['stereocenters'])
    e0, gmax, emin, dmax = mmff(m)
    return [expect((hill(m), m.GetNumAtoms(), m.GetNumBonds(), g['formula']) == ('C24H44N6O8', 82, 81, 'C24H44N6O8'),
                   f'{hill(m)}, {m.GetNumAtoms()} atoms, {m.GetNumBonds()} bonds', 'C24H44N6O8, 82, 81', item='model'),
            expect(sorted(g['stereocenters']) == chiral_centres(m) and wedge, g['stereocenters'], 'RDKit stereocentres, each wedge an H on its centre', item='stereocentres'),
            expect(const_smiles(m) == drawn_peptide_smiles(ctx) and stereo3d(m)[1] == drawn_peptide_smiles(ctx, 'K'),
                   'the drawn monomers joined Abu→Nle, stereo of reading K', 'reference assembly', item='constitution and stereo'),
            expect(g['atoms'] == labdata(ctx)['geom']['linear']['atoms'] and dmax < 0.01, f'= the lab model; MMFF94 minimum (re-minimisation ≤ {dmax:.3f} Å)', 'MMFF94', item='geometry')]


@claim('homechem.closed-loop', S_HOME, 'Closed loop: drawn heavy-atom graphs are graph-isomorphic to the MMFF94 models (5/5, 37/37 bonds); canonical SMILES match 5/5',
       quotes=[(IDXP, 'deterministic check: heavy-atom graphs graph-isomorphic to MMFF94 for 5/5 monomers (37/37 bonds)'),
               (IDXP, 'RDKit valence → canonical SMILES match reference for all five'),
               (RD, '(37 heavy–heavy edges + 6 carbonyl second-strokes + 52 bonds to hydrogen = 95'),
               (RD, 'size-3 segments) yields graphs that are element-labelled **graph-isomorphic to the MMFF94'),
               (RD, 'reference for 5/5 monomers**, and RDKit canonical SMILES match the reference **5/5**.'),
               (RD, 'the closed-loop pixel → SMILES validation (5/5, a deterministic RDKit check).'),
               (RD, 'the closed-loop 5/5 pixel → SMILES check.')])
def _(ctx):
    if not rd_ok(ctx):
        return SKIP('RDKit missing')
    from rdkit import Chem
    pic = ctx.picture()
    iso, bonds, smi = 0, 0, 0
    for m in idxdata(ctx)['kit']:
        ref = Chem.RemoveHs(site_mol(m))
        dr = Chem.RemoveHs(drawn(ctx, m['code']))
        if isomorphic(ref, dr):
            iso += 1
            match = ref.GetSubstructMatch(dr)
            bonds += sum(1 for b in dr.GetBonds() if ref.GetBondBetweenAtoms(match[b.GetBeginAtomIdx()], match[b.GetEndAtomIdx()]) is not None
                         and ref.GetBondBetweenAtoms(match[b.GetBeginAtomIdx()], match[b.GetEndAtomIdx()]).GetBondType() == b.GetBondType())
        smi += Chem.MolToSmiles(ref) == Chem.MolToSmiles(dr)
    nb = sum(Chem.RemoveHs(drawn(ctx, k)).GetNumBonds() for k in CHAIN)
    segs = (len(pic['heavy_pairs']), sum(1 for v in pic['heavy_pairs'].values() if v == 2), len(pic['h_of']), len(pic['dashes']))
    return [expect((iso, bonds, nb) == (5, 37, 37), f'{iso}/5 isomorphic (elements and bond orders), {bonds}/{nb} heavy bonds mapped', '5/5, 37/37', item='graph isomorphism'),
            expect_eq(smi, 5, note='canonical SMILES of the drawn graph = of the MMFF94 model (heavy atoms)', item='canonical SMILES'),
            expect(segs[0] + segs[1] + segs[2] == segs[3] == 95 and segs[:3] == (37, 6, 52), f'{segs[0]} + {segs[1]} + {segs[2]} = {sum(segs[:3])}; {segs[3]} size-3 components',
                   '37 + 6 + 52 = 95', item='segments')]


@claim('homechem.literature', S_HOME, 'Home page step 5: the origin statements are backed by the citations attached in asis-refs.js; each card names the ChEMBL record of the isomer drawn',
       quotes=[(IDXP, 'all five are listed among meteoritic α-amino acids'),
               (IDXP, 'with Dab they are also Miller–Urey spark-discharge products, and Dab was identified in the Murchison meteorite (it is also made by cyanobacteria'),
               (IDXP, 'not the L- threo one made by glutamate mutase'),
               (IDXP, 'Each card carries the ChEMBL record of the isomer drawn and its primary literature.')])
def _(ctx):
    lit = literature_support(ctx)
    src = ctx.src(RJS)
    fn = src[src.index('function monomerLine'):src.index('function sectionHTML')]
    card = 'chemblURL(m.chembl.drawn)' in fn and 'm.refs.slice(0, 2).map(refLink)' in fn
    K, W, ery = erythro_check(ctx)
    return [expect(all(ok for _, ok in lit), '; '.join(f'{t}: {"yes" if ok else "NO"}' for t, ok in lit), 'cited', item='citations'),
            INFO('the content of the cited articles is not recomputable offline; refs.pubmed and refs.crossref (online) check that each '
                 'identifier is the article cited and report its title', item='literature'),
            expect(ery, f'drawn: {K} or {W} (erythro); L-threo = (2S,3S)', 'not L-threo', item='mAsp'),
            expect(card, 'monomerLine() shows chembl.drawn and the first two references of each monomer', 'ChEMBL record of the isomer drawn + literature', item='cards')]
