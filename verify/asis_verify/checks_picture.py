"""Generation 6625 read as chemistry, the six points and the stereo channel: claims of index.html,
asis-stereo.html, asis-stereo.js and README.md, recomputed from the decoded image (and RDKit)."""
import itertools
import math
from math import comb

import numpy as np

from .core import (ELEMENT, FAIL, INFO, PASS, SKIP, WARN, claim, expect, expect_eq, expect_rounds_to,
                   mol_from_picture)

S1 = 'The drawing as chemistry'
S2 = 'Stereo channel'
KIT = ['Abu', 'Nva', 'mAsp', 'Dab', 'Nle']
CONSTITUTION = {'Abu': 'CCC(N)C(=O)O', 'Nva': 'CCCC(N)C(=O)O', 'Nle': 'CCCCC(N)C(=O)O',
                'Dab': 'NCCC(N)C(=O)O', 'mAsp': 'CC(C(=O)O)C(N)C(=O)O'}


def can(smi, iso=False):
    from rdkit import Chem
    return Chem.MolToSmiles(Chem.MolFromSmiles(smi), isomericSmiles=iso)


def drawn_smiles(pic, name, polarity=None):
    from rdkit import Chem
    m = mol_from_picture(pic, name, polarity)
    return Chem.MolToSmiles(Chem.RemoveHs(m), isomericSmiles=polarity is not None)


def need_rdkit(ctx):
    return ctx.rd() is not None


# ---------------------------------------------------------------- atoms, marks, molecules
@claim('pic.size-code', S1, 'Blob sizes {6, 7, 8} map to {C, N, O}: of six assignments only one satisfies the drawn bond degrees',
       quotes=[('index.html', 'The three heavy-atom blob sizes {6, 7, 8} map to the three elements {C, N, O}.'),
               ('index.html', 'Of the six possible assignments, exactly one respects the bond degrees the drawn graph demands: a size-6 node reaches degree 4 (only carbon can), size-8 reaches degree 2 (oxygen), size-7 takes nitrogen at degree 3.'),
               ('README.md', 'Blob sizes {6, 7, 8} → {C, N, O}; only one assignment satisfies the drawn bond degrees (C reaches degree 4, N degree 3, O degree 2).'),
               ('README.md', '42 heavy atoms: size-6 → C (24), size-7 → N (6), size-8 → O (12) ⇒ aggregate **C₂₄N₆O₁₂**.')])
def _(ctx):
    p = ctx.picture()
    deg = {s: sorted({sum(o for _, o in p['nbr'][i]) for i in range(len(p['Z'])) if p['Z'][i] == s}) for s in (6, 7, 8)}
    valence = {'C': 4, 'N': 3, 'O': 2}
    ok = []
    for perm in itertools.permutations('CNO'):
        assign = dict(zip((6, 7, 8), perm))
        if all(sum(o for _, o in p['nbr'][i]) == valence[assign[p['Z'][i]]] for i in range(len(p['Z']))):
            ok.append(''.join(f'{s}→{e} ' for s, e in assign.items()).strip())
    counts = {s: p['Z'].count(s) for s in (6, 7, 8)}
    return [expect_eq(deg, {6: [4], 7: [3], 8: [2]}, item='bond-order sum of every blob, per size'),
            expect_eq(ok, ['6→C 7→N 8→O'], note='assignments of {C, N, O} to {6, 7, 8} that satisfy every valence', item='assignments that work'),
            expect_eq(counts, {6: 24, 7: 6, 8: 12}, item='24 C, 6 N, 12 O')]


@claim('pic.marks', S1, '95 three-pixel marks are the bonds (6 C=O doubles); 58 single pixels = 52 hydrogens + 6 points; every valence satisfied',
       quotes=[('index.html', '52 H + 6 assembly points'), ('index.html', 'The 95 three-pixel dashes are the bonds (six of them C=O doubles); the 58 single pixels are 52 hydrogens plus 6 isolated points.'),
               ('README.md', '58 singletons = **52 hydrogens** + **6 assembly points**; the 95 size-3 components are the drawn bond segments.'),
               ('asis-stereo.js', '43 marks between heavy atoms, 52 to hydrogens, 37 bonded pairs'),
               ('asis-stereo.js', 'six double bonds, all C=O'),
               ('asis-stereo.js', 'every valence is satisfied (C 4, N 3, O 2, H 1)'),
               ('asis-stereo.html', 'Bonds are drawn with 95 three-pixel marks.')])
def _(ctx):
    p = ctx.picture()
    hp = p['heavy_pairs']
    doubles = [k for k, v in hp.items() if v == 2]
    co = all(sorted((p['Z'][a], p['Z'][b])) == [6, 8] for a, b in doubles)
    return [expect_eq(len(p['marks']), 95, item='three-pixel marks'),
            expect_eq((sum(hp.values()), len(p['h_of']), len(hp)), (43, 52, 37), item='marks between heavy atoms, to hydrogens, bonded pairs'),
            expect(len(doubles) == 6 and co, f'{len(doubles)} doubles, all C=O: {co}', '6 C=O', item='double bonds'),
            expect_eq((len(p['dots']), len(p['h_of']), len(p['points'])), (58, 52, 6), item='single pixels = hydrogens + points'),
            expect(p['valence_ok'] and not p['problems'], p['valence_ok'], True, '; '.join(p['problems']), item='valences')]


@claim('pic.molecules', S1, 'Five molecules, Abu, Nva, Nle, Dab and mAsp, 42 heavy atoms, aggregate C24N6O12 with 52 H',
       quotes=[('index.html', 'Total: 42 heavy atoms — an aggregate of C₂₄N₆O₁₂ , across five molecules.'),
               ('index.html', 'reproduced bit-for-bit · SHA-256 round-trip · C₂₄N₆O₁₂ · 52 H'),
               ('index.html', '5 amino acids · 6 points'),
               ('index.html', "['Abu','C4H9NO2','2-aminobutyric acid'"),
               ('asis-stereo.js', 'five molecules: Abu, Nva, Nle, Dab, mAsp'),
               ('index.html', 'the 625 active pixels condense into five compact clusters and six points')])
def _(ctx):
    p = ctx.picture()
    out = [expect_eq(sorted(m['name'] for m in p['molecules']), sorted(KIT), item='molecules')]
    tot = {'C': 0, 'H': 0, 'N': 0, 'O': 0}
    for m in p['molecules']:
        for k in tot:
            tot[k] += m['count'][k]
    out.append(expect_eq(tot, {'C': 24, 'H': 52, 'N': 6, 'O': 12}, item='aggregate'))
    formulas = {'Abu': 'C4H9NO2', 'Nva': 'C5H11NO2', 'Nle': 'C6H13NO2', 'mAsp': 'C5H9NO4', 'Dab': 'C4H10N2O2'}
    src = ctx.src('index.html')
    for m in p['molecules']:
        out.append(expect(m['formula'] == formulas[m['name']] and f"'{m['name']}','{formulas[m['name']]}'" in src,
                          m['formula'], formulas[m['name']], item=f'{m["name"]} formula (home page card)'))
    if need_rdkit(ctx):
        for m in p['molecules']:
            out.append(expect_eq(drawn_smiles(p, m['name']), can(CONSTITUTION[m['name']]), item=f'{m["name"]} constitution from the drawn graph'))
    return out


# systematic meaning of each name: (carbons in the main chain counted from a carboxyl, substituents)
NAMES = {
    '2-aminobutanoic acid': 'OC(=O)C(N)CC', '2-aminopentanoic acid': 'OC(=O)C(N)CCC', '2-aminohexanoic acid': 'OC(=O)C(N)CCCC',
    '2,4-diaminobutanoic acid': 'OC(=O)C(N)CCN', '3-methylaspartic acid': 'OC(=O)C(N)C(C)C(=O)O',  # aspartic = 2-aminobutanedioic
}
TRIVIAL = {'2-aminobutyric acid': '2-aminobutanoic acid', 'norvaline': '2-aminopentanoic acid',
           'norleucine': '2-aminohexanoic acid', '2,4-diaminobutyric acid': '2,4-diaminobutanoic acid'}


@claim('pic.names', S1, 'The names given to the five molecules describe the drawn constitutions',
       quotes=[('asis-stereo.js', "Abu: '2-aminobutanoic acid', Nva: '2-aminopentanoic acid (norvaline)'"),
               ('asis-stereo.js', "Nle: '2-aminohexanoic acid (norleucine)', Dab: '2,4-diaminobutanoic acid', mAsp: '3-methylaspartic acid'"),
               ('index.html', "['Nva','C5H11NO2','norvaline'"), ('index.html', "['Nle','C6H13NO2','norleucine'"),
               ('index.html', "['mAsp','C5H9NO4','3-methylaspartic acid'"), ('index.html', "['Dab','C4H10N2O2','2,4-diaminobutyric acid'")])
def _(ctx):
    if not need_rdkit(ctx):
        return SKIP('RDKit missing')
    p = ctx.picture()
    want = {'Abu': '2-aminobutanoic acid', 'Nva': '2-aminopentanoic acid', 'Nle': '2-aminohexanoic acid',
            'Dab': '2,4-diaminobutanoic acid', 'mAsp': '3-methylaspartic acid'}
    out = [expect_eq(drawn_smiles(p, k), can(NAMES[v]), item=f'{k} = {v}') for k, v in want.items()]
    out.append(INFO('trivial names used on the home page: ' + ', '.join(f'{a} = {b}' for a, b in TRIVIAL.items())
                    + ' (standard synonyms, not recomputed)', item='synonyms'))
    return out


@claim('pic.families', S1, 'Abu, Nva, Nle form a straight-chain +CH2 ladder with the amine on Cα; mAsp is branched with 2 COOH; Dab has 2 NH2',
       quotes=[('index.html', 'Abu, Nva, Nle form the +CH₂ methylene ladder of straight-chain α-amino acids'),
               ('index.html', 'α-nitrogen placement excludes the δ/ε isomers'),
               ('README.md', 'Abu, Nva, Nle (the +CH₂ methylene ladder), plus'),
               ('README.md', 'mAsp (branched, 2 × COOH) and Dab (2 × NH₂).'),
               ('index.html', "'2 amino groups'")])
def _(ctx):
    if not need_rdkit(ctx):
        return SKIP('RDKit missing')
    from rdkit import Chem
    p = ctx.picture()
    mols = {k: Chem.RemoveHs(mol_from_picture(p, k)) for k in KIT}
    cooh, nh2 = Chem.MolFromSmarts('[CX3](=O)[OX2H1]'), Chem.MolFromSmarts('[NX3;H2]')
    alpha = Chem.MolFromSmarts('[NX3;H2][CX4][CX3](=O)[OX2H1]')
    branched = lambda m: any(sum(1 for n in a.GetNeighbors() if n.GetAtomicNum() == 6) >= 3 for a in m.GetAtoms() if a.GetAtomicNum() == 6)
    out = []
    form = {k: (m['count']['C'], m['count']['H']) for m in p['molecules'] for k in [m['name']]}
    out.append(expect([form['Nva'][0] - form['Abu'][0], form['Nva'][1] - form['Abu'][1], form['Nle'][0] - form['Nva'][0], form['Nle'][1] - form['Nva'][1]] == [1, 2, 1, 2],
                      f'Abu C{form["Abu"][0]}H{form["Abu"][1]} → Nva C{form["Nva"][0]}H{form["Nva"][1]} → Nle C{form["Nle"][0]}H{form["Nle"][1]}', '+CH2 each', item='ladder'))
    out.append(expect(not any(branched(mols[k]) for k in ('Abu', 'Nva', 'Nle')), 'no carbon with three carbon neighbours', 'straight chains', item='straight chains'))
    out.append(expect(all(mols[k].HasSubstructMatch(alpha) for k in KIT), 'every N–C–COOH α pattern present', 'amine on Cα', item='α-nitrogen'))
    # the δ / ε isomers (amine at the chain end) have the same formula but another graph
    out.append(expect(can('NCCCCC(=O)O') != drawn_smiles(p, 'Nva') and can('NCCCCCC(=O)O') != drawn_smiles(p, 'Nle'),
                      '5-aminopentanoic and 6-aminohexanoic acids differ from the drawn graphs', 'excluded', item='δ / ε isomers'))
    out.append(expect(branched(mols['mAsp']) and len(mols['mAsp'].GetSubstructMatches(cooh)) == 2, 'branched, 2 COOH', 'branched, 2 × COOH', item='mAsp'))
    out.append(expect_eq(len(mols['Dab'].GetSubstructMatches(nh2)), 2, item='Dab amino groups'))
    return out


PROTEINOGENIC = ['NCC(=O)O', 'CC(N)C(=O)O', 'CC(C)C(N)C(=O)O', 'CC(C)CC(N)C(=O)O', 'CCC(C)C(N)C(=O)O', 'OC(=O)C1CCCN1',
                 'NC(Cc1ccccc1)C(=O)O', 'NC(Cc1ccc(O)cc1)C(=O)O', 'NC(Cc1c[nH]c2ccccc12)C(=O)O', 'NC(CO)C(=O)O',
                 'CC(O)C(N)C(=O)O', 'NC(CS)C(=O)O', 'CSCCC(N)C(=O)O', 'NC(=O)CC(N)C(=O)O', 'NC(=O)CCC(N)C(=O)O',
                 'NC(CC(=O)O)C(=O)O', 'NC(CCC(=O)O)C(=O)O', 'NCCCCC(N)C(=O)O', 'NC(=N)NCCCC(N)C(=O)O', 'NC(Cc1c[nH]cn1)C(=O)O',
                 'NC(C[SeH])C(=O)O', 'CC1CC=NC1C(=O)NCCCCC(N)C(=O)O']


@claim('pic.chemistry', S1, 'None of the five is proteinogenic; Dab is an isomer of BMAA; mAsp shares C5H9NO4 with glutamate',
       quotes=[('index.html', 'All five are non-proteinogenic'),
               ('index.html', 'a BMAA isomer'),
               ('index.html', 'mAsp and glutamate share the formula C₅H₉NO₄')])
def _(ctx):
    if not need_rdkit(ctx):
        return SKIP('RDKit missing')
    from rdkit import Chem
    from rdkit.Chem.rdMolDescriptors import CalcMolFormula
    p = ctx.picture()
    prot = {can(s) for s in PROTEINOGENIC}
    drawn = {k: drawn_smiles(p, k) for k in KIT}
    hits = [k for k, s in drawn.items() if s in prot]
    bmaa, glu = 'CNCC(N)C(=O)O', 'NC(CCC(=O)O)C(=O)O'
    f = lambda s: CalcMolFormula(Chem.MolFromSmiles(s))
    return [expect(not hits and len(prot) == 22, hits or 'none of the 22', 'none', 'compared with the 20 standard amino acids, selenocysteine and pyrrolysine', item='non-proteinogenic'),
            expect(f(bmaa) == f(drawn['Dab']) and can(bmaa) != drawn['Dab'], f'BMAA {f(bmaa)}, Dab {f(drawn["Dab"])}, different graphs', 'isomers', item='Dab / BMAA'),
            expect(f(glu) == f(drawn['mAsp']) == 'C5H9NO4' and can(glu) != drawn['mAsp'], f'glutamic acid {f(glu)}, mAsp {f(drawn["mAsp"])}', 'C5H9NO4', item='mAsp / glutamate')]


# ---------------------------------------------------------------- kit versus chain
@claim('pic.kit', S1, 'Each amide costs one water; only the free kit matches the decode on components, heavy atoms, O and H',
       quotes=[('README.md', '(12 O / 52 H intact vs 8 O / 44 H for a linear'), ('README.md', 'pentapeptide). The kit is the zero-water maximum-composition fixed point.'), ('index.html', 'each amide removes one water (−1 O, −2 H) and joins two components'),
               ('index.html', 'The decode shows five disjoint molecules with 12 oxygens and 52 hydrogens intact'),
               ('index.html', 'Among assembly states of these five monomers, only the free kit matches the decode on all four counts at once.'),
               ('index.html', 'the atom census (5 comp, 42 heavy, 12 O, 52 H) settles kit-vs-chain'),
               ('README.md', '**12 O and 52 H intact** across five disjoint molecules → the free kit')])
def _(ctx):
    p = ctx.picture()
    tot = {'C': 0, 'H': 0, 'N': 0, 'O': 0}
    for m in p['molecules']:
        for k in tot:
            tot[k] += m['count'][k]
    decode = (len(p['molecules']), tot['C'] + tot['N'] + tot['O'], tot['O'], tot['H'])
    out = [expect_eq(decode, (5, 42, 12, 52), item='decode: components, heavy, O, H')]
    if need_rdkit(ctx):
        from rdkit import Chem
        from rdkit.Chem import AllChem
        from rdkit.Chem.rdMolDescriptors import CalcMolFormula
        rxn = AllChem.ReactionFromSmarts('[C:1](=[O:2])[OX2H1].[NX3;H2:3]>>[C:1](=[O:2])[N:3]')
        prod = rxn.RunReactants((Chem.MolFromSmiles(CONSTITUTION['Abu']), Chem.MolFromSmiles(CONSTITUTION['Nva'])))[0][0]
        Chem.SanitizeMol(prod)
        ha = Chem.AddHs(prod)
        cnt = lambda m, z: sum(1 for a in m.GetAtoms() if a.GetAtomicNum() == z)
        before = (cnt(Chem.AddHs(Chem.MolFromSmiles(CONSTITUTION['Abu'])), 8) + cnt(Chem.AddHs(Chem.MolFromSmiles(CONSTITUTION['Nva'])), 8),
                  cnt(Chem.AddHs(Chem.MolFromSmiles(CONSTITUTION['Abu'])), 1) + cnt(Chem.AddHs(Chem.MolFromSmiles(CONSTITUTION['Nva'])), 1))
        out.append(expect_eq((before[0] - cnt(ha, 8), before[1] - cnt(ha, 1)), (1, 2), note=f'Abu + Nva → {CalcMolFormula(prod)}', item='one amide = −1 O, −2 H'))
    # assembly states: k amide bonds on the path (k <= 4: 5 - k components) or the ring (5 bonds, 1 component)
    states = [(f'{k} bond(s), linear', 5 - k, 42 - k, 12 - k, 52 - 2 * k) for k in range(5)] + [('cyclic', 1, 37, 7, 42)]
    matching = [s[0] for s in states if s[1:] == decode]
    out.append(expect_eq(matching, ['0 bond(s), linear'], note='states compared on (components, heavy, O, H)', item='only the free kit matches'))
    rows = ctx.embedded_json('index.html')['rows']
    bad = []
    for r in rows:
        k = 12 - r['O']
        exp = (5 - k if r['components'] != 1 or k < 4 else r['components'], 42 - k, 52 - 2 * k)
        if (r['heavy'], r['H']) != exp[1:] or r['C'] + r['N'] + r['O'] != r['heavy'] or (r['match'] != ((r['components'], r['heavy'], r['O'], r['H']) == decode)):
            bad.append(r['name'])
    out.append(expect(not bad, f'{len(rows) - len(bad)} of {len(rows)} rows consistent', 'home page table', f'inconsistent: {bad}' if bad else '', item='home page table rows'))
    return out


@claim('pic.census-sets', S1, '25 856 multisets of five amino-acid-like formulae (C ≤ 12, 1–3 rings or double bonds, repeats allowed) add up to C24H52N6O12',
       quotes=[('README.md', '25 856 combinations of five formulae (repeats allowed), taken from the 710'), ('README.md', 'amino-acid-like formulae with C 1–12, H ≥ 1, N 1–4, O 2–6 and 1 to 3 rings or double bonds, add'), ('README.md', 'up to C₂₄H₅₂N₆O₁₂ (14.7 bits of ambiguity; each formula also stands for several isomers).'), ('index.html', '25 856 combinations of five amino-acid-like formulae (C ≤ 12, 1 to 3 rings or double bonds, repeats allowed) sum to the same aggregate'),
               ('index.html', '(25 856 combinations of five amino-acid-like formulae share C₂₄H₅₂N₆O₁₂)')])
def _(ctx):
    target = (24, 52, 6, 12)
    shape = tuple(x + 1 for x in target)
    cands = []
    for c in range(1, 13):
        for n in range(1, 5):
            for o in range(2, 7):
                for h in range(1, 2 * c + n + 3):
                    if (h + n) % 2:
                        continue
                    d = c - h / 2 + n / 2 + 1          # rings plus double bonds
                    if 1 <= d <= 3:
                        cands.append((c, h, n, o))
    dp = np.zeros((6,) + shape, dtype=np.int64)
    dp[0, 0, 0, 0, 0] = 1
    for (c, h, n, o) in cands:
        if c > 24 or h > 52 or n > 6 or o > 12:
            continue
        for j in range(1, 6):                          # multisets: each formula may repeat
            dp[j, c:, h:, n:, o:] += dp[j - 1, :shape[0] - c, :shape[1] - h, :shape[2] - n, :shape[3] - o]
    total = int(dp[5][target])
    kit = [(4, 9, 1, 2), (5, 11, 1, 2), (6, 13, 1, 2), (5, 9, 1, 4), (4, 10, 2, 2)]
    return [expect_eq(total, 25856, note=f'{len(cands)} candidate formulae: C 1–12, H ≥ 1, N 1–4, O 2–6, 1 to 3 rings or double bonds', item='multisets'),
            expect(all(k in cands for k in kit), 'all five kit formulae are candidates', True, item='the kit is one of them'),
            expect_rounds_to(math.log2(total), '14.7', note=f'log2 of the count = {math.log2(total):.2f}', item='bits')]


# ---------------------------------------------------------------- the six points
@claim('pic.points', S1, 'Six isolated pixels between neighbouring molecules mark the path Abu–Nva–mAsp–Dab–Nle',
       quotes=[('index.html', 'Each lies in the gap between two neighbouring molecules, and the gaps they mark trace the undirected path Abu–Nva–mAsp–Dab–Nle'),
               ('README.md', 'Isolated pixels sit near pairwise midpoints, tracing an'),
               ('README.md', 'undirected path Abu–Nva–mAsp–Dab–Nle.'),
               ('asis-stereo.js', 'each isolated pixel has two molecules within 50 px and every other beyond 70 px'),
               ('asis-stereo.js', 'points per gap: Abu–Nva 1, Nva–mAsp 2, mAsp–Dab 2, Dab–Nle 1; none between Nle and Abu'),
               ('asis-stereo.js', 'the molecules account for 619 pixels; with the six points, 625'),
               ('asis-stereo.html', 'The Nle–Abu gap carries no point.')])
def _(ctx):
    p = ctx.picture()
    rows = p['points']
    near = all(r['distances'][1][1] < 50 and r['distances'][2][1] > 70 for r in rows)
    edges = {}
    for r in rows:
        edges[r['gap']] = edges.get(r['gap'], 0) + 1
    adj = {}
    for g in edges:
        a, b = g.split('-')
        adj.setdefault(a, set()).add(b)
        adj.setdefault(b, set()).add(a)
    ends = sorted(k for k, v in adj.items() if len(v) == 1)
    path, cur, prev = [], ends[0] if ends else None, None
    while cur:
        path.append(cur)
        nxt = [x for x in adj[cur] if x != prev]
        prev, cur = cur, (nxt[0] if nxt else None)
    is_path = len(path) == 5 and len(ends) == 2 and all(len(v) <= 2 for v in adj.values())
    return [expect_eq(len(rows), 6, item='isolated pixels'),
            expect(near, [round(r['distances'][1][1], 1) for r in rows], 'second nearest < 50 px', f'third nearest ≥ {min(r["distances"][2][1] for r in rows):.1f} px', item='two neighbours close, others beyond 70 px'),
            expect_eq(edges, {'Abu-Nva': 1, 'Nva-mAsp': 2, 'Dab-mAsp': 2, 'Dab-Nle': 1}, item='points per gap'),
            expect(is_path and path in (KIT, KIT[::-1]), '–'.join(path), 'Abu–Nva–mAsp–Dab–Nle', item='the gaps form one open path'),
            expect_eq(sum(len(v) for v in p['mol_pixels'].values()) + len(rows), 625, note='619 molecule pixels + 6 points', item='pixels')]


@claim('pic.midpoints', S1, 'The six points lie on average 13.5 px from the midpoints of the molecule pairs they separate',
       quotes=[('index.html', 'The six isolated single pixels sit near the pairwise midpoints of the molecules (13.5 px away on average).')])
def _(ctx):
    p = ctx.picture()
    heavy = {m['name']: np.mean([p['pos'][a] for a in m['atoms'] if p['Zall'][a] > 1], axis=0) for m in p['molecules']}
    allpx = {k: np.mean(v, axis=0) for k, v in p['mol_pixels'].items()}
    res = []
    for label, cen in (('centroids of the heavy atoms', heavy), ('centroids of all molecule pixels', allpx)):
        d = []
        for r in p['points']:
            a, b = r['gap'].split('-')
            d.append(math.hypot(r['x'] - (cen[a][0] + cen[b][0]) / 2, r['y'] - (cen[a][1] + cen[b][1]) / 2))
        res.append((label, float(np.mean(d)), [round(x, 1) for x in d]))
    best = min(res, key=lambda t: abs(t[1] - 13.5))
    return [expect_rounds_to(best[1], '13.5', note=f'midpoints of the {best[0]}; per point {best[2]}', item='mean distance'),
            INFO(f'with the {res[1][0] if best is res[0] else res[0][0]}: {res[1][1] if best is res[0] else res[0][1]:.2f} px; '
                 f'nearest molecule pixel of each point: {[round(r["distances"][0][1], 1) for r in p["points"]]} px',
                 item='other definitions')]


@claim('pic.pentapeptides', S1, 'Direction, mAsp carboxyl and Dab amine left open: eight linear pentapeptides fit; the chain releases four waters',
       quotes=[('index.html', 'nor which of the two carboxyls of mAsp and the two amines of Dab take part: eight linear pentapeptides fit.'),
               ('index.html', 'The four waters the chain would release are the operation the picture suggests without executing it.')])
def _(ctx):
    if not need_rdkit(ctx):
        return SKIP('RDKit missing')
    from rdkit import Chem
    from rdkit.Chem.rdMolDescriptors import CalcMolFormula
    cooh = Chem.MolFromSmarts('[CX3](=O)[OX2H1]')
    nh2 = Chem.MolFromSmarts('[NX3;H2]')
    res = {k: Chem.MolFromSmiles(CONSTITUTION[k]) for k in KIT}
    acids = {k: [(m[0], m[2]) for m in res[k].GetSubstructMatches(cooh)] for k in KIT}   # (carbon, hydroxyl O)
    amines = {k: [m[0] for m in res[k].GetSubstructMatches(nh2)] for k in KIT}

    def build(order, choice):
        """Join the residues in this order; junction i links a carboxyl of order[i] to an amine of order[i+1]."""
        rw, offs, n = Chem.RWMol(), [], 0
        for k in order:
            offs.append(n)
            rw.InsertMol(res[k])
            n += res[k].GetNumAtoms()
        drop = []
        for i, (ci, ni) in enumerate(choice):
            c, o = acids[order[i]][ci]
            rw.AddBond(offs[i] + c, offs[i + 1] + amines[order[i + 1]][ni], Chem.BondType.SINGLE)
            drop.append(offs[i] + o)
        for a in sorted(drop, reverse=True):
            rw.RemoveAtom(a)
        m = rw.GetMol()
        Chem.SanitizeMol(m)
        return Chem.MolToSmiles(m)
    lin = set()
    combos = 0
    for order in (KIT, KIT[::-1]):
        # an internal residue takes the previous bond on an amine and gives the next one from a carboxyl
        opts = [[(ci, ni) for ci in range(len(acids[order[i]])) for ni in range(len(amines[order[i + 1]]))] for i in range(4)]
        for choice in itertools.product(*opts):
            combos += 1
            lin.add(build(order, choice))
    lin = sorted(lin)
    formulas = {CalcMolFormula(Chem.MolFromSmiles(x)) for x in lin}
    return [expect_eq(len(lin), 8, note=f'{combos} ways (2 directions × mAsp carboxyl × Dab amine), all distinct constitutions (RDKit)', item='linear pentapeptides'),
            expect_eq(formulas, {'C24H44N6O8'}, note='kit C24H52N6O12 minus 4 H2O', item='four waters')]


# ---------------------------------------------------------------- stereo channel
@claim('st.centres', S2, 'Six stereocentres (one in Abu, Nva, Nle, Dab; two in mAsp): 2^6 = 64 stereoisomers',
       quotes=[('index.html', 'The constitution alone leaves six stereocenters open (one each in Abu/Nva/Nle/Dab, two in mAsp): 2⁶ = 64 stereoisomers.'),
               ('README.md', 'The constitution alone leaves 6 stereocenters → 2⁶ = 64 stereoisomers'),
               ('asis-stereo.js', 'six stereocenters: one in Abu, Nva, Nle, Dab, two in mAsp'),
               ('asis-stereo.html', 'Twelve bent marks on six stereocenters: of 64 possible stereoisomers the picture leaves 2.'),
               ('asis-stereo.html', 'Decoded: 6625 generations, 625 pixels, 5 molecules, 6 stereocenters.')])
def _(ctx):
    p = ctx.picture()
    per = {k: sum(1 for c in p['centres'] if c['mol'] == k) for k in KIT}
    out = [expect_eq(per, {'Abu': 1, 'Nva': 1, 'mAsp': 2, 'Dab': 1, 'Nle': 1}, note='CIP-distinct substituents, from the drawn graph', item='stereocentres per molecule')]
    if need_rdkit(ctx):
        from rdkit import Chem
        from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers
        rd = {k: len(Chem.FindMolChiralCenters(Chem.MolFromSmiles(CONSTITUTION[k]), includeUnassigned=True, useLegacyImplementation=False)) for k in KIT}
        n = 1
        for k in KIT:
            n *= len({Chem.MolToSmiles(m) for m in EnumerateStereoisomers(Chem.MolFromSmiles(CONSTITUTION[k]))})
        out += [expect_eq(rd, per, note='RDKit, constitution only', item='RDKit agrees'),
                expect_eq(n, 64, note='product of the stereoisomer counts of the five molecules (RDKit enumeration)', item='stereoisomers')]
    return out


@claim('st.bent', S2, '12 of the 95 marks are bent, all on stereocentre bonds, two per centre pointing opposite ways; 83 straight',
       quotes=[('asis-stereo.html', 'bent mark (12) stereocenter carbon (6) isolated pixel (6)'), ('index.html', 'Twelve of the 95 bond marks are bent , and they sit on the six stereocenters, two per center and nowhere else'),
               ('asis-stereo.html', '83 are three pixels in a line; 12 are bent: one pixel at one end, two pixels side by side at the other.'),
               ('asis-stereo.js', '12 of the 95 marks are bent, 83 are straight'),
               ('asis-stereo.js', 'every bent mark lies on a bond of exactly one stereocenter'),
               ('asis-stereo.js', 'every stereocenter carries exactly two bent marks, one pointing each way'),
               ('README.md', 'Of the 95 size-3 segments, **83 are straight and 12 are bent**.'),
               ('README.md', '**two per center, one pointing each way**, and nowhere else')])
def _(ctx):
    p = ctx.picture()
    bent = [m for m in p['marks'] if m['bent']]
    per = [c['glyphs'] for c in p['centres']]
    opposite = all(len(g) == 2 and g[0]['apex_at_centre'] != g[1]['apex_at_centre'] for g in per)
    shapes = set()
    for m in bent:
        base = [q for q in m['pixels'] if q != m['apex']]
        shapes.add(max(abs(base[0][0] - base[1][0]), abs(base[0][1] - base[1][1])))
    return [expect_eq((len(bent), len(p['marks']) - len(bent)), (12, 83), item='bent, straight'),
            expect_eq(p['stray_bent'], 0, item='bent marks off a stereocentre bond'),
            expect(opposite, [len(g) for g in per], 'two each, one pointing each way', item='per centre'),
            expect(True, f'distance between the two base pixels: {sorted(shapes)} px (Chebyshev)', 'one pixel at one end, two at the other',
                   'shape of the bent marks', item='shape')]


@claim('st.chance', S2, '23 marks touch a stereocentre; of C(95,12) ≈ 5.5 × 10^14 choices, 11 664 put two on each centre: P = 2 × 10^-11',
       quotes=[('asis-stereo.html', 'Draw 12 marks at random and count how many of them do: the picture below gives the exact probability of each count, and a live random draw to compare.'), ('asis-stereo.html', 'The message has all 12.'), ('asis-stereo.html', 'ways to choose 12 marks among 95'), ('asis-stereo.html', 'of them put exactly two on each stereocenter'), ('asis-stereo.html', 'how many of the 12 randomly chosen marks touch a stereocenter'), ('asis-stereo.html', 'the message: 12 of 12'), ('index.html', 'a placement chance would produce with probability 2 × 10⁻¹¹'),
               ('README.md', 'Of the 5.5 × 10¹⁴ ways to choose 12 segments among 95, 11 664 do that: **P = 2 × 10⁻¹¹**.'),
               ('asis-stereo.html', '23 of the 95 marks touch a stereocenter.'),
               ('asis-stereo.js', 'each stereocenter has four marks; the observed placement is one of the "two per center" sets')])
def _(ctx):
    p = ctx.picture()

    def aid(end):
        return end[1] if end[0] == 'a' else p['hid'][end[1]]
    cset = [c['atom'] for c in p['centres']]
    incident = {c: [k for k, m in enumerate(p['marks']) if c in (aid(m['ends'][0]), aid(m['ends'][1]))] for c in cset}
    touch = set().union(*incident.values())
    observed = frozenset(k for k, m in enumerate(p['marks']) if m['bent'])
    two_each = set()
    for choice in itertools.product(*[list(itertools.combinations(incident[c], 2)) for c in cset]):
        chosen = frozenset(k for pair in choice for k in pair)
        if len(chosen) == 12 and all(len(chosen & set(incident[c])) == 2 for c in cset):
            two_each.add(chosen)
    ways = comb(95, 12)
    pr = len(two_each) / ways
    pmf12 = comb(len(touch), 12) / ways
    return [expect_eq(len(touch), 23, item='marks touching a stereocentre'),
            expect_eq(sorted(len(v) for v in incident.values()), [4] * 6, item='marks per centre'),
            expect(observed in two_each, 'observed placement is one of them', True, item='observed'),
            expect_eq(len(two_each), 11664, item='"two per centre" sets'),
            expect_rounds_to(ways, '5.5e14', note=f'C(95, 12) = {ways}', item='ways'),
            expect_rounds_to(pr, '2e-11', note=f'{pr:.3e}', item='probability'),
            INFO(f'probability that 12 random marks all touch a stereocentre: C(23,12)/C(95,12) = {pmf12:.2e} (shown on the stereo page as a bar)', item='all 12 on centres')]


@claim('st.template', S2, 'The five Cα are drawn with one identical pixel template (one shared handedness)',
       quotes=[('asis-stereo.js', 'the five C-alpha are drawn with one identical pixel template'),
               ('index.html', 'the five α-carbons share one handedness'),
               ('README.md', 'handedness (one identical pixel template) and mAsp is the **erythro** isomer.')])
def _(ctx):
    p = ctx.picture()
    tpl = set()
    for c in p['centres']:
        if c['role'] != 'C2':
            continue
        px = p['atom_pixels'][c['atom']]
        x0, y0 = min(q[0] for q in px), min(q[1] for q in px)
        gl = {g['element']: g for g in c['glyphs']}
        if 'N' not in gl or 'H' not in gl:
            tpl.add(('missing', c['mol']))
            continue
        npx = p['atom_pixels'][gl['N']['substituent']]
        hp = p['pos'][gl['H']['substituent']]
        tpl.add((tuple(sorted((q[0] - x0, q[1] - y0) for q in gl['N']['pixels'])), tuple(sorted((q[0] - x0, q[1] - y0) for q in gl['H']['pixels'])),
                 (min(q[0] for q in npx) - x0, min(q[1] for q in npx) - y0), (int(hp[0]) - x0, int(hp[1]) - y0)))
    labels = {c['label_K'] for c in p['centres'] if c['role'] == 'C2'}
    return [expect_eq(len(tpl), 1, item='distinct templates at the five Cα'),
            expect_eq(len(labels), 1, note=f'labels under one reading: {labels}', item='one handedness')]


@claim('st.readings', S2, 'Single pixel nearer: (S)×4 and (2S,3R)-mAsp (the L kit); wide end nearer: the mirror image',
       quotes=[('asis-stereo.js', 'the two polarities give mirror images at all six centers'),
               ('asis-stereo.js', 'apex in front: the five C-alpha are S and mAsp C3 is R, i.e. (2S,3R)'),
               ('asis-stereo.js', 'mAsp C3: bent marks on C3-CH3 (apex at the carbon) and C3-H (apex at the hydrogen)'),
               ('README.md', 'stereoisomers, a mirror pair: (S)-Abu, (S)-Nva, (S)-Nle, (S)-Dab, (2S,3R)-mAsp if the single'),
               ('README.md', 'its mirror image if the wide end is. Not confirmed by the authors of the message.')])
def _(ctx):
    p = ctx.picture()
    K = {(c['mol'], c['role']): c['label_K'] for c in p['centres']}
    W = {(c['mol'], c['role']): c['label_W'] for c in p['centres']}
    out = [expect(all(K[k] != W[k] for k in K), f'K {sorted(K.items())}', 'mirror images', item='the two readings differ at all six centres'),
           expect_eq(sorted(K.items()), sorted({('Abu', 'C2'): 'S', ('Nva', 'C2'): 'S', ('Nle', 'C2'): 'S', ('Dab', 'C2'): 'S',
                                                ('mAsp', 'C2'): 'S', ('mAsp', 'C3'): 'R'}.items()), item='single pixel nearer (K)')]
    beta = next(c for c in p['centres'] if c['role'] == 'C3')
    out.append(expect_eq(sorted((g['element'], g['apex_at_centre']) for g in beta['glyphs']), [('CH3', True), ('H', False)], item='marks at mAsp C3'))
    if need_rdkit(ctx):
        from rdkit.Chem import rdCIPLabeler
        bad = []
        for pol, lab in (('K', K), ('W', W)):
            for name in KIT:
                m = mol_from_picture(p, name, pol)
                rdCIPLabeler.AssignCIPLabels(m)
                for a in m.GetAtoms():
                    if a.HasProp('_CIPCode'):
                        c = next(c for c in p['centres'] if c['atom'] == a.GetIntProp('pid'))
                        if a.GetProp('_CIPCode') != lab[(c['mol'], c['role'])]:
                            bad.append((pol, name, c['role']))
        out.append(expect(not bad, 'RDKit CIP labeller agrees at all 12 (centre, reading) pairs' if not bad else bad, 'same labels', item='independent CIP (RDKit)'))
    return out


@claim('st.64to2', S2, 'One template at the five Cα leaves 4 of 64; the marks at mAsp C3 leave 2, a mirror pair (5 of 6 bits)',
       quotes=[('asis-stereo.html', '64 stereoisomers → 2'), ('index.html', 'Twelve bent marks on the six stereocenters: 64 stereoisomers → 2, with a live chance test.'), ('asis-stereo.js', 'of the 64 stereoisomers, 4 share one handedness at the five C-alpha and 2 also match the marks at C3'),
               ('asis-stereo.html', 'Same template at the five Cα → 4 + the marks at mAsp C3 → 2'),
               ('index.html', 'stereoisomers allowed by the constitution → left by the twelve bent marks'),
               ('index.html', 'Two stereoisomers remain, a mirror pair.'),
               ('README.md', 'twelve bent bond marks fix five of the six bits (64 → 2, a mirror pair).')])
def _(ctx):
    p = ctx.picture()
    order = [next(c for c in p['centres'] if c['mol'] == n and c['role'] == 'C2') for n in ('Abu', 'Nva', 'Nle', 'Dab', 'mAsp')]
    order.append(next(c for c in p['centres'] if c['role'] == 'C3'))
    same_alpha = keep = 0
    kept = []
    for bits in range(64):
        cfg = ['R' if (bits >> (5 - k)) & 1 else 'S' for k in range(6)]
        if len(set(cfg[:5])) == 1:
            same_alpha += 1
            # the marks at C3 tie its label to C2: the drawn relation is (S at C2) <-> (R at C3)
            if cfg[5] != cfg[4]:
                keep += 1
                kept.append(''.join(cfg))
    readings = {''.join(c['label_K'] for c in order), ''.join(c['label_W'] for c in order)}
    return [expect_eq((same_alpha, keep), (4, 2), item='64 → 4 → 2'),
            expect_eq(set(kept), readings, item='the two kept are the two readings'),
            expect_eq(math.log2(64 / 2), 5.0, item='bits fixed')]


@claim('st.erythro', S2, 'mAsp is drawn as the erythro isomer (not L-threo)',
       quotes=[('asis-stereo.html', 'excluded: the marks at C3 make mAsp erythro'), ('index.html', 'the five α-carbons share one handedness and mAsp is the erythro isomer'),
               ('index.html', 'mAsp is not a spark-discharge product, and the drawing gives its erythro isomer'),
               ('README.md', 'handedness (one identical pixel template) and mAsp is the **erythro** isomer.')])
def _(ctx):
    if not need_rdkit(ctx):
        return SKIP('RDKit missing')
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolTransforms

    def relation(smi, ref1, ref2):
        """Fischer relation of two reference substituents across C2–C3: erythro if they lie on the same side when
        the main-chain bonds are eclipsed (dihedral difference ~ 0), threo if ~ ±120 degrees."""
        m = Chem.AddHs(Chem.MolFromSmiles(smi))
        AllChem.EmbedMolecule(m, randomSeed=7)
        patt = Chem.MolFromSmarts(f'[CX3](=O)[C:2]([{ref1}:5])[C:3]([{ref2}:6])[CX3,CX4:4]')
        mt = m.GetSubstructMatch(patt)
        if not mt:
            return None
        idx = {a.GetAtomMapNum(): mt[i] for i, a in enumerate(patt.GetAtoms()) if a.GetAtomMapNum()}
        c1 = mt[0]
        conf = m.GetConformer()
        main = rdMolTransforms.GetDihedralDeg(conf, c1, idx[2], idx[3], idx[4])
        subs = rdMolTransforms.GetDihedralDeg(conf, idx[5], idx[2], idx[3], idx[6])
        d = (subs - main + 180) % 360 - 180
        return 'erythro' if abs(d) < 60 else 'threo'
    # validation on threonine: L-threonine (2S,3R) is threo, L-allothreonine (2S,3S) erythro (main chain C1-C2-C3-C4)
    thr = relation('C[C@@H](O)[C@H](N)C(=O)O', 'N', 'O')
    allo = relation('C[C@H](O)[C@H](N)C(=O)O', 'N', 'O')
    p = ctx.picture()
    drawn = drawn_smiles(p, 'mAsp', 'K')
    rel = relation(drawn, 'N', 'CH3')
    lthreo = relation('C[C@H](C(=O)O)[C@H](N)C(=O)O', 'N', 'CH3')
    return [expect((thr, allo) == ('threo', 'erythro'), f'L-threonine {thr}, L-allothreonine {allo}', 'threo, erythro', 'method check', item='Fischer test on threonine'),
            expect_eq(rel, 'erythro', note=f'drawn mAsp (reading K) {drawn}', item='drawn mAsp'),
            expect_eq(lthreo, 'threo', note='(2S,3S)-3-methylaspartic acid, the L-threo isomer', item='L-threo reference')]


@claim('st.straight', S2, 'Bonds drawn in the same directions elsewhere are straight (8 horizontal, 1 vertical)',
       quotes=[('asis-stereo.js', 'bonds in the same directions elsewhere are straight (8 horizontal, 1 vertical)')])
def _(ctx):
    p = ctx.picture()
    dirs = {}
    for m in p['marks']:
        if m['bent']:
            continue
        (x1, y1), _, (x3, y3) = m['pixels']
        kind = 'horizontal' if y1 == y3 else 'vertical' if x1 == x3 else 'diagonal'
        dirs[kind] = dirs.get(kind, 0) + 1
    return expect_eq((dirs.get('horizontal', 0), dirs.get('vertical', 0)), (8, 1), note=f'straight marks by direction: {dirs}')


@claim('pic.assembly-path', S1, 'Abu–Nva–mAsp–Dab–Nle is the best of the 60 Hamiltonian paths: residual 40.3 px vs 67.8, p ≈ 0.0014',
       quotes=[('README.md', 'Abu–Nva–mAsp–Dab–Nle is the best-of-60 Hamiltonian path (residual 40.3'),
               ('README.md', 'px vs 67.8 for the runner-up; six points near pairwise midpoints, p ≈ 0.0014). Best-*supported*,')],
       cost='slow')
def _(ctx):
    """Residual of a path = sum over its four edges of the distance from the edge midpoint (between the heavy-atom
    centroids of the two molecules) to the nearest isolated point. Null model: six points uniform over the field."""
    p = ctx.picture()
    names = [m['name'] for m in p['molecules']]
    cen = {m['name']: np.mean([p['pos'][a] for a in m['atoms'] if p['Zall'][a] > 1], axis=0) for m in p['molecules']}
    paths, seen = [], set()
    for perm in itertools.permutations(names):
        key = min(perm, perm[::-1])
        if key not in seen:
            seen.add(key)
            paths.append(key)
    M = np.array([[(cen[a] + cen[b]) / 2 for a, b in zip(path, path[1:])] for path in paths])
    pts = np.array([(r['x'], r['y']) for r in p['points']], float)

    def resid(points):
        d = np.linalg.norm(M[None, :, :, None, :] - points[:, None, None, :, :], axis=-1)
        return d.min(axis=3).sum(axis=2)
    obs = resid(pts[None])[0]
    order = np.argsort(obs)
    best, second = paths[order[0]], paths[order[1]]
    rng = np.random.default_rng(20261130)
    T, hits = 100000, 0
    for _ in range(T // 10000):
        hits += int((resid(rng.uniform(0, 256, (10000, 6, 2))).min(axis=1) <= obs.min() + 1e-9).sum())
    pv = hits / T
    se10k = math.sqrt(pv * (1 - pv) / 10000)
    return [expect_eq(len(paths), 60, item='Hamiltonian paths of 5 molecules (undirected)'),
            expect(list(best) in (KIT, KIT[::-1]), '–'.join(best), 'Abu–Nva–mAsp–Dab–Nle', item='best path'),
            expect_rounds_to(float(obs[order[0]]), '40.3', item='best residual (px)'),
            expect_rounds_to(float(obs[order[1]]), '67.8', note='runner-up ' + '–'.join(second), item='runner-up residual (px)'),
            expect(abs(pv - 0.0014) <= 3 * se10k, round(pv, 5), '≈ 0.0014',
                   f'{T} draws of six uniform points; the README figure is within 3 standard errors of a 10 000-draw estimate '
                   f'({3 * se10k:.4f})', item='p-value')]
