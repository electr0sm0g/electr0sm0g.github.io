"""asis_verify.checks_analysis — the analysis, frontiers and margolus pages, recomputed.

Pages covered
  asis-analysis.html   tabs Clock / Cone / Noise / Proofs and the data embedded in <script id="cc"> (the four
                       clock series sampled at 5377 generations, the 15 floors of the cone) and <script id="nz">
                       (the noise curves); the Proofs tab's LIVE cards come from asis-proofs.js, whose values
                       are recomputed here too.
  asis-frontiers.html  information ladder (census, identity fibre, configuration bits), decodability vs
                       complexity, H0 persistence, condensation energetics (<script id="data">).
  margolus-3d-binaire-6625.html, margolus-2d-t-extrusion-3d.html   the space-time views (embedded bytes,
                       stepper, header demo, footer count, Critters).
  README.md            the section-3 entries of these pages and the related bullets of sections 5 and 6 (statements
                       already claimed by checks_message / checks_picture / checks_readme are not repeated here);
  index.html           the two OFFLINE cards ("Blind clock vs random seeds", "Closed loop: pixel → structure"), the same
                       computations as the analysis page's cards.

Method: everything is recomputed from binaire.bin with core.step (the clockwise single-rotation Margolus rule),
from RDKit, or from first principles. The site's JavaScript is read to learn how a figure is defined (and its
rule parsed and compared with core.step); it is never executed.

Heavy computations, cached on ctx and shared between claims
  scan(ctx)      core (shared with the index claims): zlib-9 / gzip-9 sizes, components, heavy mass, 0..20 000
  noise(ctx)     core (shared): the 40-trial bit-flip experiment, the protocol of the page (a replicate, reported)
  _mc(ctx)       here: the same experiment with more trials, 64 fields per machine word ("bit-sliced"): 252 trials
                 per level at depth 6625, 1008 at depth 100; the reference the plotted 40-trial means are tested against
  _null(ctx)     here: 60 uniformly random 625-pixel seeds, gzip-9 every 25 generations over 0..8000
  _proxies(ctx)  here: gzip / PNG / run-length / 2x2 block-entropy every 25 generations over 0..20 000
All random draws use fixed seeds; every statistical tolerance is stated in the claim's note.
"""
from __future__ import annotations

import gzip
import hashlib
import io
import itertools
import math
import re
from multiprocessing import Pool

import numpy as np

from .core import (INFO, N, SKIP, WARN, Result, claim, expect, expect_eq, expect_rounds_to, footer_runs, label8, noise,
                   scan, step)

AN, FR, M3, M2, RM, IX = ('asis-analysis.html', 'asis-frontiers.html', 'margolus-3d-binaire-6625.html',
                          'margolus-2d-t-extrusion-3d.html', 'README.md', 'index.html')
S_AN, S_FR, S_MG = 'Analysis page', 'Frontiers page', 'Margolus pages'
STAR = 6625
WORKERS = 4                      # never more than 4 processes (machine safety)


# ============================================================================ small helpers
def _cc(ctx):
    return ctx.embedded_json(AN, 'cc')


def _nz(ctx):
    return ctx.embedded_json(AN, 'nz')


def _fr(ctx):
    return ctx.embedded_json(FR, 'data')


def _census(img):
    _, n, sz = label8(img)
    u, c = np.unique(sz, return_counts=True)
    return {int(a): int(b) for a, b in zip(u, c)}, int(n)


def _heavy_mask(img):
    lab, n, sz = label8(img)
    keep = np.zeros(n + 1, bool)
    keep[1:] = (sz >= 6) & (sz <= 8)
    return keep[lab]


def _js_b64(ctx, name):
    import base64
    m = re.search(r'const B64 = "([A-Za-z0-9+/=]+)"', ctx.src(name))
    return base64.b64decode(m.group(1)) if m else None


# ============================================================================ bit-sliced automaton
# 64 independent fields in one uint64 array: bit k of g[y, x] is cell (y, x) of field k. Same rule as core.step.
ONE = np.uint64(1)
FULL = np.uint64(0xFFFFFFFFFFFFFFFF)
REF = 63                          # bit 63 is never perturbed: the reference trajectory of every batch


def step_bits(g, t):
    n = g.shape[0]
    off = t & 1
    a = np.roll(g, (-off, -off), axis=(0, 1)) if off else g
    a4 = a.reshape(n // 2, 2, n // 2, 2)
    tl, tr, bl, br = a4[:, 0, :, 0], a4[:, 0, :, 1], a4[:, 1, :, 0], a4[:, 1, :, 1]
    x1, x2 = tl ^ tr, bl ^ br
    one = (x1 ^ x2) & ~((tl & tr) | (bl & br) | (x1 & x2))      # odd count and no two set = exactly one
    keep = ~one
    out = np.empty_like(a4)
    out[:, 0, :, 0] = (one & bl) | (keep & tl)                    # clockwise: BL -> TL -> TR -> BR -> BL
    out[:, 0, :, 1] = (one & tl) | (keep & tr)
    out[:, 1, :, 0] = (one & br) | (keep & bl)
    out[:, 1, :, 1] = (one & tr) | (keep & br)
    out = out.reshape(n, n)
    return np.roll(out, (off, off), axis=(0, 1)) if off else out


def _plane(g, k):
    return ((g >> np.uint64(k)) & ONE).astype(np.uint8)


def _mc_batch(args):
    """63 trials of the page's noise protocol: `flips` random bit flips in `start`, `depth` generations forward,
    then the composition recovery (blobs of 6/7/8 px counted up to the true numbers) and the Hamming distance
    to the unperturbed trajectory (bit 63)."""
    start, depth, flips, rng_seed, true = args
    rng = np.random.default_rng(rng_seed)
    g = np.where(start.astype(bool), FULL, np.uint64(0))
    for k in range(REF):
        if flips:
            idx = rng.choice(N * N, flips, replace=False)
            g[idx // N, idx % N] ^= ONE << np.uint64(k)
    for t in range(depth):
        g = step_bits(g, t)
    ref = _plane(g, REF)
    comp, ham = [], []
    for k in range(REF):
        p = _plane(g, k)
        _, _, sz = label8(p)
        comp.append(sum(min(int((sz == s).sum()), true[s]) for s in (6, 7, 8)) / 42)
        ham.append(int((p != ref).sum()))
    return depth, flips, comp, ham, ref


def _boot40(values, seed, n=20000):
    """Sampling distribution of a 40-trial mean, by resampling our per-trial recoveries (they are far from normal:
    most trials lose nothing, a few lose many atoms)."""
    return np.random.default_rng(seed).choice(np.asarray(values), (n, 40)).mean(axis=1)


def _p_two_sided(boot, x):
    return min(1.0, 2 * min(float((boot <= x + 1e-12).mean()), float((boot >= x - 1e-12).mean())))


def _body100(ctx):
    def f():
        g = ctx.decoded().copy()
        for t in range(99, -1, -1):
            g = step(g, t, inverse=True)
        return g
    return ctx.data('an.body100', f)


DEEP_LEVELS, DEEP_BATCHES = (1, 2, 3, 4, 6, 8), 4   # 252 trials per level at depth 6625
SHALLOW_LEVELS, SHALLOW_BATCHES = (1, 2, 3, 4, 6, 8), 16   # 1008 trials per level at depth 100


def _mc(ctx):
    def compute():
        census, _ = _census(ctx.decoded())
        true = {s: census.get(s, 0) for s in (6, 7, 8)}
        seed, body = ctx.seed(), _body100(ctx)
        jobs = [(seed, STAR, f, 7000 + 100 * f + b, true) for f in DEEP_LEVELS for b in range(DEEP_BATCHES)]
        jobs += [(body, 100, f, 9000 + 100 * f + b, true) for f in SHALLOW_LEVELS for b in range(SHALLOW_BATCHES)]
        with Pool(WORKERS) as pool:
            rows = pool.map(_mc_batch, jobs, chunksize=1)
        out, refs_ok = {}, True
        target = ctx.decoded()
        for depth, f, comp, ham, ref in rows:
            refs_ok &= bool((ref == target).all())
            d = out.setdefault(depth, {}).setdefault(f, {'comp': [], 'ham': []})
            d['comp'] += comp
            d['ham'] += ham
        for depth in out:
            for f, d in out[depth].items():
                c = np.array(d['comp'])
                d.update(n=len(c), mean=float(c.mean()), sd=float(c.std(ddof=1)), se=float(c.std(ddof=1) / math.sqrt(len(c))),
                         ham_mean=float(np.mean(d['ham'])), ham_min=int(np.min(d['ham'])),
                         ham_le1=float(np.mean(np.array(d['ham']) <= 1)))
        return {'levels': out, 'refs_ok': refs_ok}
    return ctx.data('an.mc', compute)


# ============================================================================ Monte-Carlo null (random seeds)
NULL_SEEDS, NULL_T, NULL_STRIDE, NULL_RNG = 60, 8000, 25, 20261130


def _gz(field):
    return len(gzip.compress(np.packbits(field).tobytes(), 9, mtime=0))


def _null_worker(args):
    seeds, T, stride = args
    g = np.zeros((N, N), np.uint64)
    for k, idx in enumerate(seeds):
        g[idx // N, idx % N] |= ONE << np.uint64(k)
    out = np.zeros((len(seeds), T // stride + 1), np.int32)
    for t in range(T + 1):
        if t % stride == 0:
            for k in range(len(seeds)):
                out[k, t // stride] = _gz(_plane(g, k))
        if t < T:
            g = step_bits(g, t)
    return out


def _null(ctx):
    def compute():
        rng = np.random.default_rng(NULL_RNG)
        seeds = [rng.choice(N * N, 625, replace=False) for _ in range(NULL_SEEDS)]
        with Pool(WORKERS) as pool:
            parts = pool.map(_null_worker, [(seeds[i::WORKERS], NULL_T, NULL_STRIDE) for i in range(WORKERS)])
        curves = np.zeros((NULL_SEEDS, NULL_T // NULL_STRIDE + 1), np.int32)
        for i, p in enumerate(parts):
            curves[i::WORKERS] = p
        return curves
    return ctx.data('an.null', compute)


# ============================================================================ four compressibility proxies
def _png_size(field):
    from PIL import Image
    buf = io.BytesIO()
    Image.fromarray(field.astype(bool)).save(buf, format='PNG')
    return buf.tell()


def _runs(field):
    v = field.ravel()
    return int(np.count_nonzero(v[1:] != v[:-1])) + 1


def _block_entropy(field):
    b = field.reshape(N // 2, 2, N // 2, 2)
    code = (b[:, 0, :, 0].astype(np.int32) * 8 + b[:, 0, :, 1] * 4 + b[:, 1, :, 0] * 2 + b[:, 1, :, 1]).ravel()
    p = np.bincount(code, minlength=16) / code.size
    p = p[p > 0]
    return float(-(p * np.log2(p)).sum())


def _proxies(ctx):
    def compute():
        stride, T, lo, hi = 25, 20000, STAR - 100, STAR + 100
        grid = {k: [] for k in ('t', 'png', 'runs', 'entropy')}
        local = {k: [] for k in ('t', 'gzip', 'png', 'runs', 'entropy')}
        g = ctx.seed()
        for t in range(T + 1):
            if t:
                g = step(g, t - 1)
            if t % stride == 0:
                grid['t'].append(t)
                grid['png'].append(_png_size(g))
                grid['runs'].append(_runs(g))
                grid['entropy'].append(_block_entropy(g))
            if lo <= t <= hi:
                local['t'].append(t)
                local['gzip'].append(_gz(g))
                local['png'].append(_png_size(g))
                local['runs'].append(_runs(g))
                local['entropy'].append(_block_entropy(g))
        return {'grid': {k: np.array(v) for k, v in grid.items()}, 'local': {k: np.array(v) for k, v in local.items()}}
    return ctx.data('an.proxies', compute)


# ============================================================================ chemistry helpers
REF_SMILES = {'Abu': 'CCC(N)C(=O)O',               # 2-aminobutanoic acid
              'Nva': 'CCCC(N)C(=O)O',              # 2-aminopentanoic acid
              'Nle': 'CCCCC(N)C(=O)O',             # 2-aminohexanoic acid
              'mAsp': 'CC(C(=O)O)C(N)C(=O)O',      # 2-amino-3-methylbutanedioic acid
              'Dab': 'NCCC(N)C(=O)O'}              # 2,4-diaminobutanoic acid
COV = {'C': 0.76, 'N': 0.71, 'O': 0.66, 'H': 0.31}  # covalent radii (Cordero 2008), bond if d < r1 + r2 + 0.4 A


def _isomorphic(el1, adj1, el2, adj2):
    """Element-labelled graph isomorphism by backtracking (graphs of at most ten vertices)."""
    n = len(el1)
    if n != len(el2) or sorted(el1) != sorted(el2) or sum(map(len, adj1)) != sum(map(len, adj2)):
        return False
    order, seen = [], set()
    for s in sorted(range(n), key=lambda i: -len(adj1[i])):          # BFS order keeps the search connected
        if s in seen:
            continue
        queue = [s]
        seen.add(s)
        while queue:
            v = queue.pop(0)
            order.append(v)
            for w in sorted(adj1[v]):
                if w not in seen:
                    seen.add(w)
                    queue.append(w)
    m, used = {}, set()

    def bt(k):
        if k == n:
            return True
        i = order[k]
        for j in range(n):
            if j in used or el2[j] != el1[i] or len(adj2[j]) != len(adj1[i]):
                continue
            if all((m[p] in adj2[j]) == (p in adj1[i]) for p in m):
                m[i] = j
                used.add(j)
                if bt(k + 1):
                    return True
                del m[i]
                used.discard(j)
        return False
    return bt(0)


def _mmff_energy(mol, minimise=False):
    """MMFF94 energy (kcal/mol) of the molecule's conformer, and after local minimisation if asked. The molecule and
    its properties stay referenced while the force field lives (RDKit's force field points into them)."""
    from rdkit.Chem import AllChem
    props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant='MMFF94')
    ff = AllChem.MMFFGetMoleculeForceField(mol, props)
    e0 = ff.CalcEnergy()
    e1 = None
    if minimise:
        ff.Minimize(maxIts=20000)
        e1 = ff.CalcEnergy()
    del ff
    return e0, e1


def _mol_from_model(m):
    """RDKit molecule of one of the exhibit's 3D models (atoms with x, y, z; bonds with orders)."""
    from rdkit import Chem
    from rdkit.Geometry import Point3D
    rw = Chem.RWMol()
    for a in m['atoms']:
        at = Chem.Atom(a['el'])
        at.SetNoImplicit(True)
        rw.AddAtom(at)
    for b in m['bonds']:
        rw.AddBond(b['a'], b['b'], Chem.BondType.DOUBLE if b['order'] == 2 else Chem.BondType.SINGLE)
    mol = rw.GetMol()
    conf = Chem.Conformer(mol.GetNumAtoms())
    for i, a in enumerate(m['atoms']):
        conf.SetAtomPosition(i, Point3D(a['x'], a['y'], a['z']))
    conf.Set3D(True)
    mol.AddConformer(conf)
    Chem.SanitizeMol(mol)
    return mol


# ============================================================================ formula multisets
TARGET = (24, 52, 6, 12)                           # C, H, N, O of the kit
KIT = {'Abu': (4, 9, 1, 2), 'Nva': (5, 11, 1, 2), 'Nle': (6, 13, 1, 2), 'mAsp': (5, 9, 1, 4), 'Dab': (4, 10, 2, 2)}


def _count_multisets(cands, repeats=True, k=5):
    shape = tuple(x + 1 for x in TARGET)
    dp = np.zeros((k + 1,) + shape, dtype=np.int64)
    dp[0, 0, 0, 0, 0] = 1
    for (c, h, n, o) in sorted(set(cands)):
        if c > TARGET[0] or h > TARGET[1] or n > TARGET[2] or o > TARGET[3]:
            continue
        for j in (range(1, k + 1) if repeats else range(k, 0, -1)):
            dp[j, c:, h:, n:, o:] += dp[j - 1, :shape[0] - c, :shape[1] - h, :shape[2] - n, :shape[3] - o]
    return int(dp[k][TARGET])


def _space_710():
    """C 1-12, H >= 1, N 1-4, O 2-6, 1 to 3 rings or double bonds (DoU = C - H/2 + N/2 + 1)."""
    out = []
    for c in range(1, 13):
        for n in range(1, 5):
            for o in range(2, 7):
                for h in range(1, 2 * c + n + 3):
                    if (h + n) % 2 == 0 and 1 <= c - h / 2 + n / 2 + 1 <= 3:
                        out.append((c, h, n, o))
    return out


# formulae (C, H, N, O) of natural amino acids without sulfur, used to probe the "quasi-natural" space
NATURAL = {(2, 5, 1, 2): 'Gly', (3, 7, 1, 2): 'Ala/bAla/Sar', (3, 7, 1, 3): 'Ser', (5, 9, 1, 2): 'Pro',
           (5, 11, 1, 2): 'Val/Nva', (4, 9, 1, 3): 'Thr/Hse', (6, 13, 1, 2): 'Leu/Ile/Nle', (4, 8, 2, 3): 'Asn',
           (4, 7, 1, 4): 'Asp', (5, 10, 2, 3): 'Gln', (6, 14, 2, 2): 'Lys', (5, 9, 1, 4): 'Glu/mAsp',
           (6, 9, 3, 2): 'His', (9, 11, 1, 2): 'Phe', (6, 14, 4, 2): 'Arg', (9, 11, 1, 3): 'Tyr',
           (11, 12, 2, 2): 'Trp', (4, 9, 1, 2): 'Abu/Aib/GABA', (4, 10, 2, 2): 'Dab', (3, 8, 2, 2): 'Dap',
           (5, 12, 2, 2): 'Orn', (6, 11, 1, 4): 'Aad', (3, 5, 1, 4): 'Ama', (2, 6, 2, 2): 'diaminoacetic'}
PROTEINOGENIC = ['Gly', 'Ala/bAla/Sar', 'Ser', 'Pro', 'Val/Nva', 'Thr/Hse', 'Leu/Ile/Nle', 'Asn', 'Asp', 'Gln',
                 'Lys', 'Glu/mAsp', 'His', 'Phe', 'Arg', 'Tyr', 'Trp']


# ############################################################################ ANALYSIS PAGE
@claim('analysis.cc-series', S_AN, 'The four clock curves (5377 sampled generations) equal a recomputation',
       quotes=[(AN, 'Recomputed from binaire.bin over 20 000 generations'),
               (AN, 'The clock, cone and noise tabs plot data embedded in this page, computed offline from the same bytes.'),
               (AN, 'zlib, level 9, on the 8 192-byte packed field'),
               (AN, 'Heavy-atom mass — pixels in size-6/7/8 blobs (C/N/O)'),
               (RM, 'The other figures (clock curve, cone, noise curves, tables) are drawn from data embedded in the pages, computed offline from the same bytes.')],
       cost='slow')
def _(ctx):
    cc, sc = _cc(ctx), scan(ctx)
    gens = np.array(cc['gens'])
    out = [expect(cc['T'] == 20000 and gens.min() == 0 and gens.max() == 20000 and cc['star'] == STAR and cc['pop'] == 625,
                  computed=[int(gens.min()), int(gens.max()), cc['star'], cc['pop']], claimed='0..20000, star 6625, pop 625',
                  note=f'{len(gens)} sampled generations: every 4 outside 6375–6875, every one inside', item='range')]
    for key, col, label in (('comp', 'zlib9', 'zlib-9 size of the MSB-packed field (bytes)'),
                            ('mass', 'mass68', 'pixels in 8-connected components of 6 to 8 px'),
                            ('ncomp', 'ncomp', '8-connected components'), ('nsizes', 'nsizes', 'distinct component sizes')):
        mine = sc[col][gens]
        site = np.array(cc[key])
        bad = np.nonzero(mine != site)[0]
        note = label + (f'; first mismatch at generation {int(gens[bad[0]])}: computed {int(mine[bad[0]])}, page {int(site[bad[0]])}'
                        if len(bad) else '; all values identical')
        out.append(expect(len(bad) == 0, computed=f'{len(gens) - len(bad)}/{len(gens)} equal', claimed=f'{len(gens)} values',
                          note=note, item=key))
    return out


@claim('analysis.cc-fields', S_AN, 'The summary fields of the clock data (minimum, maximum, 50 % / 90 % generations)',
       quotes=[(AN, 'Recomputed from binaire.bin over 20 000 generations')], cost='slow')
def _(ctx):
    cc, sc = _cc(ctx), scan(ctx)
    z, m, n = sc['zlib9'], sc['mass68'], sc['ncomp']
    m0, top = int(m[0]), int(m[STAR])

    def first(thr):
        return int(np.nonzero(m >= thr)[0][0])
    mine = {'argmin_comp': int(np.argmin(z)), 'min_comp': int(z.min()), 'comp_star': int(z[STAR]),
            'argmax_mass': int(np.argmax(m)), 'max_mass': int(m.max()), 'mass_star': top,
            'ncomp_star': int(n[STAR]), 'ncomp_min': int(n.min()),
            'mass50_gen': first(m0 + 0.5 * (top - m0)), 'mass90_gen': first(m0 + 0.9 * (top - m0))}
    return [expect_eq(v, cc[k], item=k, note='over all 20 001 generations' if k not in ('comp_star', 'mass_star', 'ncomp_star') else '')
            for k, v in mine.items()]


@claim('analysis.clock-minimum', S_AN, 'Compression clock: unique minimum 611 B at 6625, 612 B at 6624, nothing below 661 B beyond ±100',
       quotes=[(AN, 'Why generation 6625?'), (AN, 'has a unique global minimum of 611 bytes at exactly generation 6625'),
               (AN, 'The previous generation is only one byte larger (612), but no generation more than 100 steps away gets below 661 bytes.'),
               (AN, 'The footer gives the number of steps; a blind receiver can also find it without the footer.'),
               (RM, '**Clock:** compressed-size curve over 20 000 generations with the minimum at 6625.')],
       cost='slow')
def _(ctx):
    z = scan(ctx)['zlib9']
    g = np.arange(len(z))
    far = np.abs(g - STAR) > 100
    i_far = int(np.argmin(np.where(far, z, 10 ** 9)))
    order = np.argsort(z, kind='stable')[:4]
    return [expect(int(np.argmin(z)) == STAR and int(z.min()) == 611 and int((z == z.min()).sum()) == 1,
                   computed=f'min {int(z.min())} B at {int(np.argmin(z))}, reached {int((z == z.min()).sum())}×',
                   claimed='unique 611 B at 6625', item='unique minimum',
                   note='lowest four: ' + ', '.join(f'{int(i)}: {int(z[i])} B' for i in order)),
            expect_eq(int(z[STAR - 1]), 612, item='generation 6624'),
            expect(int(z[i_far]) >= 661, computed=f'{int(z[i_far])} B at {i_far}', claimed='not below 661 B',
                   item='beyond ±100 generations', note='the lowest size more than 100 generations from 6625'),
            expect_eq(int(np.prod(footer_runs(ctx.frame()['footer'])[:4])), int(np.argmin(z)), item='footer count = blind minimum',
                      note='product of the first four footer run lengths vs the generation of the zlib minimum')]


@claim('analysis.clock-mass', S_AN, 'Heavy-atom mass peaks at 282 px only at 6625 (42 atoms of five molecules)',
       quotes=[(AN, 'peaks at 282 px precisely at 6625'), (AN, 'the 42 heavy atoms of the five molecules fully condensed')],
       cost='slow')
def _(ctx):
    m = scan(ctx)['mass68']
    census, _ = _census(ctx.decoded())
    pic = ctx.picture()
    heavy = census.get(6, 0) + census.get(7, 0) + census.get(8, 0)
    return [expect(int(m.max()) == 282 and int(np.argmax(m)) == STAR and int((m == m.max()).sum()) == 1,
                   computed=f'max {int(m.max())} px at {int(np.argmax(m))}, reached {int((m == m.max()).sum())}×',
                   claimed='282 px only at 6625', item='maximum'),
            expect_eq(6 * census.get(6, 0) + 7 * census.get(7, 0) + 8 * census.get(8, 0), 282, item='24·6 + 6·7 + 12·8',
                      note=f'blobs: {census.get(6, 0)} of 6 px, {census.get(7, 0)} of 7 px, {census.get(8, 0)} of 8 px'),
            expect_eq(heavy, 42, item='heavy atoms'),
            expect_eq(len(pic['molecules']), 5, item='molecules', note='connected bond graphs of the drawing')]


@claim('analysis.clock-components', S_AN, '195 objects at 6625 (42 + 95 + 58 = 52 H + 6 points); lowest count 189 at 6623, still fused',
       quotes=[(AN, 'At 6625 the field splits into exactly 195 objects = 42 atoms + 95 bond marks + 58 single pixels (52 H and 6 points)'),
               (AN, 'The lowest count, 189 , comes two generations earlier (6623), while atoms and bond marks are still fused into larger blobs.')],
       cost='slow')
def _(ctx):
    n = scan(ctx)['ncomp']
    census, ncomp = _census(ctx.decoded())
    pic = ctx.picture()
    c6623, _ = _census(ctx.gen(STAR - 2))
    big = {s: c for s, c in c6623.items() if s > 8}
    return [expect_eq(ncomp, 195, item='components at 6625'),
            expect_eq([census.get(6, 0) + census.get(7, 0) + census.get(8, 0), census.get(3, 0), census.get(1, 0)], [42, 95, 58],
                      item='42 atoms + 95 marks + 58 singletons'),
            expect_eq([len(pic['h_of']), len(pic['points'])], [52, 6], item='52 H + 6 points',
                      note='singletons reached by a mark (hydrogens) and the others (points), from the drawing'),
            expect(int(n.min()) == 189 and int(np.argmin(n)) == STAR - 2 and int((n == n.min()).sum()) == 1,
                   computed=f'min {int(n.min())} at {int(np.argmin(n))} (reached {int((n == n.min()).sum())}×)',
                   claimed='189 at 6623', item='lowest count'),
            expect(sum(big.values()) > 0, computed=f'components larger than 8 px at 6623: {big}', claimed='fused into larger blobs',
                   item='fused at 6623', note=f'census at 6623: {c6623}')]


@claim('analysis.clock-alphabet', S_AN, 'The size alphabet becomes {1,3,6,7,8} at the decode',
       quotes=[(AN, 'becomes the sharp set {1,3,6,7,8} at the decode'),
               (AN, "the resolved field's component census is {1,3,6,7,8}")], cost='slow')
def _(ctx):
    s = scan(ctx)['nsizes']
    census, _ = _census(ctx.decoded())
    return [expect_eq(sorted(census), [1, 3, 6, 7, 8], item='sizes at 6625'),
            expect(int(s.min()) == 5 and int((s == 5).sum()) == 1 and int(s[STAR]) == 5,
                   computed=f'5 sizes only at {[int(i) for i in np.nonzero(s == 5)[0]]}; otherwise at least {int(np.unique(s)[1])}',
                   claimed='the sharp set at the decode', item='uniqueness over 0..20000')]


@claim('analysis.cone-floors', S_AN, 'Cone: 15 floors from gen 0 to 8000, denser near 6625, each the real field with its heavy blobs',
       quotes=[(AN, 'Each floor is the CA field at one generation, stacked by time: 15 floors from gen 0 (bottom) to gen 8000 (top), closer together in time near the decode; the amber floor is gen 6625.'),
               (AN, 'Amber = heavy atoms (C/N/O blobs), cyan = bonds & hydrogens.'),
               (AN, 'the amber floor is the decoded image'),
               (RM, '**Cone:** the space-time cone of CA slices condensing to the amber t = 6625 floor.')])
def _(ctx):
    stack = _cc(ctx)['stack']
    gens = [s['gen'] for s in stack]
    gaps = np.diff(gens)
    near = [int(b - a) for a, b in zip(gens, gens[1:]) if abs(a - STAR) <= 800 and abs(b - STAR) <= 800]
    far = [int(b - a) for a, b in zip(gens, gens[1:]) if abs(a - STAR) > 800 or abs(b - STAR) > 800]
    out = [expect(len(stack) == 15 and gens[0] == 0 and gens[-1] == 8000 and STAR in gens and gens == sorted(gens),
                  computed=gens, claimed='15 floors, 0 .. 8000, incl. 6625', item='floors'),
           expect(max(near) < min(far), computed=f'gaps within ±800 of 6625: {near}; elsewhere: {far}',
                  claimed='closer together near the decode', item='spacing')]
    bad = []
    for s in stack:
        g = ctx.gen(s['gen'])
        heavy = _heavy_mask(g)
        mine = {(int(x), int(y)): int(heavy[y, x]) for y, x in zip(*np.nonzero(g))}
        site = {(p[0], p[1]): int(p[2]) for p in s['pts']}
        if mine != site or len(s['pts']) != len(site):
            bad.append(s['gen'])
    out.append(expect(not bad, computed=f'{15 - len(bad)}/15 floors identical (pixels and heavy flags)',
                      claimed='the CA field at each generation', item='pixels',
                      note='point = live cell (x = column, y = row); flag = cell in an 8-connected component of 6 to 8 px'
                           + (f'; differing floors: {bad}' if bad else '')))
    s6625 = next(s for s in stack if s['gen'] == STAR)
    out.append(expect({(p[0], p[1]) for p in s6625['pts']} == {(int(x), int(y)) for y, x in zip(*np.nonzero(ctx.decoded()))}
                      and sum(p[2] for p in s6625['pts']) == 282,
                      computed=f'{len(s6625["pts"])} points, {sum(p[2] for p in s6625["pts"])} heavy', claimed='the decoded image',
                      item='amber floor'))
    return out


@claim('analysis.cone-mass', S_AN, 'Heavy mass stays near 57 px until ~6000, passes half its rise at 6377, 282 px only at 6625',
       quotes=[(AN, 'stays near its starting 57 px until about gen 6000, first passes half of its rise at gen 6377 and reaches 282 px only at 6625'),
               (AN, 'Matter stays dispersed for most of the run and resolves into five compact clusters only late')],
       cost='slow')
def _(ctx):
    m = scan(ctx)['mass68']
    m0, top = int(m[0]), int(m[STAR])
    thr = m0 + 0.5 * (top - m0)
    early = m[:6001]
    share = (top - int(m[6000])) / (top - m0)
    return [expect_eq(m0, 57, item='generation 0'),
            expect(abs(float(early.mean()) - m0) <= 0.1 * m0 and share >= 0.75,
                   computed=f'mean {early.mean():.1f} px, median {np.median(early):.0f}, 95th percentile {np.percentile(early, 95):.0f} over 0..6000; '
                            f'{100 * share:.0f} % of the rise comes after 6000',
                   claimed='stays near 57 px until about 6000', item='until about 6000',
                   note=f'one-generation spike: {int(early.max())} px at {int(np.argmax(early))} (a cone floor); '
                        f'{int(m[6000])} px at 6000'),
            expect_eq(int(np.nonzero(m >= thr)[0][0]), 6377, item='half of the rise', note=f'threshold {thr} px'),
            expect(int(np.argmax(m)) == STAR and int((m == top).sum()) == 1 and top == 282,
                   computed=f'{top} px, reached only at {[int(i) for i in np.nonzero(m == top)[0]]}', claimed='282 px only at 6625',
                   item='only at 6625'),
            expect_eq(int(np.nonzero(m >= m0 + 0.9 * (top - m0))[0][0]), STAR, item='90 % of the rise',
                      note='"only late": 90 % of the rise is first reached at the decode itself'),
            expect_eq(len(ctx.picture()['molecules']), 5, item='five clusters')]


@claim('analysis.noise-curves', S_AN, 'Noise tab: the two plotted recovery curves match the experiment (40 trials per level)',
       quotes=[(AN, 'Recovery = share of the 42 heavy atoms whose element count comes back (blobs of 6, 7 and 8 px, counted up to the true 24 C, 6 N and 12 O)'),
               (AN, 'depth 6625 (original)'), (AN, 'depth 100 (hardened)'), (AN, 'bit-flips at gen 0'),
               (AN, 'bit-flips injected at generation 0')],
       cost='slow')
def _(ctx):
    nz = _nz(ctx)
    census, _ = _census(ctx.decoded())
    mc = _mc(ctx)['levels']                             # reference: 252 trials (depth 6625) / 1008 trials (depth 100)
    rep = noise(ctx)                                    # core.noise: the page's protocol replicated, 40 trials per level
    out = [expect_eq([census.get(6, 0), census.get(7, 0), census.get(8, 0)], nz['true'], item='true 24 C, 6 N, 12 O'),
           expect(nz['trials'] == 40 and nz['deep_depth'] == STAR and nz['shallow_depth'] == 100 and nz['flips'] == [0, 1, 2, 3, 4, 6, 8],
                  computed=[nz['trials'], nz['deep_depth'], nz['shallow_depth'], nz['flips']], claimed='40 trials, depths 6625 / 100',
                  item='protocol')]
    tests = sum(1 for f in nz['flips'] if f) * 2
    for key, depth in (('deep', STAR), ('shallow', 100)):
        for f in nz['flips']:
            site = nz[key][str(f)]
            r40 = rep[depth][f]['composition_mean']
            if f == 0:
                out.append(expect(site == 1.0 and r40 == 1.0, computed=r40, claimed=site, item=f'{key} 0 flips',
                                  note='no flip: the decode is exact'))
                continue
            d = mc[depth][f]
            boot = _boot40(d['comp'], 31 * depth + f)
            lo, hi = np.percentile(boot, [0.5, 99.5])
            p = _p_two_sided(boot, site)
            status = 'PASS' if p >= 0.01 else ('WARN' if p >= 0.01 / tests else 'FAIL')
            note = (f'expected {d["mean"]:.4f} ({d["n"]} trials); a 40-trial mean falls in [{lo:.3f}, {hi:.3f}] 99 % of the time '
                    f'(resampling our trials); two-sided p = {p:.4f} for the plotted value; core.noise replicate (40 trials): {r40:.4f}')
            if status == 'WARN':
                note += (f'. Unusually far from the expectation (p < 0.01) but not beyond what {tests} plotted points allow '
                         f'by chance (family-wise threshold {0.01 / tests:.4f})')
            out.append(Result(status, computed=round(d['mean'], 4), claimed=round(site, 4), note=note, item=f'{key} {f} flips'))
    return out


@claim('analysis.noise-text', S_AN, 'Noise text: one flip costs a quarter of the heavy atoms (76 %), eight flips leave 27 %',
       quotes=[(AN, 'The message carries no error correction : a single flip at gen 0 propagates through the 6625 reversible steps and costs on average a quarter of the heavy atoms'),
               (AN, '% recovered); eight flips leave')],
       cost='slow')
def _(ctx):
    nz, mc = _nz(ctx), _mc(ctx)
    lv = mc['levels'][STAR]
    out = []
    for f, label in ((1, '76 % recovered'), (8, '27 % after eight flips')):
        shown = round(nz['deep'][str(f)] * 100)                   # what the page renders: Math.round(NZ.deep[f]*100)
        d = lv[f]
        lo, hi = np.percentile(_boot40(d['comp'], 77 + f), [0.5, 99.5])
        out.append(expect(lo - 0.005 <= shown / 100 <= hi + 0.005, computed=f'{100 * d["mean"]:.1f} % (± {100 * d["se"]:.1f})',
                          claimed=f'{shown} %', item=label,
                          note=f'expectation from {d["n"]} trials; a 40-trial mean falls in [{100 * lo:.0f}, {100 * hi:.0f}] % 99 % of '
                               'the time (resampling our trials), widened by the page\'s rounding to a whole percent'))
    q, se = 1 - lv[1]['mean'], lv[1]['se']
    ci = (q - 1.96 * se, q + 1.96 * se)
    status = 'PASS' if ci[0] <= 0.25 <= ci[1] else ('WARN' if 0.2 <= q <= 0.3 else 'FAIL')
    out.append(Result(status, computed=f'{100 * q:.1f} % (95 % interval {100 * ci[0]:.0f}–{100 * ci[1]:.0f} %) of the 42 heavy atoms lost',
                      claimed='a quarter', item='a quarter',
                      note='the expected loss for one flip, from our trials; the page\'s own 40-trial sample gives 24 %'
                           + ('; "a quarter" holds only loosely (closer to a fifth)' if status == 'WARN' else '')))
    out.append(expect(lv[1]['ham_mean'] > 10, computed=f'1 flip -> {lv[1]["ham_mean"]:.0f} cells differ at 6625 on average',
                      claimed='propagates through the 6625 steps', item='propagation',
                      note=f'in {100 * lv[1]["ham_le1"]:.0f} % of the trials the flip stays a single differing cell (it never met '
                           'another particle)'))
    out.append(expect(mc['refs_ok'], computed=mc['refs_ok'], claimed=True, item='control',
                      note='the unperturbed bit of every batch reaches the decoded image (bit-sliced stepper = core.step)'))
    return out


@claim('analysis.noise-hardened', S_AN, 'Depth 100 keeps composition recovery above 95 % (same target, less amplification)',
       quotes=[(AN, 'Because amplification grows with step count, decoding at depth 100 instead of 6625 — same molecular target, obtained by running the image back 100 steps — keeps composition recovery above 95 % where the original degrades fast.')],
       cost='slow')
def _(ctx):
    nz, mc = _nz(ctx), _mc(ctx)
    sh, dp = mc['levels'][100], mc['levels'][STAR]
    body = _body100(ctx)
    g = body.copy()
    for t in range(100):
        g = step(g, t)
    lows = {f: d['mean'] - 3 * d['se'] for f, d in sh.items()}
    worst = min(lows, key=lows.get)
    return [expect(bool((g == ctx.decoded()).all()), computed='identical' if (g == ctx.decoded()).all() else 'differs',
                   claimed='same molecular target', item='depth-100 encoding',
                   note='the image run back 100 steps with the inverse rule, then 100 steps forward'),
            expect(all(v > 0.95 for v in lows.values()), computed={f: round(d['mean'], 4) for f, d in sh.items()},
                   claimed='above 95 % for 1–8 flips', item='recovery at depth 100',
                   note=f'{sh[worst]["n"]} trials per level; lowest lower bound (mean − 3 SE) {lows[worst]:.4f} at {worst} flips'),
            expect(all(v > 0.95 for v in nz['shallow'].values()), computed=min(nz['shallow'].values()), claimed='> 0.95',
                   item='plotted depth-100 curve'),
            expect(all(dp[f]['mean'] < sh[f]['mean'] - 0.2 for f in dp),
                   computed={f: [round(dp[f]['mean'], 3), round(sh[f]['mean'], 3)] for f in dp}, claimed='the original degrades fast',
                   item='depth 6625 vs 100'),
            expect(sh[1]['ham_mean'] < dp[1]['ham_mean'] / 3,
                   computed=f'1 flip: {sh[1]["ham_mean"]:.1f} cells differ after 100 steps, {dp[1]["ham_mean"]:.1f} after 6625',
                   claimed='amplification grows with step count', item='amplification')]


@claim('analysis.noise-no-ecc', S_AN, 'No error correction: every single flip changes the decoded image',
       quotes=[(AN, 'The message carries no error correction')], cost='slow')
def _(ctx):
    mc = _mc(ctx)
    d = mc['levels'][STAR][1]
    seed = ctx.seed()
    # a bijection maps distinct seeds to distinct images; check it on the rule's 16 block patterns too
    pats = np.array([[(p >> 3) & 1, (p >> 2) & 1, (p >> 1) & 1, p & 1] for p in range(16)], np.uint8)
    imgs = set()
    for p in pats:
        b = np.zeros((2, 2), np.uint8)
        b[0, 0], b[0, 1], b[1, 0], b[1, 1] = p
        imgs.add(step(b, 0).tobytes())
    return [expect(d['ham_min'] > 0, computed=f'{d["n"]}/{d["n"]} one-flip trials give an image different from the true one '
                                             f'(Hamming distance ≥ {d["ham_min"]})', claimed='no error correction', item='trials'),
            expect(len(imgs) == 16, computed=f'{len(imgs)} distinct images of the 16 block patterns', claimed='bijective rule',
                   item='bijection', note='a bijective rule cannot map a corrupted seed onto the true image')]


@claim('analysis.proofs-bytes', S_AN, 'Proofs tab: asis-proofs.js embeds the 8212-byte file and runs 6625 steps forward then back',
       quotes=[(AN, 'from the embedded 8 212-byte file right now: 6625 generations forward, then 6625 back with the inverse rule.')])
def _(ctx):
    raw = _js_b64(ctx, 'asis-proofs.js')
    src = ctx.src('asis-proofs.js')
    tstar = re.search(r'TSTAR\s*=\s*(\d+)', src)
    return [expect(raw == ctx.message(), computed=f'{len(raw)} bytes, SHA-256 {hashlib.sha256(raw).hexdigest()[:16]}…',
                   claimed='binaire.bin (8212 bytes)', item='embedded file'),
            expect_eq(int(tstar.group(1)) if tstar else None, STAR, item='TSTAR', note='steps forward, then the same number back')]


@claim('analysis.proofs-roundtrip', S_AN, 'LIVE card: 625 pixels conserved; 6625 inverse steps return the seed bit for bit (SHA-256)',
       quotes=[(AN, 'the CA conserves 625 active pixels, and 6625 steps of the inverse rule bring the field back to the seed bit for bit'),
               (AN, 'the 8 192-byte body; the whole 8 212-byte file hashes to')],
       cost='slow')
def _(ctx):
    pop = scan(ctx)['pop']
    g = ctx.decoded().copy()
    for t in range(STAR - 1, -1, -1):
        g = step(g, t, inverse=True)
    seed = ctx.seed()
    diff = int((g != seed).sum())
    body = ctx.message()[10:-10]
    back = np.packbits(g).tobytes()
    h_body, h_back, h_file = (hashlib.sha256(x).hexdigest() for x in (body, back, ctx.message()))
    wrong = ctx.decoded().copy()                      # negative control: the forward rule instead of the inverse
    for t in range(STAR - 1, -1, -1):
        wrong = step(wrong, t)
    return [expect(int(seed.sum()) == 625 and bool((pop == 625).all()), computed=f'{int(seed.sum())} at generation 0; min {int(pop.min())}, max {int(pop.max())} over 0..20000',
                   claimed='625 conserved', item='conservation'),
            expect(diff == 0, computed=f'{diff} of {g.size:,} bits differ', claimed='bit for bit', item='round trip',
                   note=f'negative control: running the forward rule back instead leaves {int((wrong != seed).sum())} bits different'),
            expect(h_back == h_body and h_body.startswith('2efe68c4') and h_body.endswith('5a149034'),
                   computed=f'{h_body[:8]}…{h_body[-8:]} before, {h_back[:8]}…{h_back[-8:]} after', claimed='2efe68c4…5a149034', item='body SHA-256'),
            expect(h_file.startswith('3239ac27') and h_file.endswith('7c589984') and len(ctx.message()) == 8212 and len(body) == 8192,
                   computed=f'{h_file[:8]}…{h_file[-8:]} ({len(ctx.message())} bytes; body {len(body)})', claimed='3239ac27…7c589984',
                   item='file SHA-256')]


@claim('analysis.proofs-census', S_AN, 'LIVE card: census {1:58, 3:95, 6:24, 7:6, 8:12}, 195 components, 625 px',
       quotes=[(AN, '42 heavy atoms (6/7/8→C/N/O) · 95 bond segments (size 3) · 58 size-1 (52 H + 6 assembly points)')])
def _(ctx):
    census, n = _census(ctx.decoded())
    pic = ctx.picture()
    return [expect_eq(census, {1: 58, 3: 95, 6: 24, 7: 6, 8: 12}, item='census'),
            expect_eq([n, int(ctx.decoded().sum())], [195, 625], item='components, pixels'),
            expect_eq([len(pic['h_of']), len(pic['points']), len(pic['marks'])], [52, 6, 95], item='52 H + 6 points, 95 marks'),
            expect(pic['valence_ok'], computed=pic['valence_ok'], claimed=True, item='6/7/8 → C/N/O',
                   note='with 6 px = C (valence 4), 7 px = N (3), 8 px = O (2), every atom has its valence in drawn bonds')]


def _header_states(ctx):
    hb = np.unpackbits(np.frombuffer(ctx.message()[2:10], dtype=np.uint8))
    return [hb[16 * s:16 * s + 16].reshape(4, 4) for s in range(4)]


@claim('analysis.proofs-header', S_AN, 'LIVE card: the header is four 4×4 states, each one Margolus step from the last',
       quotes=[(AN, 'the 10-byte header is four 4×4 Margolus states (the rule, worked out)'),
               (AN, 'four 4×4 states, each one Margolus step from the last')])
def _(ctx):
    st = _header_states(ctx)
    chain = [bool((step(st[s], s) == st[s + 1]).all()) for s in range(3)]
    other_phase = [bool((step(st[s], s + 1) == st[s + 1]).all()) for s in range(3)]
    ccw = [bool((step(st[s], s, inverse=True) == st[s + 1]).all()) for s in range(3)]
    return [expect_eq(ctx.message()[:10].hex(' '), 'ff ff 06 90 28 41 44 88 44 88', item='header bytes'),
            expect(all(chain), computed=chain, claimed=[True, True, True], item='chain',
                   note=f'step t uses the partition offset t & 1 on the 4×4 torus; controls: other phase {other_phase}, '
                        f'counter-clockwise {ccw}')]


@claim('analysis.proofs-footer', S_AN, 'LIVE card: footer run lengths 5·5·5·53 = 6625',
       quotes=[(AN, "the footer's run-lengths multiply to 6625 (the clock)"), (AN, 'footer 5·5·5·53'),
               (AN, 'the iteration count, encoded in the framing bits')])
def _(ctx):
    runs = footer_runs(ctx.frame()['footer'])
    return [expect_eq(ctx.frame()['footer'].hex(' '), 'f8 3e 00 00 00 00 00 00 0f ff', item='footer bytes'),
            expect_eq(runs[:4], [5, 5, 5, 53], item='run lengths', note=f'all runs: {runs}'),
            expect_eq(int(np.prod(runs[:4])), STAR, item='product')]


@claim('analysis.proofs-cards', S_AN, 'Proofs tab: six cards, four LIVE and two OFFLINE, the same as on the index',
       quotes=[(AN, 'Cards marked OFFLINE cite saved runs (method + counts stated).'),
               (AN, 'The two OFFLINE cards are cited: the blind-clock minimum against random seeds (a Monte-Carlo run, with its sample count) and the closed-loop pixel → SMILES validation (a deterministic check with RDKit).'),
               (RM, '**Proofs:** the same six cards as the index (four recomputed live, two cited offline).')])
def _(ctx):
    an = re.findall(r"proofCard\('(LIVE|OFFLINE)'", ctx.src(AN))
    ix = re.findall(r"card\('(LIVE|OFFLINE)'", ctx.src(IX))
    topics = lambda s: [t.lower() for t in re.findall(r"(?:proofCard|card)\('(?:LIVE|OFFLINE)',\s*\w+,\s*'([^']+)'", s)]
    key = lambda t: re.sub(r'[^a-z]', '', t.split(',')[0].split('—')[0])[:10]
    same = [key(a)[:6] == key(b)[:6] for a, b in zip(topics(ctx.src(AN)), topics(ctx.src(IX)))]
    return [expect_eq([an.count('LIVE'), an.count('OFFLINE')], [4, 2], item='analysis page'),
            expect_eq([ix.count('LIVE'), ix.count('OFFLINE')], [4, 2], item='index page'),
            expect(len(same) == 6 and all(same), computed=list(zip(topics(ctx.src(AN)), topics(ctx.src(IX)))),
                   claimed='the same six cards', item='same subjects', note='card titles, in order, on both pages (read from the source)')]


@claim('analysis.mc-gzip', S_AN, 'OFFLINE card: gzip minimum 623 B at 6625 = 611 B zlib + 12 B framing, 19 % below the median',
       quotes=[(AN, 'Monte-Carlo null — gzip minimum at gen 6625 (623 B: the 611-byte zlib stream plus 12 bytes of gzip framing), 19 % below the median generation'),
               (IX, 'Monte-Carlo null: gzip minimum at gen 6625 , 19% below baseline'),
               (RM, 'A gzip complexity dip ~19 % below baseline')],
       cost='slow')
def _(ctx):
    sc = scan(ctx)
    gz, z = sc['gzip9'], sc['zlib9']
    med = float(np.median(gz))
    return [expect(int(np.argmin(gz)) == STAR and int(gz.min()) == 623 and int((gz == 623).sum()) == 1,
                   computed=f'{int(gz.min())} B at {int(np.argmin(gz))}', claimed='623 B at 6625', item='gzip minimum'),
            expect(set((gz - z).tolist()) == {12}, computed=sorted(set((gz - z).tolist())), claimed='+12 B',
                   item='gzip − zlib', note='10-byte gzip header + 8-byte trailer replace zlib\'s 2-byte header + 4-byte Adler-32'),
            expect_rounds_to(100 * (1 - 623 / med), '19', item='below the median',
                             note=f'median gzip size over generations 0..20000: {med:.0f} B; with zlib: {100 * (1 - 611 / float(np.median(z))):.1f} %')]


@claim('analysis.mc-proxies', S_AN, 'OFFLINE card: four proxies (gzip, PNG, run-length, block entropy) all bottom at 6625',
       quotes=[(AN, 'four proxies (gzip·PNG·run-length·block-entropy) all bottom within one 25-gen step'),
               (IX, 'four proxies agree within one step')],
       cost='slow')
def _(ctx):
    px, gz = _proxies(ctx), scan(ctx)['gzip9']
    grid, loc = px['grid'], px['local']
    t = grid['t']
    arg = {'gzip': int(t[np.argmin(gz[t])]), 'PNG': int(t[np.argmin(grid['png'])]),
           'run-length': int(t[np.argmin(grid['runs'])]), 'block-entropy': int(t[np.argmin(grid['entropy'])])}
    loc_arg = {k: int(loc['t'][np.argmin(loc[k])]) for k in ('gzip', 'png', 'runs', 'entropy')}
    return expect(all(abs(v - STAR) <= 25 for v in arg.values()) and max(arg.values()) - min(arg.values()) <= 25,
                  computed=arg, claimed='all within one 25-generation step',
                  note='minimum of each proxy over generations 0..20000 sampled every 25 (6625 is on the grid); PNG = Pillow 1-bit '
                       'PNG size, run-length = runs in the row-major raster, block entropy = Shannon entropy of the 2×2 blocks; '
                       f'at full resolution within 6625 ± 100: {loc_arg}')


@claim('analysis.mc-null', S_AN, 'OFFLINE card: 60 random seeds, deepest dip 27 B vs message 122 B, P < 0.017',
       quotes=[(AN, '60 random 625-pixel seeds: deepest dip 27 B vs message 122 B'), (AN, 'P<0.017'),
               (IX, '60 random seeds: deepest dip 27 B vs message 122 B — P<0.017'),
               (RM, 'across 60 random 625-pixel seeds the deepest null dip is far shallower (Monte-Carlo P < 0.017)'),
               (RM, 'the blind-clock Monte-Carlo null (P < 0.017)')],
       cost='slow')
def _(ctx):
    curves = _null(ctx)
    gz = scan(ctx)['gzip9']
    msg = gz[0:NULL_T + 1:NULL_STRIDE]
    dips = np.median(curves, axis=1) - curves.min(axis=1)
    msg_dip = float(np.median(msg) - msg.min())
    # spread of "the deepest of 60 dips": per-seed dips (positive, right-skewed) ~ log-normal fitted to ours,
    # 20 000 simulated sets of 60
    ld = np.log(dips)
    sim = np.exp(np.random.default_rng(1).normal(ld.mean(), ld.std(ddof=1), (20000, NULL_SEEDS))).max(axis=1)
    lo, hi = np.percentile(sim, [1, 99])
    exceed = int((dips >= msg_dip).sum())
    full = float(np.median(gz) - gz.min())
    return [expect(lo <= 27 <= hi, computed=f'{dips.max():.1f} B', claimed='27 B', item='deepest null dip',
                   note=f'{NULL_SEEDS} uniformly random 625-pixel seeds (rng {NULL_RNG}); dip = median − minimum of the gzip-9 size '
                        f'over generations 0..{NULL_T} every {NULL_STRIDE} (this definition reproduces the 27 B); per-seed dips '
                        f'{dips.mean():.1f} ± {dips.std(ddof=1):.1f} B; under a log-normal fit the deepest of 60 falls in '
                        f'[{lo:.1f}, {hi:.1f}] B (1–99 %)'),
            WARN(computed=f'{msg_dip:.0f} B', claimed='122 B', item='message dip',
                 note=f'not reproduced: the same definition gives {msg_dip:.0f} B for the message (median {np.median(msg):.0f} − min '
                      f'{msg.min()}); over all 20 001 generations {full:.0f} B; no window 0..T (T = 6625..20000, every 25 generations), '
                      'with a median or a mean baseline, gives 122 B; the page does not define the dip'),
            expect(exceed == 0 and msg_dip > 3 * dips.max(), computed=f'{exceed} of {NULL_SEEDS} null dips reach the message dip; '
                   f'P ≤ 1/{NULL_SEEDS + 1} = {1 / (NULL_SEEDS + 1):.4f}', claimed='P < 0.017', item='P-value',
                   note='with no exceedance among 60 seeds the Monte-Carlo p-value is (0 + 1)/(60 + 1); "far shallower": '
                        f'{dips.max():.0f} B vs {msg_dip:.0f} B')]


@claim('analysis.closed-loop', S_AN, 'OFFLINE card: pixel graphs isomorphic to the MMFF94 models (5/5, 37/37 bonds), SMILES 5/5',
       quotes=[(AN, "heavy-atom graphs reconstructed from pixels are graph-isomorphic to the exhibit's MMFF94"),
               (AN, 'geometry for 5/5 monomers (37/37 bonds)'),
               (AN, 'RDKit valence perception → canonical SMILES match the reference for all five'), (AN, 'Abu·Nva·Nle·mAsp·Dab'),
               (RM, '(37 heavy–heavy edges + 6 carbonyl second-strokes + 52 bonds to hydrogen = 95 size-3 segments)'),
               (RM, 'graph-isomorphic to the MMFF94 reference for 5/5 monomers'),
               (RM, 'RDKit canonical SMILES match the reference **5/5**'),
               (RM, 'the closed-loop pixel → SMILES validation (5/5, a deterministic RDKit check)'),
               (IX, 'deterministic check: heavy-atom graphs graph-isomorphic to MMFF94 for 5/5 monomers (37/37 bonds)'),
               (IX, 'RDKit valence → canonical SMILES match reference for all five')])
def _(ctx):
    if ctx.rd() is None:
        return SKIP('RDKit not available')
    from rdkit import Chem
    from .core import ELEMENT, mol_from_picture
    pic = ctx.picture()
    hp = pic['heavy_pairs']
    nh = sum(1 for m in pic['marks'] if sorted(k for k, _ in m['ends']) == ['a', 'd'])
    out = [expect_eq([len(hp), sum(1 for v in hp.values() if v == 2), nh, len(pic['marks'])], [37, 6, 52, 95],
                     item='37 + 6 + 52 = 95 marks', note='bonded heavy pairs, pairs drawn with two marks, marks to a hydrogen, all marks')]
    models = {m['code']: m for m in ctx.embedded_json(IX)['kit']}
    iso, smi, edges = [], [], 0
    for mol in pic['molecules']:
        name = mol['name']
        heavy = [a for a in mol['atoms'] if pic['Zall'][a] > 1]
        pos = {a: i for i, a in enumerate(heavy)}
        el1 = [ELEMENT[pic['Zall'][a]] for a in heavy]
        adj1 = [set() for _ in heavy]
        for (a, b) in hp:
            if a in pos and b in pos:
                adj1[pos[a]].add(pos[b])
                adj1[pos[b]].add(pos[a])
        mdl = models[name]
        idx = [i for i, a in enumerate(mdl['atoms']) if a['el'] != 'H']
        xyz = np.array([[mdl['atoms'][i][k] for k in 'xyz'] for i in idx])
        el2 = [mdl['atoms'][i]['el'] for i in idx]
        adj2 = [set() for _ in idx]
        for i, j in itertools.combinations(range(len(idx)), 2):      # bonds perceived from the coordinates alone
            if np.linalg.norm(xyz[i] - xyz[j]) < COV[el2[i]] + COV[el2[j]] + 0.4:
                adj2[i].add(j)
                adj2[j].add(i)
        edges += sum(map(len, adj2)) // 2
        iso.append(_isomorphic(el1, adj1, el2, adj2))
        drawn = Chem.MolToSmiles(Chem.RemoveHs(mol_from_picture(pic, name)))
        smi.append(drawn == Chem.MolToSmiles(Chem.MolFromSmiles(REF_SMILES[name])))
    names = [m['name'] for m in pic['molecules']]
    out += [expect(all(iso) and edges == 37, computed=f'{sum(iso)}/5 isomorphic, {edges} bonds in the models',
                   claimed='5/5 (37/37 bonds)', item='graph isomorphism',
                   note='heavy-atom graph of the drawing vs bonds perceived from the coordinates of the index.html models '
                        '(distance < r_cov1 + r_cov2 + 0.4 Å), element-labelled isomorphism by exhaustive search'),
            expect(all(smi), computed=f'{sum(smi)}/5 ({", ".join(n for n, ok in zip(names, smi) if ok)})', claimed='5/5',
                   item='canonical SMILES', note='drawn graph with its hydrogens, sanitised by RDKit, vs SMILES written from the IUPAC names'),
            expect_eq(sorted(names), sorted(['Abu', 'Nva', 'Nle', 'mAsp', 'Dab']), item='the five monomers')]
    return out


@claim('analysis.readme-noise', S_AN, 'README: the Noise tab plots the recovery of the 42 heavy atoms against 0–8 bit flips, at depths 6625 and 100, 40 trials per point',
       quotes=[(RM, '**Noise:** recovery of the 42 heavy atoms against the number of bit flips at generation 0 (0 to 8), at'),
               (RM, 'depth 6625 and at depth 100, 40 trials per point.')])
def _(ctx):
    nz = _nz(ctx)
    src = ctx.src(AN)
    body = src[src.find('function drawNoise'):src.find('function updateNoiseReadout')]
    lines = re.findall(r'line\(NZ\.(\w+)', body)
    ok = (sorted(lines) == ['deep', 'shallow'] and nz['flips'] == [0, 1, 2, 3, 4, 6, 8] and nz['trials'] == 40
          and nz['deep_depth'] == STAR and nz['shallow_depth'] == 100 and nz['true'] == [24, 6, 12])
    return expect(ok, computed=f'plotted series {lines}: recovery of {sum(nz["true"])} heavy atoms ({nz["true"]} C, N, O) at depth {nz["deep_depth"]} '
                               f'and {nz["shallow_depth"]}, flips {nz["flips"]}, {nz["trials"]} trials per point',
                  claimed='42 heavy atoms, flips 0 to 8, depths 6625 and 100, 40 trials',
                  note='read from the embedded data and drawNoise()')


# ############################################################################ FRONTIERS PAGE
@claim('frontiers.composition', S_FR, 'The census pins C24 N6 O12 and, through valences, 52 H',
       quotes=[(FR, 'The atom census fixes the aggregate composition exactly.'),
               (FR, 'is pinned exactly by the 625-pixel census')])
def _(ctx):
    census, _ = _census(ctx.decoded())
    c, n, o, marks, ones = census.get(6, 0), census.get(7, 0), census.get(8, 0), census.get(3, 0), census.get(1, 0)
    h = 2 * marks - (4 * c + 3 * n + 2 * o)
    tgt = _fr(ctx)['bits']['target']
    return [expect_eq([c, n, o], [tgt['C'], tgt['N'], tgt['O']], item='C, N, O', note='blobs of 6, 7, 8 px'),
            expect_eq(h, tgt['H'], item='H', note=f'each 3-px mark is one bond unit: 2 × {marks} marks − (4·{c} + 3·{n} + 2·{o}) valences '
                                                  f'= {h} hydrogen bonds; the other {ones - h} singletons are the points'),
            expect_eq(len(ctx.picture()['h_of']), h, item='H in the drawing')]


@claim('frontiers.identity-fibre', S_FR, '25 856 five-formula combinations of 710 formulae share the aggregate: 14.66 bits',
       quotes=[(FR, '25 856 combinations, repeats allowed, of the 710 amino-acid-like formulae with C 1–12, H ≥ 1, N 1–4, O 2–6 and 1 to 3 rings or double bonds'),
               (FR, 'identity bits open (permissive fiber)'),
               (FR, 'it does not determine which five monomers'),
               (FR, 'the drawn bond graph — not the census — is what fixes the specific five monomers'),
               (FR, 'the census leaves this many bits open; the explicit bonds resolve it to one set'),
               (FR, 'identity (which 5 monomers)'),
               (FR, 'monomer sets sharing C₂₄N₆O₁₂·52H')])
def _(ctx):
    full = _fr(ctx)['bits']['full']
    space = ctx.data('fr.space710', _space_710)
    n = ctx.data('fr.fibre', lambda: _count_multisets(space))
    sets = ctx.data('fr.fibre_sets', lambda: _count_multisets(space, repeats=False))
    drawn = sorted(tuple(m['count'][e] for e in ('C', 'H', 'N', 'O')) for m in ctx.picture()['molecules'])
    return [expect_eq(len(space), full['candidates'], item='candidate formulae'),
            expect_eq(n, full['fiber'], item='multisets', note=f'{sets} without repeats'),
            expect_rounds_to(math.log2(n), str(full['ambiguity_bits']), item='bits (page data)'),
            expect(all(v in space for v in KIT.values()) and _fr(ctx)['bits']['kit_in_full_space'],
                   computed=all(v in space for v in KIT.values()), claimed=True, item='kit in the space'),
            expect_eq(drawn, sorted(KIT.values()), item='the bonds give one set',
                      note='formulae (C, H, N, O) of the five connected bond graphs of the drawing'),
            WARN(computed=f'{n:,} multisets of molecular formulae', claimed='monomer sets', item='stat label',
                 note='the stat calls them "monomer sets", but the count is of five-formula combinations; each formula stands '
                      'for several isomers (frontiers.isomers), so the number of monomer sets sharing the census is larger and '
                      f'{math.log2(n):.2f} bits is a lower bound on the identity ambiguity; the page\'s own note says "combinations"')]


@claim('frontiers.isomers', S_FR, 'Each kit formula stands for several isomers',
       quotes=[(RM, 'each formula also stands for several isomers')])
def _(ctx):
    if ctx.rd() is None:
        return SKIP('RDKit not available')
    from rdkit import Chem
    from rdkit.Chem.rdMolDescriptors import CalcMolFormula
    isomers = {'Abu': ['CCC(N)C(=O)O', 'CC(C)(N)C(=O)O', 'NCCCC(=O)O'],                 # Abu, Aib, GABA
               'Nva': ['CCCC(N)C(=O)O', 'CC(C)C(N)C(=O)O'],                              # norvaline, valine
               'Nle': ['CCCCC(N)C(=O)O', 'CC(C)CC(N)C(=O)O', 'CCC(C)C(N)C(=O)O'],        # norleucine, leucine, isoleucine
               'mAsp': ['CC(C(=O)O)C(N)C(=O)O', 'NC(CCC(=O)O)C(=O)O'],                   # 3-methylaspartic, glutamic acid
               'Dab': ['NCCC(N)C(=O)O', 'CNCC(N)C(=O)O']}                                # Dab, BMAA
    out = []
    for name, smis in isomers.items():
        f = {CalcMolFormula(Chem.MolFromSmiles(s)) for s in smis}
        can = {Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in smis}
        out.append(expect(len(f) == 1 and len(can) == len(smis), computed=f'{f.pop()}: {len(can)} distinct amino acids',
                          claimed='several isomers', item=name))
    return out


@claim('frontiers.natural-space', S_FR, '"39 quasi-natural sets" from 14 formulae (5.29 bits)',
       quotes=[(FR, '39 quasi-natural sets'), (FR, 'the identity ambiguity spans 5.3–14.7 bits depending on the candidate space')])
def _(ctx):
    nat = _fr(ctx)['bits']['natural']
    prot = [f for f, nm in NATURAL.items() if nm in PROTEINOGENIC]
    acyclic = [(c, 2 * c + n + 2 - o, n, o) for c in range(2, 7) for n in (1, 2) for o in (2,)] + \
              [(c, 2 * c + 1 + 2 - 4, 1, 4) for c in range(3, 7)]

    def subsets():
        pool = sorted(NATURAL)
        kit = set(KIT.values())
        ms = [cmb for cmb in itertools.combinations_with_replacement(range(len(pool)), 5)
              if tuple(sum(pool[i][j] for i in cmb) for j in range(4)) == TARGET]
        masks = np.array([sum(1 << i for i in set(cmb)) for cmb in ms], dtype=np.int64)
        kitm = sum(1 << pool.index(f) for f in kit)
        rest = [i for i in range(len(pool)) if not (kitm >> i) & 1]
        hits = 0
        for extra in itertools.combinations(rest, nat['candidates'] - len(kit)):
            m = kitm | sum(1 << i for i in extra)
            hits += int(((masks & ~m) == 0).sum()) == nat['fiber']
        return len(pool), len(ms), hits
    npool, nms, hits = ctx.data('fr.natural_subsets', subsets)
    counts = {'17 proteinogenic CHNO formulae': (len(set(prot)), _count_multisets(prot)),
              'proteinogenic + kit': (len(set(prot) | set(KIT.values())), _count_multisets(prot + list(KIT.values()))),
              'acyclic C2–C6, NH2 and COOH only': (len(set(acyclic)), _count_multisets(acyclic))}
    return [expect_rounds_to(math.log2(nat['fiber']), str(nat['ambiguity_bits']), item='5.29 = log2 39'),
            WARN(computed={k: f'{a} formulae → {b} sets' for k, (a, b) in counts.items()}, claimed='14 formulae → 39 sets',
                 item='the 14-formula space',
                 note=f'not reproducible: the page does not define the space; natural definitions give other counts, and {hits} '
                      f'different 14-formula subsets (kit included) of a {npool}-formula pool of natural CHNO amino-acid formulae '
                      'give exactly 39, so the figure cannot be identified')]


@claim('frontiers.configuration', S_FR, 'Six stereocentres: twelve bent marks fix five bits (64 → 2), the mirror bit is absent',
       quotes=[(FR, 'the twelve bent bond marks for five of the six configuration bits'),
               (FR, 'configuration bits: 5 drawn by the bent bond marks, 1 unencodable'),
               (FR, 'Of the six configuration bits, the twelve bent bond marks fix five'),
               (FR, 'the sixth, which mirror image, is structurally absent'),
               (FR, 'two bent marks on each of the 6 stereocenters fix every center relative to the others: 64 stereoisomers -> 2'),
               (FR, 'which mirror image: no flat picture can carry it without a convention shared with the sender'),
               (FR, 'configuration, relative (5 of the 6 bits)')])
def _(ctx):
    pic = ctx.picture()
    cfg = _fr(ctx)['bits']['config']
    cen = pic['centres']
    bent = [m for m in pic['marks'] if m['bent']]
    per = [len(c['glyphs']) for c in cen]
    mirror = all(c['label_K'] != c['label_W'] for c in cen)
    states = len({tuple(c['label_K'] for c in cen), tuple(c['label_W'] for c in cen)})
    return [expect_eq([len(cen), 2 ** len(cen)], [cfg['stereocenters'], cfg['states']], item='6 stereocentres, 64 isomers'),
            expect(len(bent) == 12 and per == [2] * 6 and pic['stray_bent'] == 0, computed=f'{len(bent)} bent marks, {per} per centre, '
                   f'{pic["stray_bent"]} elsewhere', claimed='two on each of the six centres', item='bent marks'),
            expect(mirror and states == cfg['surviving_states'], computed=f'{states} configurations; the two depth readings '
                   f'{"invert every centre" if mirror else "do not mirror"}', claimed='64 → 2, a mirror pair', item='64 → 2',
                   note='CIP labels of the six centres under the two depth readings of the bent marks (core.picture)'),
            expect_eq([round(math.log2(2 ** len(cen) / states)), round(math.log2(states))], [cfg['drawn_bits'], cfg['absent_bits']],
                      item='5 drawn + 1 absent bits')]


@claim('frontiers.phase-data', S_FR, 'Decodability vs complexity: the text matches the plotted data (15–20/40, 599/600, ±7 points)',
       quotes=[(FR, '15 to 20 targets in 40 at complexity one, and 599 of 600 trials from complexity five upward (the one failure is at complexity six on the 48-cell grid)'),
               (FR, 'for grid sizes 32/48/64 (40 trials each, depth 40)'),
               (FR, 'The three curves cross within their sampling error (about ±7 points at 40 trials): these data show no threshold that sharpens with grid size'),
               (RM, '(B) **blind decodability vs target complexity** on 32/48/64 grids')])
def _(ctx):
    try:
        from scipy.stats import chi2_contingency
    except ImportError:
        return SKIP('needs SciPy')
    ph = _fr(ctx)['phase']
    tr = ph['trials']
    P = {int(k): v for k, v in ph['P'].items()}
    k = {s: [round(p * tr) for p in v] for s, v in P.items()}
    c1 = sorted(k[s][0] for s in P)
    from5 = [(s, c, k[s][i]) for s in P for i, c in enumerate(ph['comps']) if c >= 5]
    fails = [(s, c) for s, c, x in from5 if x < tr]
    se = {p: 100 * math.sqrt(p * (1 - p) / tr) for p in sorted({p for v in P.values() for p in v if 0 < p < 1})}
    pvals = []
    for i, c in enumerate(ph['comps']):
        tab = np.array([[k[s][i], tr - k[s][i]] for s in sorted(P)])
        if (tab[:, 1] > 0).any() and (tab[:, 0] > 0).all():
            pvals.append((c, float(chi2_contingency(tab)[1])))
    orders = {tuple(sorted(P, key=lambda s: -P[s][i])) for i in range(4)}
    return [expect(c1[0] == 15 and c1[-1] == 20, computed=c1, claimed='15 to 20 of 40', item='complexity one'),
            expect(sum(x for _, _, x in from5) == 599 and len(from5) * tr == 600 and fails == [(48, 6)],
                   computed=f'{sum(x for _, _, x in from5)}/{len(from5) * tr}, failures at {fails}', claimed='599/600, the failure at 48, complexity 6',
                   item='from complexity five'),
            expect(sorted(P) == [32, 48, 64] and tr == 40 and ph['depth'] == 40, computed=[sorted(P), tr, ph['depth']],
                   claimed='32/48/64, 40 trials, depth 40', item='design'),
            expect(5 <= max(se.values()) <= 8.5, computed=f'binomial SE {min(se.values()):.1f}–{max(se.values()):.1f} points',
                   claimed='about ±7 points', item='sampling error', note='sqrt(p(1−p)/40) over the plotted values strictly between 0 and 1'),
            expect(len(orders) > 1 and all(p > 0.05 for _, p in pvals),
                   computed=f'{len(orders)} different orderings of the sizes over complexities 1–4; homogeneity p-values '
                            + ', '.join(f'{c}: {p:.2f}' for c, p in pvals),
                   claimed='curves cross within their sampling error', item='curves cross',
                   note='chi-square test of equal success rates across the three sizes at each complexity'),
            expect(all(v is None for v in ph['critical'].values()), computed=ph['critical'], claimed='no threshold', item='threshold')]


@claim('frontiers.phase-protocol', S_FR, 'Decodability vs complexity: the experiment itself',
       quotes=[(FR, 'Synthetic targets of increasing structural complexity were encoded (run backward a fixed depth) and tested: a target is decodable if a blind compression clock has an isolated minimum at the true depth.')])
def _(ctx):
    return INFO('not re-run: the page states the protocol only in outline. The target generator ("number of drawn features"), '
                'the compression proxy and its scan range, and what counts as an "isolated" minimum are not given, and no script '
                'is in the repository, so the 1080 trials cannot be reproduced; only their consistency with the text is checked '
                '(frontiers.phase-data)')


@claim('frontiers.homology', S_FR, 'H0 persistence: the curve, and a plateau of exactly 11 components (5 molecules + 6 points) for r ≈ 3–16 px',
       quotes=[(FR, 'Growing a linking radius over the 625-pixel cloud, the number of connected components collapses and then holds at a wide plateau of exactly 11 — the five molecules plus the six assembly points — across radii of ~3–16 px'),
               (FR, 'Eleven components, stable across scale'),
               (RM, 'a **persistent-homology** panel')])
def _(ctx):
    try:
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        from scipy.spatial import cKDTree
    except ImportError:
        return SKIP('needs SciPy')
    h0 = _fr(ctx)['extras']['h0']
    pts = np.argwhere(ctx.decoded())
    tree = cKDTree(pts)

    def comps(r):
        e = tree.query_pairs(r + 1e-9, output_type='ndarray')
        a = coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(len(pts), len(pts)))
        return connected_components(a, directed=False)
    curve = [[r, int(comps(r)[0])] for r, _ in h0['curve']]
    bad = [(r, c, s) for (r, c), (_, s) in zip(curve, h0['curve']) if c != s]
    plateau = [r for r, c in curve if c == 11]
    n, lab = comps(plateau[0])
    groups = {}
    for (y, x), l in zip(pts, lab):
        groups.setdefault(int(l), set()).add((int(x), int(y)))
    pic = ctx.picture()
    want = [set(map(tuple, v)) for v in pic['mol_pixels'].values()] + [{(p['x'], p['y'])} for p in pic['points']]
    same = sorted(map(sorted, groups.values())) == sorted(map(sorted, want))
    pl = h0['plateau']
    return [expect(not bad, computed=f'{len(curve) - len(bad)}/{len(curve)} radii identical', claimed=f'{len(curve)} plotted points',
                   item='curve', note='single linkage: two live pixels linked when their distance is ≤ r' + (f'; differences {bad}' if bad else '')),
            expect([plateau[0], plateau[-1], plateau[-1] - plateau[0]] == [pl['r_from'], pl['r_to'], pl['persistence']]
                   and all(c == 11 for r, c in curve if plateau[0] <= r <= plateau[-1]),
                   computed=f'11 components for r = {plateau[0]} .. {plateau[-1]}', claimed='~3–16 px', item='plateau'),
            expect(same, computed=f'{len(groups)} groups = the five molecules (atoms, marks, hydrogens) and the six points' if same else 'differs',
                   claimed='five molecules plus the six assembly points', item='what the 11 are'),
            expect_eq(h0['n_points'], len(pts), item='625-pixel cloud')]


@claim('frontiers.energy-water', S_FR, 'Assembling the kit into the pentapeptide releases four waters',
       quotes=[(FR, 'Assembling the kit into the pentapeptide releases four waters.'), (FR, '4 H₂O released')])
def _(ctx):
    if ctx.rd() is None:
        return SKIP('RDKit not available')
    from rdkit.Chem.rdMolDescriptors import CalcMolFormula
    lin = _mol_from_model(ctx.embedded_json(IX)['linear'])
    kit = [sum(v[i] for v in KIT.values()) for i in range(4)]
    return [expect_eq(len(ctx.picture()['molecules']) - 1, 4, item='peptide bonds of a linear chain of 5'),
            expect_eq(CalcMolFormula(lin), f'C{kit[0]}H{kit[1] - 8}N{kit[2]}O{kit[3] - 4}', item='peptide = kit − 4 H2O',
                      note=f'kit C{kit[0]}H{kit[1]}N{kit[2]}O{kit[3]}; the formula of the exhibit\'s linear pentapeptide model'),
            expect_eq(_fr(ctx)['extras']['energetics']['waters'], 4, item='page data')]


@claim('frontiers.energy-mmff', S_FR, 'MMFF94 steric-energy difference −63.5 kcal/mol (kit 75.5, peptide 12.0, water 0.0)',
       quotes=[(FR, 'MMFF94 energies of different molecules share no common zero'),
               (FR, 'MMFF94 steric-energy difference (kcal/mol) — not a reaction energy'),
               (FR, 'for kit -> peptide + 4 H2O')])
def _(ctx):
    if ctx.rd() is None:
        return SKIP('RDKit not available')
    from rdkit import Chem
    from rdkit.Chem import AllChem
    en = _fr(ctx)['extras']['energetics']
    ix = ctx.embedded_json(IX)
    lin_mol = _mol_from_model(ix['linear'])
    lin, _ = _mmff_energy(lin_mol)
    kit_sp, kit_min = 0.0, 0.0
    for m in ix['kit']:
        mol = _mol_from_model(m)
        e0, e1 = _mmff_energy(mol, minimise=True)
        kit_sp += e0
        kit_min += e1
    w = Chem.AddHs(Chem.MolFromSmiles('O'))
    AllChem.EmbedMolecule(w, randomSeed=7)
    _, ew = _mmff_energy(w, minimise=True)
    return [expect_rounds_to(lin, f'{en["E_peptide"]:.1f}', item='E peptide', note="single-point MMFF94 of index.html's linear pentapeptide model"),
            expect_rounds_to(ew, f'{en["E_water"]:.1f}', item='E water', note='MMFF94 minimum of H2O'),
            expect_eq(round(en['E_peptide'] + en['waters'] * en['E_water'] - en['E_kit'], 1), en['dE_gasphase_kcal'], item='arithmetic'),
            WARN(computed=f'{kit_sp:.1f} (single point); {kit_min:.1f} (locally minimised)', claimed=f'{en["E_kit"]}', item='E kit',
                 note=f'the page\'s kit energy matches the July 2026 kit models (sum 75.47 kcal/mol for the geometry of commit 9990357), '
                      f'replaced in 8e5536d; with the exhibit\'s current models the difference is {lin - kit_sp:.1f} kcal/mol '
                      f'({lin - kit_min:.1f} after minimisation), not −63.5. The page itself warns the number is not a reaction energy')]


@claim('frontiers.energy-uphill', S_FR, 'In water the condensation runs uphill (the water paradox)',
       quotes=[(FR, 'In a prebiotic ocean the condensation runs uphill'), (FR, 'uphill in bulk water (the paradox)'),
               (FR, 'in bulk water the condensation is disfavoured (the prebiotic water paradox)')])
def _(ctx):
    return INFO('thermodynamics, not recomputable from the bytes or with a force field: peptide-bond formation in liquid water '
                'is endergonic (hydrolysis is favoured; standard textbook result, a few kcal/mol per bond), which is the '
                '"water paradox" of prebiotic chemistry; the page states it qualitatively and correctly')


@claim('frontiers.readme-panels', S_FR, 'README: the page shows the ladder, decodability, H0 and energetics; PNG export of all panels',
       quotes=[(RM, 'Static plots: (A) the **information ladder** — what the atom census leaves open, in bits'),
               (RM, '**Export:** PNG (all panels).'), (FR, 'Export PNG (all panels)')])
def _(ctx):
    src = ctx.src(FR)
    cards = re.findall(r'<div class="card" id="(c-[a-z]+)"', src)
    m = re.search(r"const cvs=\[([^\]]+)\]", src)
    exported = re.findall(r"\$\('(\w+)'\)", m.group(1)) if m else []
    canv = re.findall(r'<canvas id="(\w+)"', src)
    return [expect_eq(cards, ['c-ladder', 'c-phase', 'c-homology', 'c-energy'], item='the four panels'),
            WARN(computed=f'the PNG stacks the canvases {exported}; the energetics card (no canvas) is not in it',
                 claimed='all panels', item='PNG export',
                 note=f'read from the export handler: canvases on the page {canv}, card ids {cards}')
            if set(exported) == set(canv) and 'c-energy' in cards else
            expect(False, computed=exported, claimed='all panels', item='PNG export')]


@claim('frontiers.constitution-bits', S_FR, 'README: "a 2D constitution encodes ~21.5" bits (detail of readme.bits)',
       quotes=[(RM, 'a 2D constitution encodes ~21.5')])
def _(ctx):
    space = ctx.data('fr.space710', _space_710)
    n = ctx.data('fr.fibre', lambda: _count_multisets(space))
    paths = math.factorial(5) // 2
    return [WARN(computed=f'log2(50 784 × {paths}) = {math.log2(50784 * paths):.2f}; with the corrected {n:,}: '
                          f'{math.log2(n * paths):.2f}', claimed='~21.5', item='2D constitution',
                 note='the README gives no definition and no computation was found (readme.bits flags the same sentence). The only '
                      'decomposition found that gives 21.5 is '
                      f'identity + assembly path = log2(sets) + log2({paths} Hamiltonian paths of 5 molecules) with the retracted '
                      f'count of 50 784 sets (15.6 bits, replaced in 9d41afb); with {n:,} sets it would be ~20.6')]


# ############################################################################ MARGOLUS PAGES
def _parse_rule(src):
    """The block update of a page's stepM(): partition offset, cell indices and the clockwise assignment."""
    off = re.search(r'const off\s*=\s*t\s*&\s*1', src)
    part = re.search(r'y0\s*=\s*\(by\s*\+\s*off\)\s*%\s*N,\s*x0\s*=\s*\(bx\s*\+\s*off\)\s*%\s*N', src)
    idx = re.search(r'ia\s*=\s*y0\*N\s*\+\s*x0,\s*ib\s*=\s*y0\*N\s*\+\s*x1,\s*ic\s*=\s*y1\*N\s*\+\s*x0,\s*id\s*=\s*y1\*N\s*\+\s*x1', src)
    rot = re.search(r'===\s*1\)\{\s*g\[ia\]\s*=\s*([abcd]);\s*g\[ib\]\s*=\s*([abcd]);\s*g\[ic\]\s*=\s*([abcd]);\s*g\[id\]\s*=\s*([abcd]);', src)
    return bool(off and part and idx), (rot.groups() if rot else None)


def _block_rule(assign):
    """Python stepper built from a parsed assignment (cells a = TL, b = TR, c = BL, d = BR)."""
    def stp(g, t):
        n = g.shape[0]
        off = t & 1
        a = np.roll(g, (-off, -off), axis=(0, 1))
        a4 = a.reshape(n // 2, 2, n // 2, 2)
        cell = {'a': a4[:, 0, :, 0].copy(), 'b': a4[:, 0, :, 1].copy(), 'c': a4[:, 1, :, 0].copy(), 'd': a4[:, 1, :, 1].copy()}
        one = (cell['a'].astype(int) + cell['b'] + cell['c'] + cell['d']) == 1
        for (r, q), src in zip(((0, 0), (0, 1), (1, 0), (1, 1)), assign):
            a4[:, r, :, q] = np.where(one, cell[src], a4[:, r, :, q])
        return np.roll(a4.reshape(n, n), (off, off), axis=(0, 1))
    return stp


def _same_rule(assign, trials=20, size=32, steps=12):
    rng = np.random.default_rng(5)
    stp = _block_rule(assign)
    for _ in range(trials):
        g = (rng.random((size, size)) < 0.3).astype(np.uint8)
        a, b = g.copy(), g.copy()
        for t in range(steps):
            a, b = stp(a, t), step(b, t)
            if not (a == b).all():
                return False
    return True


@claim('margolus.embedded-bytes', S_MG, '3D page: the embedded base64 is binaire.bin; 8192 central bytes, 256×256, MSB first',
       quotes=[(M3, 'Real data from binaire.bin (the 8192 central bytes, 256×256, MSB first).'),
               (RM, 'A three.js point-cloud of the **real** `binaire.bin` evolving as a 2D + t volume')])
def _(ctx):
    raw = _js_b64(ctx, M3)
    src = ctx.src(M3)
    msb = re.search(r'grid\[i\*8 \+ k\] = \(b >> \(7 - k\)\) & 1', src)
    seed = np.unpackbits(np.frombuffer(raw[10:-10], dtype=np.uint8)).reshape(N, N) if raw else None
    return [expect(raw == ctx.message(), computed=f'{len(raw)} bytes, SHA-256 {hashlib.sha256(raw).hexdigest()[:16]}…' if raw else None,
                   claimed='binaire.bin', item='embedded file'),
            expect(len(raw) - 20 == 8192 and bool(msb) and seed is not None and bool((seed == ctx.seed()).all()),
                   computed=f'{len(raw) - 20} bytes between the 10-byte header and footer, unpacked (b >> (7 − k)) & 1',
                   claimed='8192 central bytes, MSB first', item='payload')]


@claim('margolus.rules', S_MG, 'Both margolus pages and asis-proofs.js step the decode\'s clockwise single-rotation rule',
       quotes=[(M3, '625 particles · clockwise single rotation'), (M2, "the decode's single-rotation rule or Critters"),
               (M2, 'Single Rotation — conservative'),
               (RM, "the decode's single-rotation rule or Critters, on random seeds, with selectable grid, density and sampling")])
def _(ctx):
    out = []
    for name in (M3, M2, 'asis-proofs.js'):
        frame, assign = _parse_rule(ctx.src(name))
        ok = frame and assign == ('c', 'a', 'd', 'b') and _same_rule(assign)
        out.append(expect(ok, computed=f'offset t & 1, assignment TL←{assign[0]} TR←{assign[1]} BL←{assign[2]} BR←{assign[3]}' if assign else 'not found',
                          claimed='TL←BL, TR←TL, BL←BR, BR←TR (clockwise, y down)', item=name,
                          note='parsed from stepM() and compared with core.step on 20 random 32×32 fields over 12 steps'))
    pats = [np.array([[(p >> 3) & 1, (p >> 2) & 1], [(p >> 1) & 1, p & 1]], np.uint8) for p in range(16)]
    imgs = [step(b, 0) for b in pats]
    out.append(expect(len({i.tobytes() for i in imgs}) == 16 and all(int(i.sum()) == int(b.sum()) for i, b in zip(imgs, pats)),
                      computed='a permutation of the 16 block states that keeps the count of live cells', claimed='bijective, conservative',
                      item='conservative'))
    return out


@claim('margolus.header-demo', S_MG, '3D page: first step on the (0,0) partition, header states 0690→2841→4488→4488',
       quotes=[(M3, 'The rule is the one the file\'s header demonstrates:'), (M3, 'first step on the (0,0) partition'),
               (M3, '0690→2841→4488→4488')])
def _(ctx):
    st = _header_states(ctx)
    words = [ctx.message()[2 + 2 * s:4 + 2 * s].hex() for s in range(4)]
    chain = [bool((step(st[s], s) == st[s + 1]).all()) for s in range(3)]
    shifted = [bool((step(st[s], s + 1) == st[s + 1]).all()) for s in range(3)]
    return [expect_eq('→'.join(words), '0690→2841→4488→4488', item='words'),
            expect(all(chain) and not all(shifted), computed=f'(0,0) first: {chain}; (1,1) first: {shifted}',
                   claimed='the (0,0) partition first', item='phase', note='clockwise rule on the 4×4 torus')]


@claim('margolus.footer-count', S_MG, '3D page: footer 5·5·5·53 = 6625 iterations',
       quotes=[(M3, 'Iterations: footer 5·5·5·53 = 6625')])
def _(ctx):
    runs = footer_runs(ctx.frame()['footer'])
    return expect(runs[:4] == [5, 5, 5, 53] and int(np.prod(runs[:4])) == STAR and 'TSTAR = 6625' in ctx.src(M3),
                  computed=f'{runs[:4]} → {int(np.prod(runs[:4]))}', claimed='5·5·5·53 = 6625', note="the page's TSTAR is 6625")


@claim('margolus.particles', S_MG, '3D page: 625 particles, conserved, condense into the image at t = 6625',
       quotes=[('index.html', 'The real bit-plane condensing into the image at t=6625.'), (M3, '625 particles · clockwise single rotation · the image emerges at t = 6625'), (M3, 'The amber slice is the image.'),
               (M3, 'binaire.bin → image t=6625'), (M3, '■ IMAGE — t = 6625 ■'),
               (RM, 'the 625 conserved particles condensing into the image at t = 6625')],
       cost='slow')
def _(ctx):
    pop = scan(ctx)['pop']
    pic = ctx.picture()
    return [expect(bool((pop[:STAR + 1] == 625).all()), computed=f'{int(pop[:STAR + 1].min())}..{int(pop[:STAR + 1].max())} live cells over t = 0..6625',
                   claimed='625 conserved', item='particles'),
            expect(len(pic['molecules']) == 5 and len(pic['points']) == 6 and not pic['problems'],
                   computed=f'{len(pic["molecules"])} molecules + {len(pic["points"])} points at t = 6625', claimed='the image', item='image')]


@claim('margolus.critters', S_MG, '2D page: Critters as defined (complement unless 2 alive; 3 alive also turned 180°), pop(t+1) = N² − pop(t)',
       quotes=[(M2, 'Critters — complement each step'), (M2, 'Compensate the inversion (Critters)'), (M2, 'conserved quantity')])
def _(ctx):
    src = ctx.src(M2)
    three = re.search(r'if\(s === 3\)\{\s*g\[ia\] = 1-([abcd]); g\[ib\] = 1-([abcd]); g\[ic\] = 1-([abcd]); g\[id\] = 1-([abcd]);', src)
    other = re.search(r'else\s*\{\s*g\[ia\] = 1-a; g\[ib\] = 1-b; g\[ic\] = 1-c; g\[id\] = 1-d;', src)
    skip2 = re.search(r'if\(s !== 2\)', src)
    cons = re.search(r"\(rule === 'critters'\) \? \(\(tGen & 1\) \? N\*N - p : p\) : p", src)

    def critters(g, t):                     # Toffoli & Margolus: complement unless exactly 2 alive; 3 alive also 180°
        n = g.shape[0]
        off = t & 1
        a4 = np.roll(g, (-off, -off), axis=(0, 1)).reshape(n // 2, 2, n // 2, 2).copy()
        s = a4.sum(axis=(1, 3))
        comp = 1 - a4
        rot = comp[:, ::-1, :, ::-1]
        out = np.where((s == 2)[:, None, :, None], a4, np.where((s == 3)[:, None, :, None], rot, comp))
        return np.roll(out.reshape(n, n), (off, off), axis=(0, 1)).astype(np.uint8)
    rng = np.random.default_rng(3)
    ok_pop = ok_cons = True
    for size in (64, 128):
        g = (rng.random((size, size)) < 0.3).astype(np.uint8)
        c0 = int(g.sum())
        for t in range(40):
            h = critters(g, t)
            ok_pop &= int(h.sum()) == size * size - int(g.sum())
            g = h
            p = int(g.sum())
            ok_cons &= ((size * size - p) if (t + 1) & 1 else p) == c0
    perm = {critters(np.array([[(p >> 3) & 1, (p >> 2) & 1], [(p >> 1) & 1, p & 1]], np.uint8), 0).tobytes() for p in range(16)}
    return [expect(bool(three and other and skip2) and three.groups() == ('d', 'c', 'b', 'a'),
                   computed=f's = 3: TL←¬{three.group(1)}, TR←¬{three.group(2)}, BL←¬{three.group(3)}, BR←¬{three.group(4)}; '
                            f's ∈ {{0,1,4}}: complement; s = 2: unchanged' if three else 'not found',
                   claimed='complement, plus a half turn for 3 alive', item='rule as written'),
            expect(ok_pop, computed=ok_pop, claimed='pop(t+1) = N² − pop(t)', item='population', note='40 steps on random 64² and 128² fields'),
            expect(ok_cons and bool(cons), computed=ok_cons, claimed='conserved quantity', item='conserved quantity',
                   note="the page shows p at even t and N² − p at odd t; constant along the run"),
            expect_eq(len(perm), 16, item='reversible', note='the block map is a permutation of the 16 states')]


@claim('margolus.controls', S_MG, 'README: the controls listed for the two space-time pages exist',
       quotes=[(RM, '**Controls:** Play/Pause, One step, t = 0 reset, → t = 6625 jump; history and speed sliders under Settings; orbit / zoom.'),
               (RM, '**Controls:** Play/Pause, One step, Reset, Settings.')])
def _(ctx):
    def controls(name):
        src = ctx.src(name)
        panel = src[src.find('<aside id="panel"'):src.find('</aside>')]
        btn = dict(re.findall(r'<button id="(\w+)"[^>]*>([^<]*)</button>', src))
        sliders = re.findall(r'<input type="range" id="(\w+)"', panel)
        return btn, sliders, 'wheel' in src and 'pointermove' in src
    b3, s3, orbit3 = controls(M3)
    b2, s2, orbit2 = controls(M2)
    want3 = {'play': 'Play', 'stepBtn': 'One step', 'resetBtn': 't = 0', 'gotoBtn': '→ t = 6625', 'gear': 'Settings'}
    want2 = {'play': 'Pause', 'stepBtn': 'One step', 'resetBtn': 'Reset', 'gear': 'Settings'}
    return [expect(all(b3.get(k) == v for k, v in want3.items()) and {'hist', 'speed'} <= set(s3) and orbit3,
                   computed=f'buttons {b3}; sliders under Settings {s3}; orbit/zoom handlers {orbit3}', claimed='as listed', item=M3),
            expect(all(b2.get(k) == v for k, v in want2.items()) and orbit2, computed=f'buttons {b2}; sliders {s2}',
                   claimed='as listed', item=M2, note='the play button starts as "Pause" (the sandbox runs on load) and toggles')]


@claim('margolus.sandbox-unlinked', S_MG, 'README: the 2D sandbox is not linked from the index hub',
       quotes=[(RM, '*(Not linked from the index hub, but fully functional.)*')])
def _(ctx):
    pages = sorted(p.name for p in ctx.repo.iterdir() if p.suffix == '.html' and p.name != M2)
    linking = [p for p in pages if M2 in ctx.src(p)]
    return [expect(M2 not in ctx.src(IX), computed='no link in index.html' if M2 not in ctx.src(IX) else 'linked',
                   claimed='not linked from the index hub', item='index.html', note=f'pages that link to it: {linking or "none"}'),
            INFO('"fully functional" is about the page running in a browser; not checked here (no JavaScript is executed)',
                 item='fully functional')]
