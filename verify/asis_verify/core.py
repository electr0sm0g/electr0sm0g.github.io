"""asis_verify.core — framework and shared primitives for verify_site.py.

WHAT A CHECK IS
  Every statement the site makes is registered as a *claim*: a Python function that recomputes the
  value from primary data (binaire.bin, the telemetry capture, chemistry) and compares it with what the
  site says, plus the exact words of the site that make the claim ("quotes"). The runner verifies two
  things for every claim:
    1. each quote is still present in the page it comes from (otherwise the claim is stale), and
    2. the recomputed value agrees with the claimed one.
  Nothing executes the site's JavaScript: every value is recomputed here, independently.

WRITING A CLAIM (in a module asis_verify/checks_<domain>.py)

    from .core import claim, expect_eq, expect_close, expect, PASS, FAIL, WARN, SKIP, INFO

    @claim('msg.size', 'Message', 'binaire.bin is 8212 bytes',
           quotes=[('index.html', '8212 bytes'), ('README.md', '8212 bytes')])
    def _(ctx):
        return expect_eq(len(ctx.message()), 8212)

  - id: '<domain>.<short-name>', unique; section: a heading for the report (one per page or topic).
  - quotes: list of (file, snippet). file is relative to the site repository ('index.html',
    'README.md', 'asis-apid.html', 'apid_viz_data.json', ...). The snippet must occur in the file's
    normalised text (ctx.norm(file): tags removed, entities decoded, whitespace collapsed). Choose
    static text: no ${...} template parts. Use ctx.find(file, regex) to locate a quote when unsure.
  - cost: 'fast' (default, < ~2 s), 'slow' (heavy recomputation; skipped by --quick),
    'online' (needs the network; runs only with --online and must use ctx.fetch()).
  - The function returns a Result (helpers below) or a list of Results (one per sub-item); it may
    raise: an exception is reported as ERROR, never as a pass.
  - Results: PASS / FAIL (recomputed value contradicts the site), WARN (agrees only loosely, or the site
    rounds in a way worth noting), SKIP (cannot run here: data or network missing), INFO (provenance:
    not recomputable, the source was located and quoted instead). Always put the recomputed value
    in `computed` and the site's value in `claimed`.

SHARED PRIMITIVES (cached on the context)
  ctx.message() -> bytes of binaire.bin;  ctx.frame() -> dict(header, body, footer, runs, T)
  ctx.seed() -> uint8 (256, 256) generation 0;  ctx.gen(t) -> generation t (cached checkpoints)
  step(g, t, inverse=False) -> next state (numpy, the clockwise single-rotation Margolus rule)
  components8(img) -> list of sorted (x, y) pixel lists (8-connectivity), raster order of discovery
  ctx.picture() -> the drawing read as chemistry (atoms, hydrogens, marks, bonds, molecules,
                   stereocentres, labels under both depth rules, six points ...), see picture()
  ctx.rd() -> the rdkit module tuple (Chem, AllChem) or None;  mol_from_picture(pic, name, depth=None)
  ctx.embedded_json(page, script_id='data') -> parsed <script id=... type="application/json">
  parse_number(text) -> float from site notation ('13 494', '2 × 10⁻¹¹', '−0.5', '1,234')
"""
from __future__ import annotations

import hashlib
import html
import json
import math
import os
import re
import time
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def find_site():
    """The site repository: the folder above verify/ when the checker ships inside the site, else the first ancestor
    (or its mainrepo/ subfolder) that holds index.html and binaire.bin, else the current directory."""
    for a in [HERE.parent.parent] + list(HERE.parents):
        for c in (a, a / 'mainrepo'):
            if (c / 'index.html').exists() and (c / 'binaire.bin').exists():
                return c
    return Path.cwd()


def first_existing(*paths):
    for p in paths:
        if p and Path(p).exists():
            return Path(p)
    return Path(paths[-1]) if paths else None
N = 256
STATUSES = ('PASS', 'FAIL', 'WARN', 'SKIP', 'INFO', 'ERROR')


# ================================================================== results
@dataclass
class Result:
    status: str
    computed: object = None
    claimed: object = None
    note: str = ''
    item: str = ''                      # sub-item label when a claim returns several results

    def to_dict(self):
        def j(v):
            if isinstance(v, (np.integer,)):
                return int(v)
            if isinstance(v, (np.floating,)):
                return float(v)
            if isinstance(v, (set, frozenset, tuple)):
                return [j(x) for x in v]
            if isinstance(v, (list,)):
                return [j(x) for x in v]
            if isinstance(v, dict):
                return {str(k): j(x) for k, x in v.items()}
            return v
        return {'status': self.status, 'item': self.item, 'computed': j(self.computed), 'claimed': j(self.claimed),
                'note': self.note}


def PASS(computed=None, claimed=None, note='', item=''):
    return Result('PASS', computed, claimed, note, item)


def FAIL(computed=None, claimed=None, note='', item=''):
    return Result('FAIL', computed, claimed, note, item)


def WARN(computed=None, claimed=None, note='', item=''):
    return Result('WARN', computed, claimed, note, item)


def SKIP(note='', item=''):
    return Result('SKIP', None, None, note, item)


def INFO(note='', computed=None, claimed=None, item=''):
    return Result('INFO', computed, claimed, note, item)


def expect(cond, computed=None, claimed=None, note='', item=''):
    return Result('PASS' if cond else 'FAIL', computed, claimed, note, item)


def expect_eq(computed, claimed, note='', item=''):
    return expect(computed == claimed, computed, claimed, note, item)


def expect_close(computed, claimed, abs_tol=None, rel_tol=None, note='', item=''):
    """PASS if |computed - claimed| <= abs_tol (or <= rel_tol * |claimed|)."""
    if abs_tol is None and rel_tol is None:
        abs_tol = 0
    ok = False
    if abs_tol is not None and abs(computed - claimed) <= abs_tol:
        ok = True
    if rel_tol is not None and abs(computed - claimed) <= rel_tol * abs(claimed):
        ok = True
    return expect(ok, computed, claimed, note, item)


def decimals_of(text):
    t = text.strip().replace('−', '-')
    m = re.search(r'\.(\d+)', t)
    return len(m.group(1)) if m else 0


def expect_rounds_to(computed, claimed_text, note='', item=''):
    """PASS if the computed value, rounded to the precision the site uses, gives the site's figure.
    claimed_text is the figure as printed ('40.3', '0.0014', '2.1e-11', '5 086.6')."""
    claimed = parse_number(claimed_text)
    if re.search(r'[eE×]', claimed_text):
        mant = re.match(r'\s*[-−]?\d+(?:\.(\d+))?', claimed_text)
        digits = len(mant.group(1)) if mant and mant.group(1) else 0
        if computed == 0:
            return expect(claimed == 0, computed, claimed_text, note, item)
        e = math.floor(math.log10(abs(computed)))
        ok = round(computed / 10 ** e, digits) * 10 ** e
        ok = math.isclose(ok, claimed, rel_tol=1e-9) or math.isclose(computed, claimed, rel_tol=0.5 * 10 ** -digits)
        return expect(ok, computed, claimed_text, note, item)
    d = decimals_of(claimed_text)
    ok = round(computed, d) == round(claimed, d) or abs(computed - claimed) <= 0.5 * 10 ** -d + 1e-12
    return expect(ok, round(computed, d + 2), claimed_text, note, item)


# ================================================================== registry
@dataclass
class Claim:
    id: str
    section: str
    title: str
    quotes: list
    fn: object
    cost: str = 'fast'
    module: str = ''


CLAIMS: list = []


def claim(id, section, title, quotes=(), cost='fast'):
    def deco(fn):
        if any(c.id == id for c in CLAIMS):
            raise ValueError('duplicate claim id ' + id)
        CLAIMS.append(Claim(id, section, title, list(quotes), fn, cost, fn.__module__))
        return fn
    return deco


# ================================================================== numbers in site notation
SUPERSCRIPT = str.maketrans('⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺', '0123456789-+')


def parse_number(text):
    """'13 494' -> 13494; '2 × 10⁻¹¹' -> 2e-11; '−0.5' -> -0.5; '5,087' -> 5087; '1.4–3' -> 1.4 (first)."""
    t = str(text).strip().replace('−', '-').replace(' ', ' ').replace(' ', ' ').replace('\xa0', ' ')
    m = re.match(r'\s*([-+]?\d[\d ,]*(?:\.\d+)?)\s*(?:[×x]\s*10\s*([⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺\-\d]+))?', t)
    if not m:
        m2 = re.match(r'\s*([-+]?\d+(?:\.\d+)?[eE][-+]?\d+)', t)
        if m2:
            return float(m2.group(1))
        raise ValueError('no number in ' + repr(text))
    mant = m.group(1).replace(' ', '')
    if re.fullmatch(r'[-+]?\d{1,3}(,\d{3})+(\.\d+)?', mant):
        mant = mant.replace(',', '')
    else:
        mant = mant.replace(',', '.') if mant.count(',') == 1 and '.' not in mant and not re.search(r',\d{3}$', mant) else mant.replace(',', '')
    v = float(mant)
    if m.group(2):
        v *= 10 ** int(m.group(2).translate(SUPERSCRIPT))
    else:
        m3 = re.match(r'\s*[-+]?\d+(?:\.\d+)?([eE][-+]?\d+)', t)
        if m3:
            v = float(re.match(r'\s*([-+]?\d+(?:\.\d+)?[eE][-+]?\d+)', t).group(1))
    return v


# ================================================================== text of the site
TAG = re.compile(r'<[^<>]{0,600}>')
WS = re.compile(r'\s+')


def normalise(text):
    t = TAG.sub(' ', text)
    t = html.unescape(t)
    t = t.replace(' ', ' ').replace(' ', ' ').replace(' ', ' ')
    return WS.sub(' ', t)


def json_strings(obj, out=None):
    """Every prose-like string value of a parsed JSON document."""
    out = [] if out is None else out
    if isinstance(obj, str):
        if len(obj) >= 25 and ' ' in obj and re.search(r'[A-Za-z]{3}', obj):
            out.append(obj)
    elif isinstance(obj, dict):
        for v in obj.values():
            json_strings(v, out)
    elif isinstance(obj, list):
        for v in obj:
            json_strings(v, out)
    return out


def prose_statements(source, is_html=True, is_json=False):
    """Sentences of visible prose (HTML text outside <script>/<style>, prose-like string literals in
    scripts, prose strings of embedded JSON) that contain a digit. Used to measure how much of the site
    the claims cover."""
    out = []
    if is_json:
        texts = [normalise(x) for x in json_strings(json.loads(source))]
    elif is_html:
        scripts = re.findall(r'<script[^>]*>(.*?)</script>', source, flags=re.S | re.I)
        body = re.sub(r'<script[^>]*>.*?</script>', ' ', source, flags=re.S | re.I)
        body = re.sub(r'<style[^>]*>.*?</style>', ' ', body, flags=re.S | re.I)
        texts = [normalise(body)]
        for s in scripts:
            if s.lstrip().startswith('{') or s.lstrip().startswith('['):
                try:                                        # embedded JSON data: its prose strings
                    texts.extend(normalise(x) for x in json_strings(json.loads(s)))
                except ValueError:
                    pass
                continue
            for lit in re.findall(r'`((?:[^`\\]|\\.)*)`|\'((?:[^\'\\\n]|\\.){25,})\'|"((?:[^"\\\n]|\\.){25,})"', s):
                v = next(x for x in lit if x) if any(lit) else ''
                if len(v) >= 25 and ' ' in v and re.search(r'[A-Za-z]{3}', v):
                    v = re.sub(r'\$\{[^}]*\}', ' … ', v)
                    texts.append(normalise(v))
    else:
        texts = [WS.sub(' ', source)]
    for t in texts:
        for sent in re.split(r'(?<=[.;:!?])\s+(?=[A-Z(“"«])|\s·\s|\n', t):
            sent = sent.strip()
            if len(sent) >= 20 and re.search(r'\d', sent) and len(sent.split()) >= 4:
                out.append(sent)
    return out


# ================================================================== the cellular automaton
def step(g, t, inverse=False):
    """One generation of the clockwise single-rotation Margolus rule on the 256 x 256 torus.
    Generation t uses the block partition offset by t & 1. inverse=True undoes generation t."""
    n = g.shape[0]
    off = t & 1
    a = np.roll(g, (-off, -off), axis=(0, 1)) if off else g
    a4 = a.reshape(n // 2, 2, n // 2, 2)
    tl, tr, bl, br = a4[:, 0, :, 0], a4[:, 0, :, 1], a4[:, 1, :, 0], a4[:, 1, :, 1]
    one = (tl.astype(np.int8) + tr + bl + br) == 1
    out = np.empty_like(a4)
    if inverse:     # top-left -> bottom-left etc. (counter-clockwise)
        out[:, 0, :, 0] = np.where(one, tr, tl)
        out[:, 0, :, 1] = np.where(one, br, tr)
        out[:, 1, :, 0] = np.where(one, tl, bl)
        out[:, 1, :, 1] = np.where(one, bl, br)
    else:           # bottom-left -> top-left -> top-right -> bottom-right (clockwise on screen, y down)
        out[:, 0, :, 0] = np.where(one, bl, tl)
        out[:, 0, :, 1] = np.where(one, tl, tr)
        out[:, 1, :, 0] = np.where(one, br, bl)
        out[:, 1, :, 1] = np.where(one, tr, br)
    out = out.reshape(n, n)
    return np.roll(out, (off, off), axis=(0, 1)) if off else out


def run(g, t0, t1):
    """Generations t0 -> t1 (forward if t1 > t0, backward otherwise)."""
    if t1 >= t0:
        for t in range(t0, t1):
            g = step(g, t)
    else:
        for t in range(t0 - 1, t1 - 1, -1):
            g = step(g, t, inverse=True)
    return g


def components8(img):
    seen, out = np.zeros(img.shape, bool), []
    h, w = img.shape
    for y, x in zip(*np.nonzero(img)):
        if seen[y, x]:
            continue
        seen[y, x] = True
        stack, comp = [(int(x), int(y))], []
        while stack:
            cx, cy = stack.pop()
            comp.append((cx, cy))
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    nx, ny = cx + dx, cy + dy
                    if 0 <= nx < w and 0 <= ny < h and img[ny, nx] and not seen[ny, nx]:
                        seen[ny, nx] = True
                        stack.append((nx, ny))
        out.append(sorted(comp))
    return out


def footer_runs(footer):
    bits = np.unpackbits(np.frombuffer(bytes(footer), dtype=np.uint8)).tolist()
    runs, k = [], 0
    for i in range(1, len(bits) + 1):
        if i == len(bits) or bits[i] != bits[k]:
            runs.append(i - k)
            k = i
    return runs


# ================================================================== the drawing read as chemistry
ELEMENT = {1: 'H', 6: 'C', 7: 'N', 8: 'O'}
VALENCE = {1: 1, 6: 4, 7: 3, 8: 2}
NAMES = {('C4', 'N1', 'O2'): 'Abu', ('C5', 'N1', 'O2'): 'Nva', ('C6', 'N1', 'O2'): 'Nle',
         ('C4', 'N2', 'O2'): 'Dab', ('C5', 'N1', 'O4'): 'mAsp'}


def dash_ends(px):
    """A 3-pixel mark -> (bent?, [(anchor, unit step away from the mark)] for both ends);
    for a bent mark the first end is the apex (single pixel), the second the gap between the base pixels."""
    (x1, y1), (x2, y2), (x3, y3) = px
    if (x2 - x1) * (y3 - y1) - (y2 - y1) * (x3 - x1) == 0:
        d = (x3 - x2, y3 - y2)
        return False, [((x3, y3), d), ((x1, y1), (-d[0], -d[1]))]
    apex = next(p for p in px if all(max(abs(p[0] - q[0]), abs(p[1] - q[1])) == 1 for q in px if q != p))
    b1, b2 = [q for q in px if q != apex]
    mid = ((b1[0] + b2[0]) / 2, (b1[1] + b2[1]) / 2)
    u = (apex[0] - mid[0], apex[1] - mid[1])
    return True, [(apex, u), (mid, (-u[0], -u[1]))]


def picture(img):
    """Read generation 6625 as chemistry. Returns a dict; anomalies go to 'problems' (no assertion)."""
    problems = []
    comps = components8(img)
    census = {}
    for c in comps:
        census[len(c)] = census.get(len(c), 0) + 1
    atoms = [c for c in comps if len(c) >= 6]
    dots = [c[0] for c in comps if len(c) == 1]
    dashes = [c for c in comps if len(c) == 3]
    other = [c for c in comps if len(c) not in (1, 3, 6, 7, 8)]
    if other:
        problems.append(f'{len(other)} components of unexpected size')
    owner = {}
    for i, c in enumerate(atoms):
        for p in c:
            owner[p] = ('a', i)
    for i, p in enumerate(dots):
        owner[p] = ('d', i)

    def target(anchor, stp):
        fx, fy = anchor[0] + 2 * stp[0], anchor[1] + 2 * stp[1]
        cand = sorted((math.hypot(p[0] - fx, p[1] - fy), o) for p, o in owner.items()
                      if abs(p[0] - fx) <= 1 and abs(p[1] - fy) <= 1)
        if not cand:
            cand = sorted((math.hypot(p[0] - fx, p[1] - fy), o) for p, o in owner.items()
                          if o[0] == 'a' and math.hypot(p[0] - fx, p[1] - fy) <= 3.2
                          and (p[0] - anchor[0]) * stp[0] + (p[1] - anchor[1]) * stp[1] > 0)
        if not cand:
            problems.append(f'mark end at {anchor} reaches nothing')
            return None
        if len({o for d, o in cand if d == cand[0][0]}) != 1:
            problems.append(f'ambiguous mark end at {anchor}')
        return cand[0][1]

    Z = [len(c) for c in atoms]
    xy = [(sum(p[0] for p in c) / len(c), sum(p[1] for p in c) / len(c)) for c in atoms]
    marks, heavy_pairs, h_of = [], {}, {}
    for px in dashes:
        bent, ends = dash_ends(px)
        e = [target(a, s) for a, s in ends]
        if None in e:
            continue
        kinds = sorted(k for k, _ in e)
        m = {'pixels': px, 'bent': bent, 'ends': e}
        if bent:
            m['apex'], m['apex_end'], m['base_end'] = ends[0][0], e[0], e[1]
        if kinds == ['a', 'a']:
            key = tuple(sorted((e[0][1], e[1][1])))
            heavy_pairs[key] = heavy_pairs.get(key, 0) + 1
        elif kinds == ['a', 'd']:
            a = next(i for k, i in e if k == 'a')
            d = next(i for k, i in e if k == 'd')
            if d in h_of:
                problems.append('hydrogen dot reached twice')
            h_of[d] = a
        else:
            problems.append('mark joining two dots')
        marks.append(m)
    points = [dots[i] for i in range(len(dots)) if i not in h_of]
    hid = {d: len(atoms) + k for k, d in enumerate(sorted(h_of))}
    Zall = Z + [1] * len(hid)
    pos = xy + [tuple(map(float, dots[d])) for d in sorted(h_of)]
    nbr = {i: [] for i in range(len(Zall))}
    for (a, b), order in heavy_pairs.items():
        nbr[a].append((b, order))
        nbr[b].append((a, order))
    for d, a in h_of.items():
        nbr[a].append((hid[d], 1))
        nbr[hid[d]].append((a, 1))
    valence_ok = all(sum(o for _, o in nbr[i]) == VALENCE.get(Zall[i], -1) for i in nbr)

    mol_of, mols = {}, []
    for i in range(len(atoms)):
        if i in mol_of:
            continue
        stack, members = [i], []
        mol_of[i] = len(mols)
        while stack:
            a = stack.pop()
            members.append(a)
            for b, _ in nbr[a]:
                if b not in mol_of:
                    mol_of[b] = len(mols)
                    stack.append(b)
        mols.append(sorted(members))
    molecules = []
    for k, members in enumerate(mols):
        cnt = {'C': 0, 'H': 0, 'N': 0, 'O': 0}
        for a in members:
            cnt[ELEMENT[Zall[a]]] += 1
        name = NAMES.get(tuple(f'{el}{cnt[el]}' for el in ('C', 'N', 'O')), f'unknown{k}')
        formula = ''.join(el + (str(cnt[el]) if cnt[el] > 1 else '') for el in ('C', 'H', 'N', 'O') if cnt[el])
        molecules.append({'name': name, 'atoms': members, 'formula': formula, 'count': cnt})
    name_of = {i: molecules[mol_of[i]]['name'] for i in mol_of}

    def spheres(centre, first, depth=5):
        out, frontier = [[Zall[first]]], [(first, centre)]
        for _ in range(depth):
            zs, nxt = [], []
            for node, parent in frontier:
                if node is None:
                    continue
                for b, order in nbr[node]:
                    dup = order - 1
                    if b != parent:
                        zs.append(Zall[b])
                        nxt.append((b, node))
                    zs.extend([Zall[b]] * dup)
                    nxt.extend([(None, None)] * dup)
            out.append(sorted(zs, reverse=True))
            frontier = nxt
        return out

    centres = []
    for i in range(len(atoms)):
        if Zall[i] == 6 and len(nbr[i]) == 4:
            keys = [spheres(i, b) for b, _ in nbr[i]]
            if len({json.dumps(k) for k in keys}) == 4:
                order = [b for _, b in sorted(zip(keys, [b for b, _ in nbr[i]]), key=lambda t: t[0], reverse=True)]
                role = 'C2' if any(Zall[b] == 7 for b, _ in nbr[i]) else 'C3'
                centres.append({'atom': i, 'ranked': order, 'mol': name_of[i], 'role': role})

    def atom_id(end):
        return end[1] if end[0] == 'a' else hid[end[1]]

    cset = {c['atom'] for c in centres}
    per_centre = {c: [] for c in cset}
    stray = 0
    for m in marks:
        if not m['bent']:
            continue
        a, b = atom_id(m['apex_end']), atom_id(m['base_end'])
        hit = [x for x in (a, b) if x in cset]
        if len(hit) != 1:
            stray += 1
            continue
        c = hit[0]
        other = b if a == c else a
        el = ELEMENT[Zall[other]]
        per_centre[c].append({'apex_at_centre': a == c, 'substituent': other, 'element': 'CH3' if el == 'C' else el,
                              'apex': m['apex'], 'pixels': m['pixels'], 'mark': marks.index(m)})

    def labels(polarity):
        out = {}
        for c in centres:
            i = c['atom']
            z = {}
            for g in per_centre[i]:
                front = (not g['apex_at_centre']) if polarity == 'K' else g['apex_at_centre']
                z[g['substituent']] = 1.0 if front else -1.0
            p = {b: np.array([pos[b][0] - pos[i][0], -(pos[b][1] - pos[i][1]), 4.0 * z.get(b, 0.0)]) for b in c['ranked']}
            a, b, cc, d = (p[k] for k in c['ranked'])
            vol = float(np.dot(a - d, np.cross(b - d, cc - d)))
            out[i] = 'R' if vol < 0 else 'S'
        return out

    lab = {'K': labels('K'), 'W': labels('W')}
    for c in centres:
        c['label_K'], c['label_W'] = lab['K'][c['atom']], lab['W'][c['atom']]
        c['glyphs'] = per_centre[c['atom']]

    # pixels of each molecule (atoms, its marks, its hydrogens) and the six isolated points
    mol_pixels = {m['name']: [] for m in molecules}
    for i, c in enumerate(atoms):
        mol_pixels[name_of[i]].extend(c)
    for m in marks:
        a = next(i for k, i in m['ends'] if k == 'a')
        m['mol'] = name_of[a]
        mol_pixels[name_of[a]].extend(m['pixels'])
    for d, a in h_of.items():
        mol_pixels[name_of[a]].append(dots[d])
    point_rows = []
    for x, y in sorted(points, key=lambda p: (p[1], p[0])):
        ds = sorted((min(math.hypot(px - x, py - y) for px, py in pts), n) for n, pts in mol_pixels.items())
        point_rows.append({'x': x, 'y': y, 'distances': [(n, d) for d, n in ds], 'gap': '-'.join(sorted((ds[0][1], ds[1][1])))})
    gaps = {}
    for r in point_rows:
        gaps[r['gap']] = gaps.get(r['gap'], 0) + 1
    centroid = {m['name']: (float(np.mean([pos[a][0] for a in m['atoms'] if Zall[a] > 1])),
                            float(np.mean([pos[a][1] for a in m['atoms'] if Zall[a] > 1]))) for m in molecules}
    return {'census': census, 'components': comps, 'atom_pixels': atoms, 'dots': dots, 'dashes': dashes,
            'Z': Z, 'xy': xy, 'marks': marks, 'heavy_pairs': heavy_pairs, 'h_of': h_of, 'hid': hid,
            'Zall': Zall, 'pos': pos, 'nbr': nbr, 'valence_ok': valence_ok, 'molecules': molecules,
            'name_of': name_of, 'centres': centres, 'stray_bent': stray, 'points': point_rows, 'gaps': gaps,
            'mol_pixels': mol_pixels, 'centroid': centroid, 'problems': problems}


def mol_from_picture(pic, name, polarity=None):
    """RDKit molecule (explicit H) built from the drawn graph of one molecule; with polarity 'K' or 'W'
    the stereo is perceived from the drawing lifted by that depth reading. Atom property 'pid' = picture id."""
    from rdkit import Chem
    from rdkit.Geometry import Point3D
    m = next(x for x in pic['molecules'] if x['name'] == name)
    rw, idx = Chem.RWMol(), {}
    for a in m['atoms']:
        at = Chem.Atom(ELEMENT[pic['Zall'][a]])
        at.SetNoImplicit(True)
        at.SetIntProp('pid', a)
        idx[a] = rw.AddAtom(at)
    for a in m['atoms']:
        for b, order in pic['nbr'][a]:
            if a < b:
                rw.AddBond(idx[a], idx[b], Chem.BondType.DOUBLE if order == 2 else Chem.BondType.SINGLE)
    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    if polarity:
        conf = Chem.Conformer(mol.GetNumAtoms())
        depth = {}
        for c in pic['centres']:
            for g in c['glyphs']:
                front = (not g['apex_at_centre']) if polarity == 'K' else g['apex_at_centre']
                depth[g['substituent']] = 4.0 if front else -4.0
        for a in m['atoms']:
            conf.SetAtomPosition(idx[a], Point3D(pic['pos'][a][0], -pic['pos'][a][1], depth.get(a, 0.0)))
        conf.Set3D(True)
        mol.AddConformer(conf)
        Chem.AssignStereochemistryFrom3D(mol)
    return mol


# ================================================================== context
class Ctx:
    def __init__(self, repo=None, raw=None, work=None, online=False, quick=False, live='https://electr0sm0g.github.io/'):
        # defaults: the site this checker sits in; the raw capture and the earlier work next to it, if present
        self.repo = Path(repo or os.environ.get('ASIS_SITE') or find_site())
        self.raw = Path(raw) if raw else first_existing(os.environ.get('ASIS_RAW'), self.repo.parent / 'asis-repo',
                                                        self.repo.parent / 'ASignInSpace')
        self.work = Path(work) if work else first_existing(os.environ.get('ASIS_WORK'), self.repo.parent / 'work')
        self.online, self.quick, self.live = online, quick, live.rstrip('/') + '/'
        self._cache = {}

    # ---- memo
    def data(self, key, fn):
        if key not in self._cache:
            self._cache[key] = fn()
        return self._cache[key]

    # ---- files of the site
    def path(self, name):
        return self.repo / name

    def src(self, name):
        return self.data(('src', name), lambda: self.path(name).read_text(encoding='utf-8'))

    def norm(self, name):
        if name.endswith('.json'):              # decoded JSON text, so quotes match the strings as written
            return self.data(('norm', name), lambda: WS.sub(' ', json.dumps(json.loads(self.src(name)), ensure_ascii=False)))
        if name.endswith('.md') or name.endswith('.txt'):
            return self.data(('norm', name), lambda: WS.sub(' ', self.src(name)))
        return self.data(('norm', name), lambda: normalise(self.src(name)))

    def variants(self, name):
        """Several readings of a file, so a quote is found whether it sits in prose, in markup or in code:
        the normalised text, the raw source with whitespace collapsed, and the source with tags removed
        outside <script> only (tag stripping inside code can swallow text between '<' and '>' operators)."""
        def make():
            src = self.src(name)
            out = [self.norm(name), WS.sub(' ', html.unescape(src))]
            if name.endswith('.html'):
                parts = re.split(r'(<script[^>]*>.*?</script>)', src, flags=re.S | re.I)
                out.append(WS.sub(' ', ''.join(p if p.lower().startswith('<script') else normalise(p) for p in parts)))
            return out
        return self.data(('variants', name), make)

    def has_quote(self, name, snippet):
        try:
            q = WS.sub(' ', snippet)
            return any(q in v for v in self.variants(name))
        except FileNotFoundError:
            return False

    def find(self, name, pattern, flags=0):
        return re.findall(pattern, self.norm(name), flags)

    def embedded_json(self, page, script_id='data'):
        def load():
            m = re.search(r'<script[^>]*id=["\']' + re.escape(script_id) + r'["\'][^>]*>(.*?)</script>', self.src(page), re.S)
            if not m:
                raise KeyError(f'no <script id="{script_id}"> in {page}')
            return json.loads(m.group(1))
        return self.data(('json', page, script_id), load)

    def json_file(self, name):
        return self.data(('jsonfile', name), lambda: json.loads(self.src(name)))

    # ---- the message
    def message(self):
        return self.data('message', lambda: self.path('binaire.bin').read_bytes())

    def frame(self):
        def f():
            raw = self.message()
            runs = footer_runs(raw[-10:])
            T = runs[0] * runs[1] * runs[2] * runs[3] if len(runs) >= 4 else None
            return {'header': raw[:10], 'body': raw[10:-10], 'footer': raw[-10:], 'runs': runs, 'T': T}
        return self.data('frame', f)

    def seed(self):
        return self.data('seed', lambda: np.unpackbits(np.frombuffer(self.message()[10:8202], dtype=np.uint8)).reshape(N, N).astype(np.uint8))

    def gen(self, t):
        """Generation t >= 0, from the nearest cached checkpoint (every 500 generations)."""
        cp = self.data('checkpoints', dict)
        if t in cp:
            return cp[t]
        base = max([k for k in cp if k <= t], default=0)
        g = cp.get(base, self.seed())
        for s in range(base, t):
            g = step(g, s)
            if (s + 1) % 500 == 0:
                cp[s + 1] = g
        cp[t] = g
        return g

    def decoded(self):
        return self.gen(self.frame()['T'])

    def picture(self):
        return self.data('picture', lambda: picture(self.decoded()))

    def rd(self):
        def load():
            try:
                from rdkit import Chem
                from rdkit.Chem import AllChem
                return Chem, AllChem
            except ImportError:
                return None
        return self.data('rdkit', load)

    # ---- network (only with --online)
    def fetch(self, url, timeout=30, binary=False):
        if not self.online:
            raise RuntimeError('network access needs --online')

        def get():
            req = urllib.request.Request(url, headers={'User-Agent': 'asis-verify/1.0 (site claim checker)',
                                                       'Cache-Control': 'no-cache'})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        b = self.data(('fetch', url), get)
        return b if binary else b.decode('utf-8', 'replace')


# ================================================================== shared heavy computations
# Several pages quote the same scans; these helpers compute them once per run (cached on ctx).
def label8(img):
    """(labels, n, sizes) of the 8-connected components (scipy if present, else components8)."""
    try:
        from scipy import ndimage
        lab, n = ndimage.label(img, structure=np.ones((3, 3), int))
        return lab, n, np.bincount(lab.ravel())[1:]
    except ImportError:
        comps = components8(img)
        lab = np.zeros(img.shape, np.int32)
        for i, c in enumerate(comps, 1):
            for x, y in c:
                lab[y, x] = i
        return lab, len(comps), np.array([len(c) for c in comps])


def scan(ctx, T=20000):
    """Generations 0..T of the message: zlib-9 and gzip-9 sizes of the field packed MSB-first and LSB-first,
    component count, number of distinct component sizes, heavy mass (pixels in components of 6 to 8 px),
    population. Cached: ctx.data(('scan', T))."""
    import gzip
    import zlib

    def compute():
        cols = {k: np.zeros(T + 1, np.int32) for k in ('zlib9', 'gzip9', 'zlib9_lsb', 'ncomp', 'nsizes', 'mass68', 'mass6p', 'pop')}
        g = ctx.seed()
        for t in range(T + 1):
            if t:
                g = step(g, t - 1)
            pk = np.packbits(g).tobytes()
            cols['zlib9'][t] = len(zlib.compress(pk, 9))
            cols['gzip9'][t] = len(gzip.compress(pk, 9, mtime=0))
            cols['zlib9_lsb'][t] = len(zlib.compress(np.packbits(g, bitorder='little').tobytes(), 9))
            _, n, sz = label8(g)
            cols['ncomp'][t] = n
            cols['nsizes'][t] = len(np.unique(sz))
            cols['mass68'][t] = int(sz[(sz >= 6) & (sz <= 8)].sum())
            cols['mass6p'][t] = int(sz[sz >= 6].sum())
            cols['pop'][t] = int(g.sum())
        return cols
    return ctx.data(('scan', T), compute)


def heavy_blobs(img):
    """Pixel sets of the components of 6 to 8 px, and their count per size."""
    lab, n, sz = label8(img)
    blobs = set()
    try:
        from scipy import ndimage
        for i, sl in enumerate(ndimage.find_objects(lab), 1):
            if sl is not None and 6 <= sz[i - 1] <= 8:
                blobs.add(tuple(map(tuple, np.argwhere(lab[sl] == i) + [sl[0].start, sl[1].start])))
    except ImportError:
        for i in range(1, n + 1):
            if 6 <= sz[i - 1] <= 8:
                blobs.add(tuple(map(tuple, np.argwhere(lab == i))))
    return blobs, {s: int((sz == s).sum()) for s in (6, 7, 8)}


def _noise_level(args):
    seed, flips, trials, rng_seed, depth = args
    target = seed.copy()
    for t in range(6625):
        target = step(target, t)
    H, true = heavy_blobs(target)
    if depth == 6625:
        start = seed
    else:                                    # the same image re-encoded at a shallower depth
        start = target.copy()
        for t in range(depth - 1, -1, -1):
            start = step(start, t, inverse=True)
    rng = np.random.default_rng(rng_seed)
    exact, comp = [], []
    for k in range(trials):
        g = start.copy().reshape(-1)
        if flips:
            g[rng.choice(N * N, flips, replace=False)] ^= 1
        g = g.reshape(N, N)
        for t in range(depth):
            g = step(g, t)
        b, cnt = heavy_blobs(g)
        exact.append(len(H & b) / 42)
        comp.append(sum(min(cnt[s], true[s]) for s in (6, 7, 8)) / 42)
    return depth, flips, {'exact_mean': float(np.mean(exact)), 'exact_sd': float(np.std(exact)),
                          'composition_mean': float(np.mean(comp)), 'composition_sd': float(np.std(comp))}


def noise(ctx, levels=(0, 1, 2, 3, 4, 6, 8), trials=40, depths=(6625, 100), workers=4):
    """k random bit flips in the transmitted field (depth 6625) or in the image re-encoded at depth 100,
    then forward again; recovery of the 42 heavy atoms (exact blobs, and composition by size).
    Cached: ctx.data(('noise', levels, trials, depths))."""
    def compute():
        from multiprocessing import Pool
        jobs = [(ctx.seed(), f, trials, 1000 + f + (0 if d == 6625 else 500), d) for d in depths for f in levels]
        with Pool(min(workers, len(jobs))) as pool:
            rows = pool.map(_noise_level, jobs)
        out = {}
        for d, f, r in rows:
            out.setdefault(d, {})[f] = r
        return out
    return ctx.data(('noise', tuple(levels), trials, tuple(depths)), compute)
