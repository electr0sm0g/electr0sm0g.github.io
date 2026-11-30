"""Claims of asis-designer.html (the message design studio) and asis-zero-water.html (the zero-water
staircase), and of the README paragraphs about these two pages.

The designer's encoder and decoder are ported to Python from the page source: the rule tables (read from
the page's EXTRA_RULES data, the two built-in tables rebuilt from their definitions), the 4×4 header demo,
the run-length footer and its reader, the blind compression clock, complete mode, the ZIP and GIF writers
and the APID-stream importer. The port is checked against binaire.bin and, wherever possible, against first
principles (a rule is reversible when its block map is a bijection, a footer is read as the product of its
run lengths, a glider is a pattern that comes back translated, a condensation is checked on real RDKit
molecules). Nothing executes the page's JavaScript.

Gzip sizes come from the system zlib at the browser's default level (6) with the gzip wrapper; the browser's
own deflate (CompressionStream) may differ by a few bytes, so clock verdicts are also recomputed at levels 1
and 9 and with both bit orders, and only verdicts that hold under every setting are used as evidence."""
from __future__ import annotations

import functools
import hashlib
import io
import itertools
import json
import math
import re
import struct
import subprocess
import zlib
from bisect import bisect_left

import numpy as np

from .core import (FAIL, INFO, PASS, SKIP, WARN, claim, components8, expect, expect_eq, footer_runs, step)

SD = 'Designer page'
SZ = 'Zero-water page'
P = 'asis-designer.html'
Z = 'asis-zero-water.html'
R = 'README.md'

TL, TR, BL, BR = 0, 1, 2, 3                    # bit positions of the four cells of a block (a, b, c, d)
CORNER = {TL: 'TL', TR: 'TR', BL: 'BL', BR: 'BR'}
CLOCK_SETTINGS = [(lvl, msb) for lvl in (1, 6, 9) for msb in (False, True)]


# ====================================================================== the page's rules
def _bits4(s):
    return [(s >> i) & 1 for i in range(4)]


def _pack4(a, b, c, d):
    return a | (b << 1) | (c << 2) | (d << 3)


def _invert(t):
    inv = [0] * 16
    for s in range(16):
        inv[t[s]] = s
    return inv


def _pop(s):
    return bin(s).count('1')


def _table_cw():                               # tableCW(): a lone particle turns one step clockwise
    t = list(range(16))
    for s in range(16):
        a, b, c, d = _bits4(s)
        if a + b + c + d == 1:
            t[s] = _pack4(c, a, d, b)
    return t


def _table_critters():                         # tableCritters()
    t = [0] * 16
    for s in range(16):
        a, b, c, d = _bits4(s)
        p = a + b + c + d
        if p == 2:
            t[s] = s
        elif p == 3:
            t[s] = _pack4(1 - d, 1 - c, 1 - b, 1 - a)
        else:
            t[s] = _pack4(1 - a, 1 - b, 1 - c, 1 - d)
    return t


EXTRA_RE = re.compile(r"\{key:'([^']+)',name:'([^']*)',desc:'((?:[^'\\]|\\.)*)',cat:'([^']+)',conserve:(true|false),"
                      r"(?:seed:(0x[0-9a-fA-F]+),)?fwd:\[([\d,\s]+)\]\}")


def rules(ctx):
    """The 17 rules of the page: 3 built in (single rotation both ways, Critters) + the EXTRA_RULES data."""
    def build():
        src = ctx.src(P)
        cw, crit = _table_cw(), _table_critters()
        out = {'single-cw': dict(name='Single-rotation ↻', cat='rotation', conserve=True, seed=None, fwd=cw),
               'single-ccw': dict(name='Single-rotation ↺', cat='rotation', conserve=True, seed=None, fwd=_invert(cw)),
               'critters': dict(name='Critters', cat='reversible-life', conserve=False, seed=None, fwd=crit)}
        block = src[src.index('const EXTRA_RULES=['):src.index('for(const r of EXTRA_RULES)')]
        for key, name, desc, cat, cons, seed, fwd in EXTRA_RE.findall(block):
            out[key] = dict(name=name, desc=desc, cat=cat, conserve=cons == 'true', seed=int(seed, 16) if seed else None,
                            fwd=[int(x) for x in fwd.split(',')])
        if len(out) != 17:
            raise ValueError(f'read {len(out)} rules from the page, expected 17')
        for r in out.values():
            r['inv'] = _invert(r['fwd'])
        cats = re.search(r"const RULE_CATS=\[(.*?)\];", src).group(1)
        out['_offered_cats'] = re.findall(r"\['([^']+)','[^']+'\]", cats)
        return out
    return ctx.data('dz.rules', build)


def rule_keys(ctx):
    return [k for k in rules(ctx) if not k.startswith('_')]


def page_before_fix(ctx):
    """The designer as it was before the commit that introduced the legacy tables: (commit, its date, old source),
    read from the site's git history; None when git or the history is unavailable."""
    def read():
        try:
            run = lambda *a: subprocess.run(['git', '-C', str(ctx.repo), *a], capture_output=True, text=True, timeout=30)
            commits = run('log', '--reverse', '--format=%h', "-Skey:'hpp-old'", '--', P).stdout.split()
            if not commits:
                return None
            c = commits[0]
            date = run('show', '-s', '--format=%ad', '--date=format:%Y-%m-%d %H:%M', c).stdout.strip()
            old = run('show', f'{c}^:{P}').stdout
            return (c, date, old) if old else None
        except Exception:
            return None
    return ctx.data('dz.oldpage', read)


def tstep(g, off, table):
    """step(g, off, table, n) of the page, on (..., n, n) arrays: block (y0, x0) = (by + off, bx + off) mod n,
    state = TL | TR << 1 | BL << 2 | BR << 3, replaced by table[state]."""
    tab = np.asarray(table, dtype=np.uint8)
    a = np.roll(g, (-off, -off), axis=(-2, -1)) if off else g
    n = g.shape[-1]
    a4 = a.reshape(a.shape[:-2] + (n // 2, 2, n // 2, 2))
    s = a4[..., :, 0, :, 0] | (a4[..., :, 0, :, 1] << 1) | (a4[..., :, 1, :, 0] << 2) | (a4[..., :, 1, :, 1] << 3)
    v = tab[s]
    out = np.empty_like(a4)
    out[..., :, 0, :, 0] = v & 1
    out[..., :, 0, :, 1] = (v >> 1) & 1
    out[..., :, 1, :, 0] = (v >> 2) & 1
    out[..., :, 1, :, 1] = (v >> 3) & 1
    out = out.reshape(g.shape)
    return np.roll(out, (off, off), axis=(-2, -1)) if off else out


def step_loop(g, off, table):
    """Second, independent port of step(): the page's two nested loops over blocks, written out cell by cell."""
    n = g.shape[0]
    out = np.zeros_like(g)
    for by in range(0, n, 2):
        y0 = (by + off) % n
        y1 = (y0 + 1) % n
        for bx in range(0, n, 2):
            x0 = (bx + off) % n
            x1 = (x0 + 1) % n
            v = table[int(g[y0, x0]) | int(g[y0, x1]) << 1 | int(g[y1, x0]) << 2 | int(g[y1, x1]) << 3]
            out[y0, x0], out[y0, x1], out[y1, x0], out[y1, x1] = v & 1, (v >> 1) & 1, (v >> 2) & 1, (v >> 3) & 1
    return out


def forward(g, D, table, start=0):            # forward(): generation k uses the partition offset k & 1
    for k in range(start, start + D):
        g = tstep(g, k & 1, table)
    return g


def encode_backward(target, D, inv):           # encodeBackward(): k = D-1 ... 0 with the inverse table
    g = target
    for k in range(D - 1, -1, -1):
        g = tstep(g, k & 1, inv)
    return g


def pack_msb(g):
    return np.packbits(g.reshape(-1).astype(np.uint8)).tobytes()


def unpack_msb(b, n):
    return np.unpackbits(np.frombuffer(bytes(b), dtype=np.uint8))[:n * n].reshape(n, n).astype(np.uint8)


def gz(g, level=6, msb=False):
    """Length of the gzip stream of the packed field (the page's pack() is LSB-first)."""
    return len(zlib.compress(np.packbits(g.reshape(-1).astype(np.uint8), bitorder='big' if msb else 'little').tobytes(), level, 31))


# ====================================================================== header
def _word(g):
    return int(''.join(str(int(v)) for v in g.reshape(-1)), 2)


def demo_words(table, seed, stepper=None):
    """ruleDemoWords(): the 4×4 seed (MSB = top-left, row-major) and the next three states."""
    stepper = stepper or tstep
    g = np.array([(seed >> (15 - i)) & 1 for i in range(16)], dtype=np.uint8).reshape(4, 4)
    words = [_word(g)]
    for k in range(3):
        g = stepper(g, k & 1, table)
        words.append(_word(g))
    return words


def make_header(ctx, rk):
    r = rules(ctx)[rk]
    w = demo_words(r['fwd'], r['seed'] or 0x0690)
    return bytes([0xff, 0xff] + [b for x in w for b in ((x >> 8) & 0xff, x & 0xff)])


def identify(ctx, b):
    """All rules whose header matches (the page's identifyRule() returns the first)."""
    b = bytes(b)
    return [rk for rk in rule_keys(ctx) if b[:2] == b'\xff\xff' and make_header(ctx, rk) == b[:10]]


def head_on_pairs(table, seed):
    """Blocks in state 6 or 9 (a head-on diagonal pair) met during the three steps of the header demo."""
    g = np.array([(seed >> (15 - i)) & 1 for i in range(16)], dtype=np.uint8).reshape(4, 4)
    n = 0
    for k in range(3):
        off = k & 1
        a = np.roll(g, (-off, -off), axis=(0, 1)).reshape(2, 2, 2, 2)
        s = a[:, 0, :, 0] | (a[:, 0, :, 1] << 1) | (a[:, 1, :, 0] << 2) | (a[:, 1, :, 1] << 3)
        n += int(np.isin(s, (6, 9)).sum())
        g = tstep(g, off, table)
    return n


# ====================================================================== footer
@functools.lru_cache(maxsize=None)
def _small_divisors(m):
    """Divisors f of m with 2 <= f and f*f <= m, increasing: the values of f the page's loop acts on."""
    n, pf, p = m, {}, 2
    while p * p <= n:
        while n % p == 0:
            pf[p] = pf.get(p, 0) + 1
            n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        pf[n] = pf.get(n, 0) + 1
    divs = [1]
    for q, e in pf.items():
        divs = [d * q ** k for d in divs for k in range(e + 1)]
    return tuple(sorted(d for d in divs if d >= 2 and d * d <= m))


@functools.lru_cache(maxsize=None)
def factorize(D):
    """factorize(): up to 4 factors with the smallest sum, ties kept in the page's search order (depth first,
    children before the node's own split, f increasing); when those sum past 68 but the prime factors fit, the
    prime factors (the page's fallback since the claim checks of 30 November 2026)."""
    best = list(factorize4(D))
    if sum(best) > 68:
        pf = prime_factors(D)
        if sum(pf) <= 68:
            best = pf
    return tuple(best)


@functools.lru_cache(maxsize=None)
def factorize4(D):
    """The four-factor search alone (the page's factorize() before the fallback)."""
    best = [D]

    def rec(m, parts):
        nonlocal best
        if len(parts) >= 3:
            p = parts + [m]
            if sum(p) < sum(best) or len(best) == 1:
                best = p
            return
        for f in _small_divisors(m):
            rec(m // f, parts + [f])
        p = parts + [m]
        if len(best) == 1 or sum(p) < sum(best):
            best = p
    rec(D, [])
    return tuple(best)


def footer_safe(D):
    return sum(factorize(D)) <= 68


def _bits_to_bytes(b):
    out = bytearray(len(b) // 8)
    for i, x in enumerate(b):
        if x:
            out[i >> 3] |= 1 << (7 - (i & 7))
    return bytes(out)


def footer_from_runs(runs):
    """68-bit run region (ones first) + 12 ones, as makeFooter() lays it out."""
    b, bit = [], 1
    for ln in runs:
        b += [bit] * ln
        bit ^= 1
    if len(b) != 68:
        raise ValueError('runs must fill 68 bits')
    return _bits_to_bytes(b + [1] * 12)


@functools.lru_cache(maxsize=None)
def make_footer(D):
    f = list(factorize(D))
    s = sum(f)
    if s > 68:
        raise ValueError(f'depth {D} is not footer-encodable (factor-sum {s})')
    return footer_from_runs(f + [1] * (68 - s))


@functools.lru_cache(maxsize=None)
def legacy_footer(D):
    """legacyFooterHex(): factor runs, then zero padding to 68 bits, then ones to 80."""
    b, bit = [], 1
    for ln in factorize(D):
        b += [bit] * ln
        bit ^= 1
    while len(b) < 68:
        b.append(0)
    while len(b) < 80:
        b.append(1)
    return _bits_to_bytes(b[:80])


def decode_footer(footer):
    """decodeFooter(): depth = product of the run lengths of bits 0..67; canonical if makeFooter(depth) gives it back;
    for older files, the depths the previous encoder could have written (candidates, tryOrder)."""
    footer = bytes(footer)
    bits = [(footer[i >> 3] >> (7 - (i & 7))) & 1 for i in range(80)]
    if any(bits[i] != 1 for i in range(68, 80)):
        return {'ok': False, 'reason': 'footer end marker missing'}
    if bits[0] != 1:
        return {'ok': False, 'reason': 'footer must open with a ones run'}
    runs, cur, ln = [], bits[0], 0
    for i in range(68):
        if bits[i] == cur:
            ln += 1
        else:
            runs.append(ln)
            cur, ln = bits[i], 1
    runs.append(ln)
    depth = math.prod(runs)
    try:
        canonical = make_footer(depth) == footer
    except ValueError:
        canonical = False
    legacy, prefix, last = [], math.prod(runs[:-1]), runs[-1]
    if len(runs) % 2 == 0:
        for f in range(1, last + 1):
            d = prefix * f
            if d >= 2 and legacy_footer(d) == footer:
                legacy.append(d)
    elif legacy_footer(depth) == footer:
        legacy.append(depth)
    allc = sorted(set([depth] + legacy))
    return {'ok': True, 'depth': depth, 'canonical': canonical, 'candidates': [depth] if canonical else allc,
            'tryOrder': [depth] + [d for d in allc if d != depth][::-1], 'runs': runs}


def read_runs_product(footer):
    """Independent reading of the format: product of the lengths of the alternating runs in the first 68 bits."""
    bits = np.unpackbits(np.frombuffer(bytes(footer), dtype=np.uint8))
    return math.prod(len(list(g)) for _, g in itertools.groupby(bits[:68].tolist())), bool(bits[68:].all())


def sopfr(n):
    s, p = 0, 2
    while p * p <= n:
        while n % p == 0:
            s += p
            n //= p
        p += 1
    return s + (n if n > 1 else 0)


def prime_factors(n):
    out, p = [], 2
    while p * p <= n:
        while n % p == 0:
            out.append(p)
            n //= p
        p += 1
    return out + ([n] if n > 1 else [])


# ====================================================================== presets and the blind clock
def jsround(x):
    return math.floor(x + 0.5)


def kit_spec(ctx):
    """The disc centres/radii and the six points of the 'kit (ASIS layout)' preset, read from the page."""
    def read():
        src = ctx.src(P)
        line = src[src.index("'kit (ASIS layout)'"):]
        C = json.loads(re.search(r'const C=(\[\[.*?\]\]);', line).group(1))
        pts = json.loads(re.search(r'(\[\[[\d,\[\]]+\]\])\.forEach\(\(\[y,x\]\)', line).group(1))
        return C, pts
    return ctx.data('dz.kitspec', read)


def kit_preset(ctx, N):
    C, pts = kit_spec(ctx)
    g = np.zeros((N, N), np.uint8)
    for y, x, r in C:
        cy, cx, rr = jsround(y * N / 256), jsround(x * N / 256), max(2, jsround(r * N / 256 * 2))
        for dy in range(-rr, rr + 1):
            for dx in range(-rr, rr + 1):
                if dx * dx + dy * dy <= rr * rr and 0 <= cy + dy < N and 0 <= cx + dx < N:
                    g[cy + dy, cx + dx] = 1
    for y, x in pts:
        yy, xx = jsround(y * N / 256), jsround(x * N / 256)
        if yy < N and xx < N:
            g[yy, xx] = 1
    return g


def clock_stride(D, N):
    T = min(2 * D, max(D + 80, math.ceil(D * 1.5))) + 1
    return (max(2, math.ceil(T / 150)) if N * N >= (1 << 18) else max(1, math.ceil(T / 300))), T


def blind_clock(body, D, table, settings=(((6, False)),)):
    """The page's CPU blind clock and blind reading, for several gzip settings over one trajectory.
    Returns {setting: (verdict, lows)} with verdict 'exact' (the page's ✓), 'near' (≈) or 'miss' (✗)."""
    N = body.shape[0]
    stride, T = clock_stride(D, N)
    X, Y = [], {s: [] for s in settings}
    A = body.copy()
    for k in range(T):
        if k % stride == 0 or abs(k - D) <= max(12, 2 * stride):
            X.append(k)
            for s in settings:
                Y[s].append(gz(A, *s))
        A = tstep(A, k & 1, table)
    out = {}
    for s in settings:
        y = Y[s]
        kc, yc = -1, math.inf
        for k, v in zip(X, y):
            if k % stride == 0 and v < yc:
                yc, kc = v, k
        yb = min(v for k, v in zip(X, y) if abs(k - kc) <= stride)
        lows = [k for k, v in zip(X, y) if abs(k - kc) <= stride and v == yb]
        coarse = sorted(v for k, v in zip(X, y) if k % stride == 0)
        dip = yb < 0.97 * coarse[len(coarse) >> 1]
        unique = len(lows) == 1 and lows[0] == D and dip
        near = (not unique) and dip and all(abs(k - D) <= max(2, D / 20) for k in lows)
        out[s] = ('exact' if unique else 'near' if near else 'miss', lows)
    return out


def setting_name(s):
    return f'gzip-{s[0]} {"MSB" if s[1] else "LSB"}'


# ====================================================================== claims: the file and the frame
@claim('designer.layout', SD, 'Re-encoding the decoded image (single rotation, depth 6625, 256 grid) gives back binaire.bin byte for byte',
       quotes=[(P, 'same layout as binaire.bin'),
               (P, 'body · generation 0 (transmitted)'),
               (P, 'framed file — header · body · footer'),
               (P, "format:{layout:'header(10 B) + body(N*N/8 B) + footer(10 B)',dtype:'uint8',bit_order:'MSB-first, row-major'"),
               (P, "same_as:'A Sign in Space binaire.bin'"),
               (P, 'ASIS-format transmittable file — exactly the binaire.bin layout: 10-byte header + MSB-first body bit-plane')])
def _(ctx):
    rr = rules(ctx)['single-cw']
    raw = ctx.message()
    body = encode_backward(ctx.decoded(), 6625, rr['inv'])
    hdr, ftr, b = make_header(ctx, 'single-cw'), make_footer(6625), pack_msb(body)
    f = hdr + b + ftr
    return [expect_eq(len(f), len(raw), item='file length (10 + 8192 + 10 bytes)'),
            expect_eq(hdr.hex(' '), raw[:10].hex(' '), item='header written for the rule'),
            expect_eq(ftr.hex(' '), raw[-10:].hex(' '), item='footer written for depth 6625'),
            expect(b == raw[10:-10], hashlib.sha256(b).hexdigest()[:16], hashlib.sha256(raw[10:-10]).hexdigest()[:16],
                   'generation 0 packed MSB-first, row-major', item='body (SHA-256 prefix)'),
            expect(f == raw, hashlib.sha256(f).hexdigest()[:16], hashlib.sha256(raw).hexdigest()[:16], item='whole file = binaire.bin')]


@claim('designer.import', SD, 'Loading binaire.bin: the header names one rule (single rotation ↻), the body gives a 256 grid, the footer 6625 (exact); replaying gives the image',
       quotes=[(P, 'it identifies the rule from the header, the depth from the footer, the grid from the body, then replays the condensation.'),
               (P, 'set 6625 (real ASIS)'),
               (P, "'single-cw':{name:'Single-rotation ↻',desc:'The A Sign in Space rule:")])
def _(ctx):
    raw = ctx.message()
    rr = rules(ctx)
    found = identify(ctx, raw)
    bits = (len(raw) - 20) * 8
    n = round(math.sqrt(bits))
    grid = n if n * n == bits and n & (n - 1) == 0 else None
    fd = decode_footer(raw[-10:])
    out = [expect_eq(found, ['single-cw'], 'rules whose header demo equals bytes 0–9', item='rule from the header'),
           expect_eq(grid, 256, f'{bits} body bits', item='grid from the body length'),
           expect(fd['ok'] and fd['depth'] == 6625 and fd['canonical'] and fd['candidates'] == [6625],
                  {'depth': fd['depth'], 'canonical': fd['canonical'], 'candidates': fd['candidates']}, 6625,
                  'footer runs ' + str(fd['runs']), item='depth from the footer, exact')]
    replay = forward(unpack_msb(raw[10:-10], 256), fd['depth'], rr[found[0]]['fwd']) if found else None
    out.append(expect(replay is not None and np.array_equal(replay, ctx.decoded()),
                      'identical' if replay is not None and np.array_equal(replay, ctx.decoded()) else 'different',
                      'the decoded image', 'table-driven port vs the reference step of core.py', item='replay 6625 generations'))
    return out


@claim('designer.footer-6625', SD, 'The footer of depth 6625 = 5·5·5·53 is f8 3e 00 00 00 00 00 00 0f ff: 68 bits of runs, then 12 ones',
       quotes=[(P, '5·5·5·53 = 6625 gives f8 3e 00 00 00 00 00 00 0f ff'),
               (P, 'alternating 1/0 runs fill the first 68 bits exactly, the depth is the'),
               (P, 'product of their lengths, and 12 ones close the footer')])
def _(ctx):
    raw = ctx.message()
    runs = footer_runs(raw[-10:])
    return [expect_eq(list(factorize(6625)), [5, 5, 5, 53], item='factors chosen by the page'),
            expect_eq(make_footer(6625).hex(' '), 'f8 3e 00 00 00 00 00 00 0f ff', item='footer written for 6625'),
            expect_eq(raw[-10:].hex(' '), 'f8 3e 00 00 00 00 00 00 0f ff', item='footer of binaire.bin'),
            expect(runs == [5, 5, 5, 53, 12] and sum(runs[:4]) == 68 and math.prod(runs[:4]) == 6625, runs,
                   [5, 5, 5, 53, 12], 'run lengths of binaire.bin read by core.footer_runs: 68 bits of runs, product 6625, 12 ones',
                   item='binaire.bin read from first principles')]


def encodable(ctx):
    return ctx.data('dz.encodable', lambda: [D for D in range(2, 10001) if footer_safe(D)])


@claim('designer.footer-exact', SD, 'Every footer the page writes reads back as exactly one depth: 2 387 depths from 2 to 10 000, all distinct',
       quotes=[(P, 'every footer reads back as exactly one depth'),
               (P, 'After the factor runs, runs of length 1 (factor 1) fill the region, so no padding can merge with a factor run:'),
               (R, 'The footer gives the depth exactly (product of its run lengths)')])
def _(ctx):
    E = encodable(ctx)
    wrong, not_canon, indep = [], [], []
    feet = set()
    for D in E:
        f = make_footer(D)
        feet.add(f)
        r = decode_footer(f)
        if r['depth'] != D:
            wrong.append(D)
        if not r['canonical'] or r['candidates'] != [D]:
            not_canon.append(D)
        p, marker = read_runs_product(f)
        if p != D or not marker:
            indep.append(D)
    ui = sum(1 for D in E if D >= 20)
    return [expect_eq(len(E), 2387, note='2 379 with four factors at most, plus 8 written with their prime factors', item='encodable depths 2–10 000'),
            expect(not wrong and not not_canon, f'{len(E) - len(wrong)} of {len(E)} read back exactly, single candidate',
                   'each depth read back exactly', f'encodable depths 2–10 000: {len(E)} ({ui} in the slider range 20–10 000)',
                   item='page reader (decodeFooter port)'),
            expect(not indep, f'{len(E) - len(indep)} of {len(E)}', 'all', 'independent reading: product of the run lengths of bits 0–67, bits 68–79 all ones',
                   item='first-principles reading'),
            expect_eq(len(feet), len(E), item='distinct footers'),
            expect(footer_safe(120) and footer_safe(6625), {'120': list(factorize(120)), '6625': list(factorize(6625))}, 'both encodable',
                   item='default depth 120 and 6625')]


@claim('designer.footer-legacy', SD, 'The footer used before 30 November 2026 gave 1000 and 6625 the same bytes; old files keep their depth among the candidates',
       quotes=[(P, 'several depths shared one footer (1000 and 6625, for instance)'),
               (P, 'Kept to read old files.'),
               (P, 'For footers of older files, the depths the')])
def _(ctx):
    E = encodable(ctx)
    lost, misread = [], 0
    for D in E:
        r = decode_footer(legacy_footer(D))
        if not r['ok'] or D not in r['tryOrder']:
            lost.append(D)
        elif r['depth'] != D:
            misread += 1
    asis = ctx.message()[-10:]
    out = []
    old = page_before_fix(ctx)
    if old:
        c, date, src_old = old
        fn = lambda s, name: re.sub(r'\s+', '', s[s.index('function ' + name):s.index('\n}', s.index('function ' + name))])
        core = lambda src: (lambda t: t[t.index('letbest=[D];'):t.index('rec(D,[]);')])(fn(src, 'factorize'))
        same_fact = core(src_old) == core(ctx.src(P)) and all(factorize(D) == factorize4(D) for D in E if sum(factorize4(D)) <= 68)
        mf = src_old[src_old.index('function makeFooter'):]
        pad = 'for(const len of f){ for(let i=0;i<len;i++)b.push(bit); bit^=1; }' in mf and 'while(b.length<80-12) b.push(0);' in mf[:600]
        out.append(expect(same_fact and pad, f'makeFooter before {c} ({date}): same factorize, factor runs then zeros to 68 bits, ones to 80',
                          'the footer legacyFooterHex() rebuilds', 'read from the git history of the site', item='old encoder'))
    else:
        out.append(INFO('git history of the site not readable here', item='old encoder'))
    return out + [expect(legacy_footer(1000) == legacy_footer(6625) == asis, {'1000': legacy_footer(1000).hex(' '), '6625': legacy_footer(6625).hex(' ')},
                   'one footer for both', 'that shared footer is the one of binaire.bin', item='old footer of 1000 and 6625'),
            expect(make_footer(1000) != make_footer(6625), make_footer(1000).hex(' '), 'differs from 6625', item='new footer of 1000'),
            expect(not lost, f'{len(E) - len(lost)} of {len(E)} old footers keep the true depth among the candidates',
                   'all', f'{misread} of them read with another depth first (the ambiguity the comment describes)', item='old files still readable')]


@claim('designer.footer-capacity', SD, 'A depth is refused as "not footer-encodable" only when even its prime factors sum past 68',
       quotes=[(P, 'a depth whose prime factors (the smallest'),
               (P, 'possible factor-sum) add up to more than 68 cannot be written. Reject those at the source so no unreadable .bin is emitted.'),
               (P, 'not footer-encodable — pick another depth'),
               (P, "'depth '+D+' is not footer-encodable (factor-sum '"),
               (P, 'the prime factors fit (the smallest possible sum), the prime factors: 6784 = 2·2·2·2·2·2·2·53')])
def _(ctx):
    rejected = [D for D in range(20, 10001) if not footer_safe(D)]
    writable = [D for D in rejected if sopfr(D) <= 68]
    fallback = [D for D in range(2, 10001) if sum(factorize4(D)) > 68 and footer_safe(D)]
    shown = []
    for D in fallback:
        f = make_footer(D)
        r = decode_footer(f)
        p, marker = read_runs_product(f)
        shown.append({'depth': D, 'runs': '·'.join(map(str, factorize(D))), 'page reader': r.get('depth'), 'run product': p, 'marker': marker})
    ok_read = all(x['page reader'] == x['depth'] == x['run product'] and x['marker'] for x in shown)
    return [expect(all(sopfr(D) > 68 for D in rejected), f'{len(rejected)} depths refused in 20–10 000, all with a prime-factor sum above 68',
                   'factor-sum > 68 even with the prime factors', item='refusals'),
            expect(not writable, writable or 'none', 'none', item='refused although writable'),
            expect(len(fallback) == 8 and ok_read, [f"{x['depth']} = {x['runs']}" for x in shown], 'written with their prime factors, read back exactly',
                   'the eight depths four factors cannot write; page reader and run-product reading agree', item='prime-factor fallback'),
            expect(factorize(6784) == (2, 2, 2, 2, 2, 2, 2, 53), '·'.join(map(str, factorize(6784))), '2·2·2·2·2·2·2·53', item='the example in the comment')]


# ====================================================================== claims: headers and rules
@claim('designer.headers', SD, 'Each of the 17 rule tables is a permutation and writes its own header; the single-rotation header is the one of binaire.bin',
       quotes=[(P, 'reversible rule (self-described in the header)'),
               (P, 'Verified reversible-rule catalog (permutations of 0..15, distinct header demos from seed 0x0690).'),
               (P, 'evolve a 4x4 seed 3 steps -> 4 words (self-describing rule demo)'),
               (P, 'seed: 0x0690 as in A Sign in Space')])
def _(ctx):
    rr = rules(ctx)
    keys = rule_keys(ctx)
    perms = [k for k in keys if sorted(rr[k]['fwd']) == list(range(16))]
    heads = {k: make_header(ctx, k) for k in keys}
    self_id = [k for k in keys if identify(ctx, heads[k]) == [k]]
    seeds = {k: f"{rr[k]['seed'] or 0x0690:04x}" for k in keys}
    other_seed = sorted(k for k, s in seeds.items() if s != '0690')
    # first principles: core.step (the reference single-rotation step) on a 4×4 torus from 0x0690
    g = np.array([(0x0690 >> (15 - i)) & 1 for i in range(16)], dtype=np.uint8).reshape(4, 4)
    words = [_word(g)]
    for t in range(3):
        g = step(g, t)
        words.append(_word(g))
    ref = bytes([0xff, 0xff] + [b for x in words for b in ((x >> 8) & 0xff, x & 0xff)])
    raw = ctx.message()
    rng = np.random.default_rng(17)
    g16 = (rng.random((16, 16)) < 0.4).astype(np.uint8)
    agree = all(np.array_equal(tstep(g16, off, rr[k]['fwd']), step_loop(g16, off, rr[k]['fwd'])) for k in keys for off in (0, 1))
    return [expect(agree, 'identical for all 17 tables, both offsets', 'identical', 'vectorised port vs a cell-by-cell port of the page loops',
                   item='two ports of step()'),
            expect_eq(len(perms), 17, note='each table maps the 16 block states one to one', item='tables that are permutations'),
            expect_eq(len(set(heads.values())), 17, item='distinct headers'),
            expect_eq(len(self_id), 17, note='reading a header back names exactly its own rule', item='headers read back'),
            expect_eq(heads['single-cw'].hex(' '), raw[:10].hex(' '), item='single-rotation header = binaire.bin'),
            expect_eq(ref.hex(' '), raw[:10].hex(' '), note='words 0690 → 2841 → 4488 → 4488 under the reference step',
                      item='first principles: core.step on a 4×4 torus'),
            INFO(f'seed 0x0690 for {17 - len(other_seed)} rules; {", ".join(other_seed)} use 0x{seeds[other_seed[0]]} (see designer.header-seed)'
                 if other_seed else 'seed 0x0690 for all rules', item='demo seeds')]


@claim('designer.header-seed', SD, "Code comment: from 0x0690 neither HPP nor BBM meets a head-on pair; HPP's header would equal rot180's, BBM's would be 0690 9006 9006 0690",
       quotes=[(P, 'HPP and BBM use 0x03c0, because from 0x0690 neither meets the head-on pair'),
               (P, "that shows its collision rule (HPP's header would then equal rot180's; BBM's, 0690 9006 9006 0690, would not).")])
def _(ctx):
    rr = rules(ctx)
    hx = lambda w: ' '.join(f'{x:04x}' for x in w)
    rot = hx(demo_words(rr['rot180']['fwd'], 0x0690))
    out = []
    for k in ('hpp', 'bbm'):
        out.append(expect_eq(head_on_pairs(rr[k]['fwd'], 0x0690), 0, item=f'{k}: head-on pairs met from 0x0690'))
        out.append(expect(head_on_pairs(rr[k]['fwd'], 0x03c0) > 0, head_on_pairs(rr[k]['fwd'], 0x03c0), '> 0', item=f'{k}: head-on pairs met from 0x03c0'))
    hpp = hx(demo_words(rr['hpp']['fwd'], 0x0690))
    bbm = hx(demo_words(rr['bbm']['fwd'], 0x0690))
    bbm_loop = hx(demo_words(rr['bbm']['fwd'], 0x0690, step_loop))
    out.append(expect_eq(hpp, rot, note='HPP words from 0x0690 against the 180° rotation', item="HPP = rot180's header"))
    out.append(expect(bbm == bbm_loop == '0690 9006 9006 0690' and bbm != rot, bbm, '0690 9006 9006 0690, not rot180', f'rot180: {rot}',
                      item="BBM's header from 0x0690"))
    return out


@claim('designer.reversible', SD, 'Every offered rule is reversible: its inverse table undoes it and the body condenses back into the target at depth D',
       quotes=[(P, 'The transmitted body (generation 0) evolves forward under the chosen reversible rule and condenses into your target at depth D'),
               (R, 'and the cold reconstruction is verified'),
               (P, 'exact reconstruction')])
def _(ctx):
    rr = rules(ctx)
    offered = [k for k in rule_keys(ctx) if rr[k]['cat'] in rr['_offered_cats']]
    rng = np.random.default_rng(20261130)
    target = (rng.random((64, 64)) < 0.12).astype(np.uint8)
    bad_inv, bad_trip = [], []
    for k in offered:
        if any(rr[k]['inv'][rr[k]['fwd'][s]] != s for s in range(16)):
            bad_inv.append(k)
        for D in (120, 121):
            body = encode_backward(target, D, rr[k]['inv'])
            if not np.array_equal(forward(body, D, rr[k]['fwd']), target):
                bad_trip.append(f'{k}@{D}')
    return [expect(not bad_inv, f'{len(offered) - len(bad_inv)} of {len(offered)}', 'all', item='inverse table undoes each block map'),
            expect(not bad_trip, f'{2 * len(offered) - len(bad_trip)} of {2 * len(offered)} round trips exact',
                   'all', 'random 64 × 64 target, depths 120 and 121 (both partition parities)', item='encode then forward D')]


@claim('designer.conservation', SD, 'Rules flagged "(conserved)" keep the number of live cells, the others ("non-conserving") do not',
       quotes=[(P, "RULES[L.rk].conserve ? '(conserved)' : '(non-conserving rule)'"),
               (P, 'count-conserving, exactly reversible.')])
def _(ctx):
    rr = rules(ctx)
    rng = np.random.default_rng(7)
    g0 = (rng.random((64, 64)) < 0.3).astype(np.uint8)
    out, bad = [], []
    for k in rule_keys(ctx):
        table_cons = all(_pop(rr[k]['fwd'][s]) == _pop(s) for s in range(16))
        g, pops = g0, set()
        for t in range(40):
            g = tstep(g, t & 1, rr[k]['fwd'])
            pops.add(int(g.sum()))
        dyn_cons = pops == {int(g0.sum())}
        if not (table_cons == dyn_cons == rr[k]['conserve']):
            bad.append(k)
    flags = {k: rr[k]['conserve'] for k in rule_keys(ctx)}
    out.append(expect(not bad, f'{17 - len(bad)} of 17 flags right', 'all', 'non-conserving: ' + ', '.join(k for k, v in flags.items() if not v),
                      item='flag vs table and vs 40 generations of a random field'))
    return out


@claim('designer.rule-single', SD, 'Single rotation ↻ is the A Sign in Space rule (a lone particle turns one step clockwise); ↺ is its inverse',
       quotes=[(P, 'The A Sign in Space rule: a lone particle in a block rotates one step clockwise; count-conserving, exactly reversible.'),
               (P, 'Single rotation the other way (inverse of ↻): a lone particle rotates one step counter-clockwise.')])
def _(ctx):
    rr = rules(ctx)
    cw, ccw = rr['single-cw']['fwd'], rr['single-ccw']['fwd']
    turn = {TL: TR, TR: BR, BR: BL, BL: TL}            # clockwise on screen (y down)
    rng = np.random.default_rng(3)
    g = a = (rng.random((256, 256)) < 0.2).astype(np.uint8)
    b = a.copy()
    for t in range(40):
        a = step(a, t)
        b = tstep(b, t & 1, cw)
    return [expect(all(cw[1 << i] == 1 << turn[i] for i in range(4)) and all(cw[s] == s for s in range(16) if _pop(s) != 1),
                   {CORNER[i]: CORNER[int(math.log2(cw[1 << i]))] for i in range(4)}, 'TL→TR→BR→BL, other blocks unchanged', item='↻ table'),
            expect(np.array_equal(a, b), 'identical' if np.array_equal(a, b) else 'different', 'identical',
                   'table step vs the reference step of core.py, 40 generations of a random 256 × 256 field', item='↻ = the A Sign in Space rule'),
            expect(ccw == _invert(cw) and all(ccw[1 << turn[i]] == 1 << i for i in range(4)),
                   {CORNER[i]: CORNER[int(math.log2(ccw[1 << i]))] for i in range(4)}, 'TL→BL→BR→TR (counter-clockwise), inverse of ↻',
                   item='↺ table')]


def _cell_map_table(dst):
    t = []
    for s in range(16):
        o = 0
        for i in range(4):
            if s >> i & 1:
                o |= 1 << dst[i]
        t.append(o)
    return t


CRITTERS_GLIDER = [(0, 0), (0, 3), (2, 1), (2, 2)]     # found by a seeded random search; checked below


@claim('designer.rule-critters', SD, "Critters: complement unless the block holds two particles; reversible, with gliders",
       quotes=[(P, "Toffoli–Margolus 'Critters': complement the block unless it has exactly two particles; a reversible life-like rule with gliders.")])
def _(ctx):
    rr = rules(ctx)
    t = rr['critters']['fwd']
    r180 = rr['rot180']['fwd']
    comp_only = all(t[s] == s ^ 15 for s in range(16) if _pop(s) == 3)
    comp_rot = all(t[s] == r180[s ^ 15] for s in range(16) if _pop(s) == 3)
    out = [expect(all(t[s] == s for s in range(16) if _pop(s) == 2) and all(t[s] == s ^ 15 for s in range(16) if _pop(s) in (0, 1, 4)),
                  'p = 2 kept; p = 0, 1, 4 complemented', 'complement unless two particles', item='table, blocks of 0, 1, 2, 4 particles'),
           expect(sorted(t) == list(range(16)), 'bijection', 'reversible', item='reversible')]
    out.append((WARN if comp_rot and not comp_only else FAIL)(
        'complemented and rotated 180°' if comp_rot else 'other', 'complement',
        "3-particle blocks are complemented and also turned 180° (the standard Critters rule); the description leaves the turn out",
        item='blocks of 3 particles'))
    # a glider: four cells at odd row/column, started on an even generation, on a 64 × 64 torus
    L = 64
    g0 = np.zeros((L, L), np.uint8)
    for y, x in CRITTERS_GLIDER:
        g0[33 + y, 29 + x] = 1
    g, shifts = g0, []
    for k in range(48):
        g = tstep(g, k & 1, t)
        if (k + 1) % 4 == 0:
            a, b = np.argwhere(g0), np.argwhere(g)
            dy, dx = (b[0] - a[0]) if len(a) == len(b) else (None, None)
            same = dy is not None and np.array_equal(np.roll(g0, (int(dy), int(dx)), axis=(0, 1)), g)
            shifts.append((k + 1, (int(dy), int(dx)) if same else None))
    moving = all(s is not None for _, s in shifts) and all(s == (-2 * (i + 1), 0) for i, (_, s) in enumerate(shifts))
    out.append(expect(moving, f'cells {CRITTERS_GLIDER} reappear moved by {shifts[0][1]} every 4 generations, {len(shifts)} times',
                      'gliders exist', 'a 4-cell glider at speed c/2, checked for 48 generations', item='glider'))
    return out


@claim('designer.rule-symmetries', SD, 'The seven "block symmetries" match their descriptions and are the seven non-trivial symmetries of the square',
       quotes=[(P, 'Rotate the 2×2 block 180°: TL↔BR, TR↔BL. Point-symmetry of the block.'),
               (P, 'Rigidly rotate the whole block 90° clockwise (new TL=BL, TR=TL, BR=TR, BL=BR).'),
               (P, 'Rigidly rotate the whole block 90° counter-clockwise (inverse of rot90cw).'),
               (P, 'Mirror left/right: swap columns (TL↔TR, BL↔BR).'),
               (P, 'Mirror top/bottom: swap rows (TL↔BL, TR↔BR).'),
               (P, 'Reflect across the main diagonal: swap TR↔BL, fix TL,BR.'),
               (P, 'Reflect across the anti-diagonal: swap TL↔BR, fix TR,BL.'),
               (P, "['geometric','block symmetries']")])
def _(ctx):
    rr = rules(ctx)
    desc = {'rot180': {TL: BR, BR: TL, TR: BL, BL: TR},
            'rot90cw': {BL: TL, TL: TR, TR: BR, BR: BL},
            'reflectH': {TL: TR, TR: TL, BL: BR, BR: BL},
            'reflectV': {TL: BL, BL: TL, TR: BR, BR: TR},
            'transpose': {TR: BL, BL: TR, TL: TL, BR: BR},
            'antitranspose': {TL: BR, BR: TL, TR: TR, BL: BL}}
    out = []
    for k, m in desc.items():
        out.append(expect(_cell_map_table([m[i] for i in range(4)]) == rr[k]['fwd'], 'table = described cell moves' if
                          _cell_map_table([m[i] for i in range(4)]) == rr[k]['fwd'] else 'differs', 'as described', item=k))
    out.append(expect_eq(rr['rot90ccw']['fwd'], _invert(rr['rot90cw']['fwd']), item='rot90ccw = inverse of rot90cw'))
    pos = {TL: (-1, -1), TR: (1, -1), BL: (-1, 1), BR: (1, 1)}       # x right, y down
    d4 = set()
    for a, b, c, d in itertools.product((-1, 0, 1), repeat=4):
        M = np.array([[a, b], [c, d]])
        if (M.T @ M == np.eye(2)).all():
            dst = [next(j for j in range(4) if tuple(M @ np.array(pos[i])) == pos[j]) for i in range(4)]
            d4.add(tuple(_cell_map_table(dst)))
    geo = [k for k in rule_keys(ctx) if rr[k]['cat'] == 'geometric']
    tabs = {tuple(rr[k]['fwd']) for k in geo}
    out.append(expect(len(d4) == 8 and len(tabs) == 7 and tabs == d4 - {tuple(range(16))}, f'{len(tabs)} distinct, all in D4 (order {len(d4)})',
                      'the 7 non-identity symmetries of the square', item='block symmetries = D4 \\ {identity}'))
    return out


def _walk(table, y, x, gens=40, L=16, stepper=None):
    stepper = stepper or tstep
    g = np.zeros((L, L), np.uint8)
    g[y, x] = 1
    path = [(y, x)]
    for k in range(gens):
        g = stepper(g, k & 1, table)
        path.append(tuple(int(v) for v in np.argwhere(g)[0]))
    return path


VEL = {TL: np.array([1, 1]), TR: np.array([-1, 1]), BL: np.array([1, -1]), BR: np.array([-1, -1])}


def momentum_conserved(t):
    """A particle at corner c moves along VEL[c] (towards the opposite corner); a cell at corner c after the update is
    the opposite corner in the next partition, so the block conserves momentum iff sum_in VEL = -sum_out VEL."""
    mom = lambda s: sum((VEL[i] for i in range(4) if s >> i & 1), np.zeros(2, int))
    return all((mom(s) == -mom(t[s])).all() for s in range(16))


@claim('designer.rule-hpp', SD, 'HPP: particles stream to the opposite corner, a head-on diagonal pair turns 90° (6↔9); particles and momentum conserved',
       quotes=[(P, 'HPP lattice gas: every particle crosses its block to the opposite corner (free streaming); a head-on diagonal pair turns 90° to the other diagonal (6↔9). Conserves particles and momentum.')])
def _(ctx):
    rr = rules(ctx)
    t = rr['hpp']['fwd']
    opp = _cell_map_table([BR, BL, TR, TL])
    path = _walk(t, 4, 4)
    return [expect(all(t[s] == opp[s] for s in range(16) if s not in (6, 9)) and t[6] == 9 and t[9] == 6,
                   'opposite corner for every block except 6↔9', 'as described', item='table'),
            expect(all(_pop(t[s]) == _pop(s) for s in range(16)), 'particles conserved', 'conserved', item='particles'),
            expect(momentum_conserved(t), 'conserved in every block state', 'conserved', item='momentum'),
            expect(len(set(path[:17])) == 16 and path[1] == (5, 5) and path[2] == (6, 6), f'{path[:4]} …, 16 distinct cells in 16 generations',
                   'free streaming', 'a lone particle on a 16 × 16 torus moves one diagonal cell per generation', item='lone particle')]


@claim('designer.rule-bbm', SD, 'BBM: a lone particle moves to the opposite corner, a head-on pair turns, every other block stays',
       quotes=[(P, 'Margolus billiard-ball model: a lone particle moves to the opposite corner, a head-on diagonal pair turns to the other diagonal, every other block stays as it is (walls and mirrors).'),
               (P, 'A universal reversible computer.')])
def _(ctx):
    rr = rules(ctx)
    t = rr['bbm']['fwd']
    opp = _cell_map_table([BR, BL, TR, TL])
    path = _walk(t, 4, 4)
    return [expect(all(t[s] == opp[s] for s in (1, 2, 4, 8)) and t[6] == 9 and t[9] == 6 and
                   all(t[s] == s for s in range(16) if s not in (1, 2, 4, 8, 6, 9)), 'as described', 'as described', item='table'),
            expect(len(set(path[:17])) == 16, f'{len(set(path[:17]))} distinct cells in 16 generations', 'moves', item='lone particle travels'),
            expect(sorted(t) == list(range(16)), 'bijection', 'reversible', item='reversible'),
            INFO("computational universality is Margolus's result for this rule (Physica D 10, 1984); not recomputable here",
                 item='universal reversible computer')]


@claim('designer.rule-tmgas', SD, 'Quarter-turn gas: a lone particle circles a 2×2 square (period 4); a vertical pair crosses the block; other pairs stay',
       quotes=[(P, "{key:'tmgas',name:'Quarter-turn gas',"),
               (P, 'Quarter-turn gas (not the Toffoli–Margolus gas, which alternates its turning direction): the same table every step turns a lone particle a quarter-turn counter-clockwise, so it circles a 2×2 square and is back every 4 steps; a vertical pair crosses the block (left↔right); horizontal and diagonal pairs stay.')])
def _(ctx):
    rr = rules(ctx)
    t = rr['tmgas']['fwd']
    lone = {CORNER[i]: CORNER[int(math.log2(t[1 << i]))] for i in range(4)}
    walks = [_walk(t, y, x) for y, x in ((4, 4), (4, 5), (5, 4), (5, 5))]
    loops = [_walk(t, y, x, stepper=step_loop) for y, x in ((4, 4), (4, 5), (5, 4), (5, 5))]
    if walks != loops:
        raise RuntimeError('the two ports of step() disagree')
    periods = [next(k for k in range(1, 41) if p[k] == p[0]) for p in walks]
    cells = [len(set(p)) for p in walks]
    inv = [0] * 16
    for a, b in enumerate(t):
        inv[b] = a

    def alternating(g, off, table):                 # the Toffoli-Margolus way: turn one way on even steps, back the other way on odd
        return tstep(g, off, table if off == 0 else inv)
    streak = len(set(_walk(t, 4, 4, stepper=alternating)))
    ccw = lone == {'TL': 'BL', 'BL': 'BR', 'BR': 'TR', 'TR': 'TL'}
    pairs = {s_: t[s_] for s_ in (3, 12, 5, 10, 6, 9)}
    return [expect(ccw, lone, 'a quarter-turn counter-clockwise', item='lone particle, one step'),
            expect(set(periods) == {4} and set(cells) == {4}, {'returns after': periods, 'cells visited': cells}, 'circles a 2×2 square, period 4',
                   item='lone particle, same table every step'),
            expect(pairs == {3: 3, 12: 12, 5: 10, 10: 5, 6: 6, 9: 9}, pairs, '5↔10, 3, 12, 6, 9 unchanged', item='pairs'),
            expect(streak > 4, f'{streak} cells visited in 40 steps', 'streams when the direction alternates', 'the parenthesis: alternating the table and its inverse makes the particle travel',
                   item='the Toffoli–Margolus alternation')]


@claim('designer.rule-wall', SD, 'Wall bounce: 3↔12 and 5↔10, everything else unchanged; an involution',
       quotes=[(P, 'Reflecting-wall collision: horizontal pair bounces (3↔12) and vertical pair bounces (5↔10); an involution.')])
def _(ctx):
    t = rules(ctx)['wall-bounce']['fwd']
    return [expect(t[3] == 12 and t[12] == 3 and t[5] == 10 and t[10] == 5 and all(t[s] == s for s in range(16) if s not in (3, 12, 5, 10)),
                   'as described', 'as described', item='table'),
            expect(all(t[t[s]] == s for s in range(16)), 'its own inverse', 'involution', item='involution')]


@claim('designer.rule-tron', SD, 'Tron: all-0 ↔ all-1, every other block unchanged; reversible, not conserving',
       quotes=[(P, 'Toffoli/Margolus Tron: invert the whole block iff it is uniform (all-0↔all-1); identity otherwise.')])
def _(ctx):
    rr = rules(ctx)
    t = rr['tron']['fwd']
    return [expect(t[0] == 15 and t[15] == 0 and all(t[s] == s for s in range(1, 15)), 'as described', 'as described', item='table'),
            expect(sorted(t) == list(range(16)) and not rr['tron']['conserve'], 'bijection, flagged non-conserving', 'reversible', item='reversible')]


@claim('designer.rule-legacy', SD, 'The HPP and BBM tables used before 30 November 2026 kept lone particles still; not offered, still recognised from their header',
       quotes=[(P, 'Former HPP table: only the 6↔9 swap; lone particles do not move.'),
               (P, 'Former BBM table; lone particles do not move.'),
               (P, '(single particles stood still): not offered,'),
               (P, 'kept only so that files written with them are still recognised from their header and decoded.'),
               (P, 'HPP (table before 30 Nov 2026)'), (P, 'BBM (table before 30 Nov 2026)')])
def _(ctx):
    rr = rules(ctx)
    ho, bo = rr['hpp-old']['fwd'], rr['bbm-old']['fwd']
    still = all(ho[s] == s and bo[s] == s for s in (1, 2, 4, 8))
    walks = {k: len(set(_walk(rr[k]['fwd'], 4, 4))) for k in ('hpp-old', 'bbm-old')}
    offered = [k for k in rule_keys(ctx) if rr[k]['cat'] in rr['_offered_cats']]
    old = page_before_fix(ctx)
    if old:
        c, date, src_old = old
        tabs = {k: [int(x) for x in f.split(',')] for k, _, _, _, _, _, f in EXTRA_RE.findall(src_old)}
        hist = expect(tabs.get('hpp') == ho and tabs.get('bbm') == bo and date.startswith('2026-11-30'),
                      f'HPP and BBM tables of the page before {c} ({date}) = hpp-old, bbm-old: {tabs.get("hpp") == ho and tabs.get("bbm") == bo}',
                      'used until 30 Nov 2026', 'read from the git history of the site', item='history')
    else:
        hist = INFO('git history of the site not readable here', item='history')
    return [hist,
            expect(all(ho[s] == s for s in range(16) if s not in (6, 9)) and ho[6] == 9 and ho[9] == 6, 'only 6↔9', 'only 6↔9', item='old HPP table'),
            expect(still and walks == {'hpp-old': 1, 'bbm-old': 1}, walks, 'lone particles still', item='lone particles (cells visited in 40 generations)'),
            expect('legacy' not in rr['_offered_cats'] and not any(k.endswith('-old') for k in offered),
                   f'{len(offered)} rules offered in {len(rr["_offered_cats"])} groups, no legacy', 'not offered', item='not in the picker'),
            expect(all(identify(ctx, make_header(ctx, k)) == [k] for k in ('hpp-old', 'bbm-old')), 'each header names its own table',
                   'recognised', item='recognised from the header')]


# ====================================================================== claims: frame, clock, robustness
@claim('designer.signal', SD, 'Body = N² = 2^e bits for every grid offered; 2¹⁶ = 256×256 as in ASIS; 1679 = 23×73 fixes one frame, 2¹⁶ does not',
       quotes=[(P, 'the obvious square, as in ASIS (2¹⁶ = 256×256); unlike Arecibo (1679 = 23×73), the length alone does not single out one frame.'),
               (P, 'grid — bit-count self-signalling'),
               (R, 'grid size (64–4096)')])
def _(ctx):
    sizes = json.loads(re.search(r"\$\('sizes'\)\.innerHTML=(\[[\d,]+\])", ctx.src(P)).group(1))
    exps = {N: math.log2(N * N) for N in sizes}
    isprime = lambda n: n > 1 and all(n % p for p in range(2, int(n ** 0.5) + 1))
    rect = lambda n: [(a, n // a) for a in range(2, int(n ** 0.5) + 1) if n % a == 0]
    body_bits = (len(ctx.message()) - 20) * 8
    return [expect(all(e == int(e) for e in exps.values()) and min(sizes) == 64 and max(sizes) == 4096,
                   {N: f'2^{int(e)}' for N, e in exps.items()}, 'powers of two, 64–4096', item='grids offered'),
            expect_eq((body_bits, 2 ** 16, 256 * 256), (65536, 65536, 65536), item='binaire.bin body = 2¹⁶ = 256 × 256'),
            expect(rect(1679) == [(23, 73)] and isprime(23) and isprime(73), rect(1679), '23 × 73 (both prime): one frame', item='Arecibo'),
            expect(len(rect(65536)) > 1, [f'{a}×{b}' for a, b in rect(65536)], 'more than one frame', item='2¹⁶ rectangles')]


@claim('designer.not-bitmap', SD, 'Read directly, the body is not the picture: sparse drawings scatter, filled areas the rule leaves unchanged show through',
       quotes=[(P, 'Read directly, the body is'), (P, 'not the picture'),
               (P, "a sparse drawing like A Sign in Space's comes out as scattered noise, but blocks the rule leaves unchanged stay in place (under single rotation, every block holding two or more particles), so large filled areas can show through before the chosen depth.")])
def _(ctx):
    rr = rules(ctx)['single-cw']
    out = []
    seed, img = ctx.seed(), ctx.decoded()
    sizes0 = {len(c) for c in components8(seed)}
    out.append(expect(not sizes0 <= {1, 3, 6, 7, 8} and int((seed & img).sum()) < 0.5 * int(img.sum()),
                      f'generation 0: component sizes {sorted(sizes0)[:8]}…, {int((seed & img).sum())} of {int(img.sum())} pixels of the image lit',
                      'scattered noise', item='binaire.bin (sparse drawing)'))
    t = rr['fwd']
    out.append(expect(all(t[s_] == s_ for s_ in range(16) if bin(s_).count('1') >= 2), 'every block with 2, 3 or 4 particles is left as it is',
                      'blocks with two or more particles stay', item='single rotation table'))
    for N, D in ((64, 120), (64, 6625), (256, 120)):
        tg = kit_preset(ctx, N)
        body = encode_backward(tg, D, rr['inv'])
        keep = int((body & tg).sum())
        core = frozen_core(tg)
        missing = int((core & ~body.astype(bool)).sum())
        out.append(expect(keep > 0.5 * int(tg.sum()) and missing == 0,
                          f'{keep} of {int(tg.sum())} target pixels already lit in the body ({100 * keep / tg.sum():.0f} %); '
                          f'{int(core.sum())} can never move, {missing} of them missing', 'large filled areas show through',
                          item=f'default filled-disc preset, {N} grid, depth {D}'))
    return out


def frozen_core(tg):
    """Largest set S of target cells such that every block, in either partition, that meets S holds at least two cells
    of S. Such blocks never turn under single rotation (forward or backward), so S is lit at every generation."""
    S = tg.astype(bool).copy()
    n = S.shape[0]
    while True:
        weak = np.zeros_like(S)
        for off in (0, 1):
            cnt = np.roll(S, (-off, -off), axis=(0, 1)).reshape(n // 2, 2, n // 2, 2).sum(axis=(1, 3))
            m = np.repeat(np.repeat(cnt == 1, 2, 0), 2, 1)
            weak |= np.roll(m, (off, off), axis=(0, 1)) & S
        if not weak.any():
            return S
        S &= ~weak


@claim('designer.clock-cost', SD, 'On heavy grids the blind clock steps the automaton about twice the depth',
       quotes=[(P, 'the blind clock steps the automaton ~2× the depth over')])
def _(ctx):
    ratio = {D: round(clock_stride(D, 512)[1] / D, 2) for D in (20, 80, 120, 160, 1000, 6625, 10000)}
    return WARN(ratio, '~2', 'generations stepped by the clock = min(2D, max(D + 80, ⌈1.5 D⌉)) + 1: twice the depth only up to D = 80, '
                'then 1.5 × from D = 160 to the 10 000 maximum')


@claim('designer.clock-default', SD, 'Blind clock, default message (filled-disc preset, depth 120): lands exactly on 120 without the footer',
       quotes=[(P, 'compression clock (finds the depth without the footer)'),
               (P, 'a scan every few generations, then every generation around its lowest point, must land exactly on the chosen depth'),
               (R, 'the verdict says which (the filled-disc preset is found exactly at 120 and missed at 6625: what decides it is whether the'),
               (R, 'a blind compression clock (a coarse scan, then every generation around its lowest point) either lands exactly on your chosen depth, lands close to it, or misses')])
def _(ctx):
    rr = rules(ctx)['single-cw']
    out = []
    for N in (64, 256):
        tg = kit_preset(ctx, N)
        res = blind_clock(encode_backward(tg, 120, rr['inv']), 120, rr['fwd'], CLOCK_SETTINGS)
        v = {setting_name(s): f'{r[0]} {r[1]}' for s, r in res.items()}
        out.append(expect(all(r[0] == 'exact' and r[1] == [120] for r in res.values()), v, 'exact at 120', item=f'{N} grid'))
    return out


@claim('designer.clock-deep', SD, 'The filled-disc preset is found exactly at 120 and missed at 6625; the coarse scan decides, not the depth',
       quotes=[(R, 'the filled-disc preset is found exactly at 120 and missed at 6625: what decides it is whether the'),
               (R, "depth falls on the clock's coarse scan, not how deep it is).")])
def _(ctx):
    rr = rules(ctx)['single-cw']
    out = []
    deep = []
    for lo in (2000, 5000, 6600, 8000):            # first encodable depth on the coarse scan grid (a multiple of the stride)
        deep.append(next(D for D in range(lo, 10001) if footer_safe(D) and D % clock_stride(D, 64)[0] == 0))
    tg = kit_preset(ctx, 64)
    found = []
    for D in deep:
        res = blind_clock(encode_backward(tg, D, rr['inv']), D, rr['fwd'], CLOCK_SETTINGS)
        if all(r[0] == 'exact' for r in res.values()):
            found.append(D)
    res120 = blind_clock(encode_backward(tg, 120, rr['inv']), 120, rr['fwd'], CLOCK_SETTINGS)
    out.append(expect(all(r[0] == 'exact' for r in res120.values()), {setting_name(s_): f'{r[0]} {r[1]}' for s_, r in res120.items()},
                      'exact', item='64 grid, depth 120'))
    res = ctx.data('dz.clock64.6625', lambda: blind_clock(encode_backward(tg, 6625, rr['inv']), 6625, rr['fwd'], CLOCK_SETTINGS))
    out.append(expect(all(r[0] != 'exact' for r in res.values()), {setting_name(s_): f'{r[0]} {r[1]}' for s_, r in res.items()},
                      'missed', f'6625 is off the coarse scan (6625 = {6625 // clock_stride(6625, 64)[0]} × {clock_stride(6625, 64)[0]} + '
                      f'{6625 % clock_stride(6625, 64)[0]})', item='64 grid, depth 6625'))
    out.append(expect(found == deep, f'exact at {found} under all six gzip settings', 'deep depths on the coarse scan are found exactly',
                      f'strides {[clock_stride(D, 64)[0] for D in deep]}', item='64 grid, deep depths on the scan'))
    tg256 = kit_preset(ctx, 256)
    r256 = blind_clock(encode_backward(tg256, 6630, rr['inv']), 6630, rr['fwd'], ((6, False), (6, True)))
    out.append(expect(all(r[0] == 'exact' for r in r256.values()), {setting_name(s_): f'{r[0]} {r[1]}' for s_, r in r256.items()},
                      'exact', 'the same on the 256 grid, five generations past 6625', item='256 grid, depth 6630'))
    return out


@claim('designer.clock-bitorder', SD, 'Code comment: the bit order changes the compressed sizes and, when the dip is shallow, can move the clock minimum',
       quotes=[(P, 'LSB-first, used internally by the blind clock; the bit order changes the compressed sizes and, when the dip is shallow, can move the minimum')])
def _(ctx):
    rr = rules(ctx)['single-cw']
    tg = kit_preset(ctx, 64)
    res = ctx.data('dz.clock64.6625', lambda: blind_clock(encode_backward(tg, 6625, rr['inv']), 6625, rr['fwd'], CLOCK_SETTINGS))
    diff = {f'gzip-{lvl}': {'LSB': res[(lvl, False)][1], 'MSB': res[(lvl, True)][1]} for lvl in (1, 6, 9)}
    differ = [lvl for lvl in (1, 6, 9) if res[(lvl, False)][1] != res[(lvl, True)][1]]
    rb = ctx.data('dz.clock.binaire', lambda: blind_clock(ctx.seed(), 6625, rr['fwd'], ((6, False), (6, True))))
    small = blind_clock(encode_backward(tg, 120, rr['inv']), 120, rr['fwd'], CLOCK_SETTINGS)
    caveat = ('system zlib; the browser\'s own deflate can differ by a few bytes, which is enough to move a minimum this shallow: '
              'the bit order matters whenever the dip is weak')
    return [expect(all(r[1] == [120] for r in small.values()), 'both orders: [120]', 'same', 'a deep dip: the order does not matter',
                   item='default preset, depth 120'),
            expect(bool(differ), diff, 'the minimum moves with the bit order', f'shallow dip: LSB and MSB packing differ at gzip levels {differ}; {caveat}',
                   item='default preset, 64 grid, depth 6625'),
            INFO(f'binaire.bin through the page\'s clock at gzip-6: LSB {rb[(6, False)]}, MSB {rb[(6, True)]}', item='binaire.bin, depth 6625')]


@claim('designer.robustness', SD, 'Deeper scrambles are stealthier but more fragile: a flipped bit spreads over more steps; a shorter depth is more robust',
       quotes=[(P, 'deeper scrambles are stealthier but more fragile, since a flipped bit has more steps to spread (and they are heavier to verify).'),
               (P, 'Deeper scramble ⇒ a single flip propagates through more reversible steps.'),
               (P, 'The error-hardening lever: a shorter depth trades stealth for robustness.'),
               (P, 'Up to 10 000 iterations')])
def _(ctx):
    rr = rules(ctx)['single-cw']
    tg = kit_preset(ctx, 64)
    rng = np.random.default_rng(1130)
    B = 64
    res = {}
    for D in (100, 1000):
        body = encode_backward(tg, D, rr['inv'])
        for flips in (1, 4):
            G = np.repeat(body[None], B, axis=0).reshape(B, -1).copy()
            for i in range(B):
                G[i, rng.choice(64 * 64, flips, replace=False)] ^= 1
            Rr = forward(G.reshape(B, 64, 64), D, rr['fwd'])
            inter = (Rr & tg).reshape(B, -1).sum(1)
            union = (Rr | tg).reshape(B, -1).sum(1)
            J = inter / union                       # the page's recover(): |target ∩ result| / |target ∪ result|
            dmg = (Rr ^ tg).reshape(B, -1).sum(1)
            res[(D, flips)] = (J.mean(), J.std(ddof=1) / math.sqrt(B), dmg.mean())
    out = []
    for flips in (1, 4):
        (j1, s1, d1), (j2, s2, d2) = res[(100, flips)], res[(1000, flips)]
        z = (j1 - j2) / math.hypot(s1, s2)
        out.append(expect(z > 3 and d2 > d1, f'recovered {j1:.3f} ± {s1:.3f} at depth 100, {j2:.3f} ± {s2:.3f} at 1000 ({z:.1f} σ); '
                          f'damaged cells {d1:.1f} → {d2:.1f}', 'deeper is more fragile',
                          f'{B} trials each, fixed seed; default preset, 64 grid', item=f'{flips} flip(s)'))
    gzs, noise = {}, {}
    rng2 = np.random.default_rng(99)
    for name, tgt in (('default preset', tg), ('binaire.bin image', ctx.decoded())):
        gzs[name] = [gz(encode_backward(tgt, D, rr['inv'])) for D in (100, 1000, 6625)]
        n, pop = tgt.shape[0], int(tgt.sum())
        rand = []
        for _ in range(10):
            r = np.zeros(n * n, np.uint8)
            r[rng2.choice(n * n, pop, replace=False)] = 1
            rand.append(gz(r.reshape(n, n)))
        noise[name] = round(float(np.mean(rand)))
    out.append(expect(all(v[0] < v[1] < v[2] for v in gzs.values()), {k: dict(zip(('100', '1000', '6625'), v)) for k, v in gzs.items()},
                      'deeper is stealthier', f'gzip-6 size of the transmitted body (larger = closer to noise); random fields with the same '
                      f'number of lit cells: {noise}; the default preset never gets near noise (see designer.not-bitmap)', item='stealth'))
    out.append(PASS('reconstruction steps = depth; the clock steps ≈ 1.5 × depth more', 'heavier to verify', item='cost to verify'))
    src = ctx.src(P)
    rng_ok = 'id="depthNum" class="numin" min="20" max="10000"' in src and 'id="depth" min="20" max="10000"' in src and \
        'Math.max(20,Math.min(10000,' in src
    out.append(expect(rng_ok, 'inputs and setDepth() clamp to 20–10 000' if rng_ok else 'not found', 'up to 10 000', item='depth range'))
    return out


def _bayer(n):
    M = np.zeros((1, 1), int)
    while M.shape[0] < n:
        M = np.block([[4 * M, 4 * M + 2], [4 * M + 3, 4 * M + 1]])
    return M.reshape(-1).tolist()


@claim('designer.image-import', SD, 'Image import: area-average downsampling in linear light; standard Floyd–Steinberg, Atkinson and Bayer dithers; Otsu threshold',
       quotes=[(P, 'import image → pixel art (precise: area-average + linear luminance)'),
               (R, 'dithering (Bayer4/Bayer8/Floyd–Steinberg/ Atkinson/Otsu)')])
def _(ctx):
    src = ctx.src(P)
    b4 = json.loads(re.search(r'const BAYER4=(\[[\d,]+\]);', src).group(1))
    b8 = json.loads(re.search(r'const BAYER8=(\[[\d,]+\]);', src).group(1))
    fs = "put(x+1,y,err,7/16); put(x-1,y+1,err,3/16); put(x,y+1,err,5/16); put(x+1,y+1,err,1/16);"
    atk = "const e=err/8; put(x+1,y,e,1); put(x+2,y,e,1); put(x-1,y+1,e,1); put(x,y+1,e,1); put(x+1,y+1,e,1); put(x,y+2,e,1);"
    srgb = 'function srgbToLinear(u){ return u<=0.04045 ? u/12.92 : Math.pow((u+0.055)/1.055,2.4); }'
    lum = '0.2126*srgbToLinear(src[q]/255)+0.7152*srgbToLinear(src[q+1]/255)+0.0722*srgbToLinear(src[q+2]/255)'
    area = 'const w=wx*wy; acc+=srcY[row+ix]*w; wsum+=w;'
    otsu = 'between=wB*wF*(mB-mF)*(mB-mF); if(between>bestVar){bestVar=between;thr=t;}'
    return [expect(b4 == _bayer(4) and b8 == _bayer(8), 'BAYER4 and BAYER8 = the recursive Bayer index matrices', 'Bayer4, Bayer8', item='Bayer'),
            expect(fs in src, 'weights 7, 3, 5, 1 / 16 to E, SW, S, SE' if fs in src else 'not found', 'Floyd–Steinberg', item='Floyd–Steinberg'),
            expect(atk in src, '1/8 to six neighbours (E, E+2, SW, S, SE, S+2)' if atk in src else 'not found', 'Atkinson', item='Atkinson'),
            expect(otsu in src, 'maximises between-class variance wB·wF·(mB − mF)²' if otsu in src else 'not found', 'Otsu', item='Otsu'),
            expect(srgb in src and lum in src, 'IEC 61966-2-1 sRGB decoding, BT.709 luminance weights' if srgb in src and lum in src else 'not found',
                   'linear luminance', item='linear light'),
            expect(area in src, 'box filter with fractional pixel overlaps' if area in src else 'not found', 'area-average', item='area average')]


@claim('designer.preset', SD, "The 'kit (ASIS layout)' preset puts its five discs on the five decoded molecules and its six pixels on the six points",
       quotes=[(P, 'kit (ASIS layout)'), (R, 'the filled-disc preset')])
def _(ctx):
    C, pts = kit_spec(ctx)
    pic = ctx.picture()
    cen = pic['centroid']                       # heavy-atom centroid (x, y) of each molecule
    match = {}
    for y, x, r in C:
        name, d = min(((n, math.hypot(c[0] - x, c[1] - y)) for n, c in cen.items()), key=lambda t: t[1])
        match[name] = (round(d, 2), 2 * r)
    pset = {(p['y'], p['x']) for p in pic['points']}
    return [expect(len(match) == 5 and max(d for d, _ in match.values()) <= 1.0, {n: d for n, (d, _) in match.items()}, '≤ 1 px',
                   'distance from each disc centre to the heavy-atom centroid of its molecule; disc radius at 256: ' +
                   ', '.join(f'{n} {r}' for n, (_, r) in match.items()), item='five discs'),
            expect_eq(sorted(map(tuple, pts)), sorted(pset), note='(row, column)', item='six points')]


# ====================================================================== claims: complete mode, ZIP, GIF, APID
def _plan_complete(F, C):
    slots = F + 1
    cols = math.ceil(math.sqrt(slots))
    rows = math.ceil(slots / cols)
    raw = max(cols, rows) * C
    G = 1
    while G < raw:
        G <<= 1
    return {'F': F, 'C': C, 'cols': cols, 'rows': rows, 'G': G}


def _meta_bits(plan, D):
    F, C, cols, G = plan['F'], plan['C'], plan['cols'], plan['G']
    b = [0xA5, 0x15, (F >> 8) & 255, F & 255, C & 255, (cols >> 8) & 255, cols & 255, (G >> 8) & 255, G & 255,
         (D >> 16) & 255, (D >> 8) & 255, D & 255]
    x = 0
    for v in b:
        x ^= v
    b.append(x & 255)
    return [(v >> k) & 1 for v in b for k in range(7, -1, -1)]


def _tile(frames, plan, D):
    C, cols, G = plan['C'], plan['cols'], plan['G']
    plane = np.zeros((G, G), np.uint8)
    for bit, v in enumerate(_meta_bits(plan, D)):
        plane[bit // C, bit % C] = v
    for i, f in enumerate(frames):
        r, c = divmod(i + 1, cols)
        plane[r * C:(r + 1) * C, c * C:(c + 1) * C] = f
    return plane


def _read_meta(plane, G, C):
    bits = [int(plane[bit // C, bit % C]) for bit in range(104)]
    by = [int(''.join(map(str, bits[i * 8:i * 8 + 8])), 2) for i in range(13)]
    x = 0
    for v in by[:12]:
        x ^= v
    m = {'magic': by[0] << 8 | by[1], 'F': by[2] << 8 | by[3], 'C': by[4], 'cols': by[5] << 8 | by[6], 'G': by[7] << 8 | by[8],
         'D': by[9] << 16 | by[10] << 8 | by[11]}
    m['ok'] = m['magic'] == 0xA515 and (x & 255) == by[12] and m['G'] == G
    return m


@claim('designer.complete-mode', SD, 'Complete mode: a clip tiled into one .bin (one header, one footer) decodes back to the same frames',
       quotes=[(P, 'or tile the whole clip into one big .bin (single header + footer).'),
               (P, 'complete mode: all frames tiled into ONE .bin (single header+footer)')])
def _(ctx):
    rr = rules(ctx)['single-cw']
    N, D, F, C = 64, 120, 24, 32                 # the page's defaults: 64 grid, depth 120, 24 frames, 32-px cells
    body = encode_backward(kit_preset(ctx, N), D, rr['inv'])
    frames, cur, cg = [], body, 0
    for i in range(F):                           # framesFromCondensation + planeToCell
        g = jsround(i / (F - 1) * D)
        if g > cg:
            cur, cg = forward(cur, g - cg, rr['fwd'], start=cg), g
        frames.append(cur[np.floor(np.arange(C) * N / C).astype(int)][:, np.floor(np.arange(C) * N / C).astype(int)])
    plan = _plan_complete(F, C)
    G = plan['G']
    plane = _tile(frames, plan, D)
    file = make_header(ctx, 'single-cw') + pack_msb(encode_backward(plane, D, rr['inv'])) + make_footer(D)
    # decodeComplete: grid from the length, rule from the header, depth from the footer, layout from slot 0
    g2 = round(math.sqrt((len(file) - 20) * 8))
    rk = identify(ctx, file)
    fd = decode_footer(file[-10:])
    back = forward(unpack_msb(file[10:-10], g2), fd['tryOrder'][0], rules(ctx)[rk[0]]['fwd'])
    meta = next((m for m in (_read_meta(back, g2, c) for c in (64, 48, 32)) if m['ok'] and m['D'] == fd['tryOrder'][0]), None)
    same = meta is not None and all(np.array_equal(back[(i + 1) // meta['cols'] * meta['C']:(i + 1) // meta['cols'] * meta['C'] + meta['C'],
                                                        (i + 1) % meta['cols'] * meta['C']:(i + 1) % meta['cols'] * meta['C'] + meta['C']], frames[i])
                                    for i in range(meta['F']))
    return [expect_eq((G, len(file)), (256, 20 + G * G // 8), item='grid and file size (one header, one footer)'),
            expect(meta is not None and meta['F'] == F and meta['C'] == C and same, {k: meta[k] for k in ('F', 'C', 'cols', 'G', 'D')} if meta else None,
                   f'{F} frames of {C} px back', 'decoded through the footer and the slot-0 record', item='round trip')]


def _crc32_js(data):
    table = []
    for n in range(256):
        c = n
        for _ in range(8):
            c = (0xEDB88320 ^ (c >> 1)) if c & 1 else c >> 1
        table.append(c)
    c = 0xFFFFFFFF
    for b in data:
        c = table[(c ^ b) & 0xFF] ^ (c >> 8)
    return (c ^ 0xFFFFFFFF) & 0xFFFFFFFF


def _make_zip(files):
    """makeZip(): STORE entries, DOS date 0x0021, UTF-8 flag."""
    loc, cen, off = [], [], 0
    recs = []
    for name, data in files:
        nb, crc = name.encode(), _crc32_js(data)
        lh = struct.pack('<IHHHHHIIIHH', 0x04034b50, 20, 0x0800, 0, 0, 0x0021, crc, len(data), len(data), len(nb), 0) + nb
        loc += [lh, data]
        recs.append((nb, crc, len(data), off))
        off += len(lh) + len(data)
    for nb, crc, size, lo in recs:
        cen.append(struct.pack('<IHHHHHHIIIHHHHHII', 0x02014b50, 20, 20, 0x0800, 0, 0, 0x0021, crc, size, size, len(nb), 0, 0, 0, 0, 0, lo) + nb)
    cd = b''.join(cen)
    return b''.join(loc) + cd + struct.pack('<IHHHHIIH', 0x06054b50, 0, 0, len(recs), len(recs), len(cd), off, 0)


@claim('designer.zip', SD, 'Frame by frame: each frame its own .bin (binaire.bin layout) in a valid ZIP whose manifest carries the signature and SHA-256s',
       quotes=[(P, 'Encode an animation frame-by-frame — each frame its own signed .bin in a .zip'),
               (P, 'inline ZIP (STORE) + CRC-32, CSP-safe, no libs')])
def _(ctx):
    import zipfile
    rr = rules(ctx)['single-cw']
    rng = np.random.default_rng(11)
    frames = [(rng.random((64, 64)) < 0.1).astype(np.uint8) for _ in range(3)]
    files, entries = [], []
    for i, f in enumerate(frames):
        b = make_header(ctx, 'single-cw') + pack_msb(encode_backward(f, 120, rr['inv'])) + make_footer(120)
        name = f'frame_{i:04d}_gen{i}_64_d120.bin'
        files.append((name, b))
        entries.append({'index': i, 'name': name, 'sha256': hashlib.sha256(b).hexdigest(), 'bytes': len(b)})
    sig = re.search(r"const SIG=\{author:'([^']+)', role:'([^']+)',email:'([^']+)',site:'([^']+)'\}", ctx.src(P)).groups()
    manifest = {'magic': 'ASIS-FRAMESEQ/1', 'mode': 'frame-by-frame', 'author': sig[0], 'email': sig[2], 'site': sig[3], 'frames': entries}
    files.append(('manifest.json', json.dumps(manifest, indent=2).encode()))
    z = _make_zip(files)
    zf = zipfile.ZipFile(io.BytesIO(z))
    ok = zf.testzip() is None and all(zf.read(n) == d for n, d in files)
    crc_ok = all(_crc32_js(d) == zlib.crc32(d) for _, d in files)
    src = ctx.src(P)
    part = src[src.index('async function exportFramesAsZips'):src.index("files.push({name:'manifest.json'")]
    in_manifest = all(s in part for s in ('author:SIG.author', 'email:SIG.email', 'sha256:digest', 'frames:allFrames'))
    return [expect(ok and crc_ok, f'{len(files)} entries read back by Python zipfile, CRC-32 = zlib', 'valid ZIP', item='archive'),
            expect(all(len(d) == 20 + 64 * 64 // 8 for n, d in files if n.endswith('.bin')), '532-byte frames: 10 + 512 + 10', 'binaire.bin layout',
                   item='frame files'),
            expect(in_manifest, 'manifest.json: author, e-mail, site and the SHA-256 of every frame', 'signed',
                   'the signature sits in the manifest; the .bin files themselves keep the bare binaire.bin layout', item='signature')]


def _lzw(min_code, data):
    """lzwEncode() of the page (variable-width GIF LZW)."""
    clear = 1 << min_code
    eoi = clear + 1
    out = bytearray()
    st = {'buf': 0, 'bits': 0, 'size': min_code + 1}

    def put(c):
        st['buf'] |= c << st['bits']
        st['bits'] += st['size']
        while st['bits'] >= 8:
            out.append(st['buf'] & 255)
            st['buf'] >>= 8
            st['bits'] -= 8
    d, nxt = {}, eoi + 1
    put(clear)
    cur = int(data[0])
    for c in data[1:].tolist():
        key = cur * clear + c
        f = d.get(key)
        if f is not None:
            cur = f
            continue
        put(cur)
        if nxt < 4096:
            d[key] = nxt
            nxt += 1
            if nxt > (1 << st['size']) and st['size'] < 12:
                st['size'] += 1
        else:
            put(clear)
            d, nxt, st['size'] = {}, eoi + 1, min_code + 1
        cur = c
    put(cur)
    put(eoi)
    while st['bits'] > 0:
        out.append(st['buf'] & 255)
        st['buf'] >>= 8
        st['bits'] -= 8
    return bytes(out)


def _gif(frames, W, H, pal, delay=6):
    b = bytearray(b'GIF89a') + struct.pack('<HH', W, H) + bytes([0x80 | (2 << 4) | 2, 0, 0])
    for c in pal:
        b += bytes(c)
    b += bytes([0x21, 0xFF, 0x0B]) + b'NETSCAPE2.0' + bytes([3, 1, 0, 0, 0])
    for fr in frames:
        b += bytes([0x21, 0xF9, 4, 0, delay & 255, delay >> 8, 0, 0, 0x2C, 0, 0, 0, 0]) + struct.pack('<HH', W, H) + bytes([0, 3])
        lz = _lzw(3, fr.reshape(-1))
        for i in range(0, len(lz), 255):
            b += bytes([len(lz[i:i + 255])]) + lz[i:i + 255]
        b += bytes([0])
    return bytes(b + bytes([0x3B]))


@claim('designer.gif', SD, 'Code comment: the GIF writer (variable-width LZW) produces files a decoder reads back exactly',
       quotes=[(P, 'Verified by decoding the produced GIF in the browser.'),
               (R, 'animated **GIF**')])
def _(ctx):
    try:
        from PIL import Image
    except ImportError:
        return SKIP('Pillow missing')
    pal = json.loads(re.search(r'const PAL=(\[\[.*?\]\]);', ctx.src(P)).group(1))
    rng = np.random.default_rng(5)
    W, H = 340, 340 + 58                         # the default recording: FIG 340 + signature bar 58
    smooth = np.zeros((H, W), np.uint8)
    smooth[:340, :340] = np.kron(kit_preset(ctx, 64)[:, :], np.ones((6, 6), np.uint8))[:340, :340]
    smooth[340:] = 5
    frames = [smooth, rng.integers(0, 8, (H, W)).astype(np.uint8)]   # the noisy frame forces dictionary resets
    data = _gif(frames, W, H, pal)
    im = Image.open(io.BytesIO(data))
    bad = 0
    lut = np.array(pal, np.uint8)
    for i, fr in enumerate(frames):
        im.seek(i)
        got = np.array(im.convert('RGB'))
        bad += int((got != lut[fr]).any(axis=2).sum())
    return expect(bad == 0 and getattr(im, 'n_frames', 0) == 2, f'{getattr(im, "n_frames", 0)} frames, {bad} pixels differ (Pillow)',
                  'read back exactly', 'a 340 × 398 figure frame and a random-colour frame', item='Pillow decode')


def apid_reconstruct(data):
    """reconstructApidStream(): try every byte of the first 4000 as record marker, keep the framed, fullest result."""
    arr = np.frombuffer(data, np.uint8)
    markers = list(dict.fromkeys(data[:4000]))
    best = None
    for mk in markers:
        pos = np.nonzero(arr == mk)[0].tolist()
        buf, npk, maxoff, i = {}, 0, -1, 0
        while True:
            j = bisect_left(pos, i)
            if j >= len(pos) or pos[j] + 9 > len(data):
                break
            i = pos[j]
            off, ln = int.from_bytes(data[i + 1:i + 5], 'big'), int.from_bytes(data[i + 5:i + 9], 'big')
            if ln <= 0 or ln > 0x4000 or i + 9 + ln > len(data):
                i += 1
                continue
            for q in range(ln):
                buf[off + q] = data[i + 9 + q]
            maxoff = max(maxoff, off + ln - 1)
            i += 9 + ln + 4
            npk += 1
        if maxoff < 0 or maxoff > 8_000_000 or not buf:
            continue
        rec = bytearray(maxoff + 1)
        for k, v in buf.items():
            rec[k] = v
        framed = rec[0] == 0xFF and rec[1] == 0xFF
        score = (1e9 if framed else 0) + npk
        if best is None or score > best[0]:
            best = (score, mk, npk, framed, bytes(rec))
    return best


@claim('designer.apid', SD, "Code comment: BatchDrake's apid_0017.bin is [marker][offset BE][len BE][payload][4 bytes] records that reassemble into the message",
       quotes=[(P, "Reassemble a raw CCSDS-style APID artifact stream (e.g. BatchDrake's apid_0017.bin): records are"),
               (P, '[marker:1][offset:4 BE][len:4 BE][payload:len][crc:4]; place each payload at its offset.')])
def _(ctx):
    path = ctx.raw / 'APID_Streams' / 'artifacts' / 'APID' / 'apid_0017.bin'
    if not path.exists():
        return SKIP(f'{path} not found')
    data = path.read_bytes()
    recs, i = [], 0
    while i + 9 <= len(data):
        ln = int.from_bytes(data[i + 5:i + 9], 'big')
        recs.append((data[i], int.from_bytes(data[i + 1:i + 5], 'big'), ln, data[i + 9:i + 9 + ln], data[i + 9 + ln:i + 13 + ln]))
        i += 13 + ln
    buf = bytearray(max(o + n for _, o, n, _, _ in recs))
    for _, o, n, p, _ in recs:
        buf[o:o + n] = p
    crc = sum(zlib.crc32(p) == int.from_bytes(c, 'big') or zlib.crc32(bytes([m]) + o.to_bytes(4, 'big') + n.to_bytes(4, 'big') + p) == int.from_bytes(c, 'big')
              for m, o, n, p, c in recs)
    best = apid_reconstruct(data)
    msg = ctx.message()
    return [expect(i == len(data) and len({r[0] for r in recs}) == 1, f'{len(recs)} records, marker 0x{recs[0][0]:02x}, {i} of {len(data)} bytes used',
                   'the whole file', item='record format'),
            expect(bytes(buf) == msg, f'{len(buf)} bytes, ' + ('= binaire.bin' if bytes(buf) == msg else 'differs'), 'binaire.bin', item='payloads at their offsets'),
            expect(best is not None and best[3] and best[4] == msg, f'marker 0x{best[1]:02x}, {best[2]} packets, framed {best[3]}' if best else None,
                   'the 8212-byte frame', "the page's marker auto-detection", item='page importer'),
            INFO(f'the 4 trailing bytes are not a zlib CRC-32 of the payload or of the record ({crc} of {len(recs)} match); the importer skips them',
                 item='crc field')]


@claim('designer.gpu', SD, 'Code comment: the WebGPU stepper is bit-for-bit identical to the CPU step, proven in _gpu_stepper_test.html',
       quotes=[(P, 'Bit-for-bit identical to step(g,off,table,n) for ANY 16-entry table — proven against the JS'),
               (P, 'reference (forward/backward/round-trip, CW+Critters, N 64..2048, zero diffs) in _gpu_stepper_test.html.')])
def _(ctx):
    src = ctx.src(P)
    w = src[src.index('const WGSL = `'):src.index('}`;')]
    same = all(s in w for s in ('let y0 = (by + off) % N; let x0 = (bx + off) % N;', 'let y1 = (y0 + 1u) % N;  let x1 = (x0 + 1u) % N;',
                                'let s = inp[ia] | (inp[ib] << 1u) | (inp[ic] << 2u) | (inp[id] << 3u);'))
    return INFO(f'_gpu_stepper_test.html in the repository: {ctx.path("_gpu_stepper_test.html").exists()}; the WGSL kernel, read as code, '
                f'indexes blocks and packs states as the CPU step does: {same}. No GPU is run here, so bit identity is not tested.')


@claim('designer.viewer', SD, 'The standalone viewer (asis-webgpu.html) is not in the repository and its three buttons are hidden',
       quotes=[(P, 'The standalone full-screen viewer that reads this hand-off (asis-webgpu.html) is not in the repository,'),
               (R, 'The hand-off to a standalone full-screen viewer is switched off: that page (`asis-webgpu.html`) is not in this repository.')])
def _(ctx):
    src = ctx.src(P)
    hidden = 'const VIEWER=null;' in src and "[$('condPop2'), $('loadPop'), document.querySelector('.exbtns button[data-x=\"gpu\"]')]" in src
    try:
        log = subprocess.run(['git', '-C', str(ctx.repo), 'log', '--all', '--format=%h', '--', 'asis-webgpu.html'],
                             capture_output=True, text=True, timeout=20).stdout.split()
        hist = f'{len(log)} commits touch it in the git history'
    except Exception as e:                      # git missing: report, do not fail
        log, hist = [], f'git history not read ({type(e).__name__})'
    return [expect(not ctx.path('asis-webgpu.html').exists() and not log, hist, 'absent', item='asis-webgpu.html'),
            expect(hidden, 'VIEWER = null hides the three viewer buttons' if hidden else 'not found', 'hidden', item='buttons')]


@claim('designer.readme-controls', SD, 'README: the controls and exports it lists for the designer are on the page',
       quotes=[(R, 'grid size (64–4096), dithering (Bayer4/Bayer8/Floyd–Steinberg/ Atkinson/Otsu), rule picker, **Encode & verify ▸**, condensation-timeline replay.'),
               (R, '`.bin` (transmittable), PNG, JSON (with provenance), animated **GIF**, **WebM** video, **ZIP** of frame `.bin`s.'),
               (R, 'Message design studio (.bin/PNG/JSON/GIF/WebM/ZIP)')])
def _(ctx):
    src = ctx.src(P)
    need = {'grids 64–4096': '[64,128,256,512,1024,2048,4096]', 'Bayer4': 'data-d="bayer4"', 'Bayer8': 'data-d="bayer8"',
            'Floyd–Steinberg': 'data-d="floyd"', 'Atkinson': 'data-d="atkinson"', 'Otsu': 'auto · Otsu', 'rule picker': 'id="rules"',
            'Encode & verify': 'Encode &amp; verify ▸', 'timeline replay': 'id="condScrub"', '.bin': 'data-x="bin"', 'PNG': 'data-x="png"',
            'JSON': 'data-x="json"', 'JSON provenance': 'signature:{author:SIG.author', 'GIF': 'id="recGif"', 'WebM': 'id="recWebm"',
            'ZIP of frame .bins': "downloadZip(files,"}
    missing = [k for k, s in need.items() if s not in src]
    return expect(not missing, f'{len(need) - len(missing)} of {len(need)} found', 'all present', f'missing: {missing}' if missing else '')


@claim('designer.timing', SD, 'Browser timings and GPU stepping (a few seconds, tens of seconds at 1024–2048, .webm lighter than .gif)',
       quotes=[(P, 'For big resolutions or many frames, .webm is far lighter & faster than .gif'),
               (P, 'the receiver\'s view, GPU-stepped.')])
def _(ctx):
    return SKIP('browser-dependent (WebGPU, MediaRecorder, run time); the page is not run here')


# ====================================================================== zero-water page
def _kit_parts(ctx):
    """The five molecules drawn in the decode, as one RDKit molecule with explicit hydrogens, and their acid and amine groups."""
    def build():
        if ctx.rd() is None:
            return None
        from rdkit import Chem
        from .core import mol_from_picture
        pic = ctx.picture()
        order = ['Abu', 'Nva', 'mAsp', 'Dab', 'Nle']
        kit, offs, owner = None, {}, {}
        for name in order:
            m = mol_from_picture(pic, name)
            offs[name] = 0 if kit is None else kit.GetNumAtoms()
            for i in range(m.GetNumAtoms()):
                owner[offs[name] + i] = name
            kit = m if kit is None else Chem.CombineMols(kit, m)
        Chem.SanitizeMol(kit)
        cooh = [(c, o, h) for c, _, o, h in kit.GetSubstructMatches(Chem.MolFromSmarts('[CX3](=O)[OX2][#1]'))]
        amines = []
        for (n,) in kit.GetSubstructMatches(Chem.MolFromSmarts('[NX3;!$(NC=O)]')):
            hs = [a.GetIdx() for a in kit.GetAtomWithIdx(n).GetNeighbors() if a.GetAtomicNum() == 1]
            if hs:
                amines.append((n, hs[0]))
        alpha = {}
        for nn, h1, h2, ca, c, o2, oh, ho in kit.GetSubstructMatches(Chem.MolFromSmarts('[NX3]([#1])([#1])[CX4][CX3](=O)[OX2][#1]')):
            alpha[owner[ca]] = {'N': nn, 'NH': h1, 'C': c, 'OH': oh, 'HO': ho}
        return {'kit': kit, 'cooh': cooh, 'amines': amines, 'alpha': alpha, 'owner': owner, 'order': order}
    return ctx.data('zw.kit', build)


def _assemble(kit, bonds):
    """bonds: [(carboxyl C, hydroxyl O, its H, amine N, one H of N)]: form each amide, drop the water."""
    from rdkit import Chem
    rw = Chem.RWMol(kit)
    drop = []
    for c, o, h, n, hn in bonds:
        rw.AddBond(c, n, Chem.BondType.SINGLE)
        drop += [o, h, hn]
    for i in sorted(drop, reverse=True):
        rw.RemoveAtom(i)
    m = rw.GetMol()
    Chem.SanitizeMol(m)
    return m


def _composition(m):
    from rdkit import Chem
    cnt = {'C': 0, 'H': 0, 'N': 0, 'O': 0}
    for a in m.GetAtoms():
        cnt[a.GetSymbol()] += 1
    return {**cnt, 'heavy': m.GetNumHeavyAtoms(), 'comp': len(Chem.GetMolFrags(m))}


def assemblies(ctx):
    """Every amide assembly of the kit: any pairing of the 6 carboxyls with the 6 amines (lactams and rings included)."""
    def build():
        k = _kit_parts(ctx)
        if k is None:
            return None
        rows = {}
        n = 0
        for w in range(0, 7):
            for A in itertools.combinations(range(len(k['cooh'])), w):
                for B in itertools.permutations(range(len(k['amines'])), w):
                    m = _assemble(k['kit'], [k['cooh'][a] + k['amines'][b] for a, b in zip(A, B)])
                    c = _composition(m)
                    key = (w, c['C'], c['N'], c['O'], c['H'], c['heavy'])
                    rows.setdefault(key, set()).add(c['comp'])
                    n += 1
        return {'n': n, 'rows': rows, 'groups': (len(k['cooh']), len(k['amines']))}
    return ctx.data('zw.assemblies', build)


@claim('zerowater.kit', SZ, 'The message: five free monomers, C₂₄N₆O₁₂ with 52 H, 42 heavy atoms, no water released',
       quotes=[(Z, 'C₂₄N₆O₁₂ · 52 H · 42 heavy atoms · 5 free monomers'),
               (Z, 'THE MESSAGE — decoded kit · 0 water'),
               (Z, 'The five free monomers (')])
def _(ctx):
    pic = ctx.picture()
    tot = {'C': 0, 'H': 0, 'N': 0, 'O': 0}
    for m in pic['molecules']:
        for e in tot:
            tot[e] += m['count'][e]
    return [expect_eq((tot['C'], tot['N'], tot['O'], tot['H']), (24, 6, 12, 52), note='summed over the molecules of the drawing', item='C, N, O, H'),
            expect_eq(tot['C'] + tot['N'] + tot['O'], 42, item='heavy atoms'),
            expect_eq(len(pic['molecules']), 5, note=', '.join(f"{m['name']} {m['formula']}" for m in pic['molecules']), item='separate molecules')]


@claim('zerowater.condensation', SZ, 'Each amide bond is one condensation: −1 O, −2 H, −1 heavy atom, for every possible assembly',
       quotes=[(Z, 'Peptide-bond formation is a condensation that removes one water per bond'),
               (Z, 'each amide bond'), (Z, '= 1 condensation'), (Z, '−1 O · −2 H'),
               (Z, 'each bond is a condensation: -1 O, -2 H, heavy -1'),
               (R, 'Peptide bonds are condensations (−1 O, −2 H each).')])
def _(ctx):
    a = assemblies(ctx)
    if a is None:
        return SKIP('RDKit missing')
    bad = [k for k in a['rows'] if k[1:] != (24, 6, 12 - k[0], 52 - 2 * k[0], 42 - k[0])]
    return expect(not bad, f"{a['n']} assemblies (every pairing of {a['groups'][0]} carboxyls with {a['groups'][1]} amines, 0 to 6 bonds) built "
                  f"with RDKit: O = 12 − w, H = 52 − 2w, heavy = 42 − w, C and N unchanged", '−1 O, −2 H per bond',
                  f'counter-examples: {bad}' if bad else 'lactams, diketopiperazines and side-chain links included')


@claim('zerowater.unique-max', SZ, 'The kit is the unique maximum-composition state; every assembly is ≥ 1 water away and loses O and H monotonically',
       quotes=[(Z, 'The decoded kit is the unique maximum-composition state; every assembly is ≥1 water away'),
               (Z, 'every assembly of the five monomers is at least one water away, drawn as a staircase.'),
               (Z, 'lies at least one water away and monotonically loses O and H'),
               (Z, 'hold the maximum oxygen and hydrogen of any reading'),
               (R, 'the kit as the maximum-composition fixed point, every assembly ≥ 1 water away, drawn as a staircase.'),
               (R, 'the free kit, the zero-water maximum-composition fixed point.'),
               (R, '(12 O / 52 H intact vs 8 O / 44 H for a linear pentapeptide). The kit is the zero-water maximum-composition fixed point.')])
def _(ctx):
    a = assemblies(ctx)
    if a is None:
        return SKIP('RDKit missing')
    top = [k for k in a['rows'] if k[3] == 12 and k[4] == 52]
    by_w = {}
    for k in a['rows']:
        by_w.setdefault(k[0], set()).add((k[3], k[4]))
    mono = all(len(by_w[w]) == 1 for w in by_w) and all(max(by_w[w + 1])[0] < min(by_w[w])[0] and max(by_w[w + 1])[1] < min(by_w[w])[1]
                                                      for w in range(max(by_w)))
    return [expect(top == [(0, 24, 6, 12, 52, 42)] and a['rows'][top[0]] == {5}, {'states with 12 O and 52 H': [f'{k[0]} bonds' for k in top]},
                   'only the free kit', item='unique maximum'),
            expect(mono, {w: sorted(v)[0] for w, v in sorted(by_w.items())}, 'strictly decreasing O and H',
                   '(O, H) for 0 … 6 amide bonds; six bonds (two rings) are possible too', item='monotone loss')]


@claim('zerowater.staircase', SZ, 'Staircase: 1, 2, 3 bonds leave 4, 3, 2 molecules; the linear pentapeptide (4) is O₈H₄₄, the cyclic (5) O₇H₄₂, one molecule',
       quotes=[(Z, "'1 bond · 4 molecules','2 bonds · 3 molecules','3 bonds · 2 molecules','linear pentapeptide','cyclic pentapeptide'"),
               (Z, 'O:12-w, H:52-2*w, heavy:42-w'),
               (Z, 'comp: w>=4?1:5-w'),
               (Z, 'partial (1–3 bonds), linear (4), or cyclic (5)'),
               (Z, 'components (5 free parts → 1 assembled molecule)'),
               (Z, 'water molecules released during assembly'),
               (Z, '+1 H₂O')])
def _(ctx):
    k = _kit_parts(ctx)
    if k is None:
        return SKIP('RDKit missing')
    from rdkit.Chem.rdMolDescriptors import CalcMolFormula
    al, order = k['alpha'], k['order']             # chain along the six points: Abu–Nva–mAsp–Dab–Nle, alpha groups
    links = [(al[a]['C'], al[a]['OH'], al[a]['HO'], al[b]['N'], al[b]['NH']) for a, b in zip(order, order[1:])]
    links.append((al[order[-1]]['C'], al[order[-1]]['OH'], al[order[-1]]['HO'], al[order[0]]['N'], al[order[0]]['NH']))
    out = []
    for w in range(0, 6):
        m = _assemble(k['kit'], links[:w])
        c = _composition(m)
        exp = (12 - w, 52 - 2 * w, 42 - w, 1 if w >= 4 else 5 - w)
        out.append(expect_eq((c['O'], c['H'], c['heavy'], c['comp']), exp, note=CalcMolFormula(m) if w >= 4 else '',
                             item=f'{w} bond(s): O, H, heavy, molecules'))
    return out


@claim('zerowater.points', SZ, 'The six decoded points mark which molecules would be linked: four pairs, a chain through all five',
       quotes=[(Z, 'The six decoded points mark'),
               (Z, 'which molecules would be linked;')])
def _(ctx):
    gaps = ctx.picture()['gaps']
    pairs = [g.split('-') for g in gaps]
    deg = {}
    for a, b in pairs:
        deg[a] = deg.get(a, 0) + 1
        deg[b] = deg.get(b, 0) + 1
    path = len(pairs) == 4 and len(deg) == 5 and sorted(deg.values()) == [1, 1, 2, 2, 2]
    return expect(path and sum(gaps.values()) == 6, gaps, 'pairs to link', 'four linked pairs forming one open chain = the 4-bond linear node')


@claim('zerowater.exports', SZ, 'README: the figure exports PNG and SVG, the SVG with an embedded provenance comment',
       quotes=[(R, 'PNG and **SVG** (vector, with embedded provenance comment).'),
               (R, 'Zero-water fixed-point figure (PNG/SVG)')])
def _(ctx):
    src = ctx.src(Z)
    ok = all(s in src for s in ('id="png">Export PNG', 'id="svg">Export SVG (vector)', 'document.createComment(',
                                '${SIG.author} · ${SIG.role} <${SIG.email}> | ${SIG.site}'))
    return expect(ok, 'PNG and SVG buttons; the SVG gets a comment with author, e-mail and site' if ok else 'not found', 'as described')
