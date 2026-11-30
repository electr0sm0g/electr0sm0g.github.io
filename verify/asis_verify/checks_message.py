"""The transmitted file, its frame and the automaton: claims of index.html, README.md, asis-proofs.js and
asis-stereo.js, recomputed from binaire.bin."""
import base64
import hashlib
import re

import numpy as np

from .core import (FAIL, INFO, PASS, WARN, N, Result, claim, components8, expect, expect_close, expect_eq,
                   expect_rounds_to, footer_runs, label8, noise, scan, step)

S = 'Message and decode'


def isprime(n):
    return n > 1 and all(n % p for p in range(2, int(n ** 0.5) + 1))


def census(img):
    _, _, sz = label8(img)
    u, c = np.unique(sz, return_counts=True)
    return {int(a): int(b) for a, b in zip(u, c)}


@claim('msg.frame', S, 'A 10-byte header, a 65 536-bit (256 × 256) body and a 10-byte footer: 8212 bytes',
       quotes=[('index.html', 'The message is a 10-byte header, a 65 536-bit body (256×256), and a 10-byte footer.'),
               ('README.md', '`binaire.bin` — 8212 bytes. The 8192 central bytes are the real 256×256 message (MSB-first)'),
               ('asis-stereo.html', 'Everything below is recomputed in your browser from the 8212 transmitted bytes.')])
def _(ctx):
    raw = ctx.message()
    return [expect_eq(len(raw), 8212, item='file size'),
            expect_eq(len(raw) - 20, 8192, item='body bytes once 10 + 10 are removed'),
            expect_eq((len(raw) - 20) * 8, 256 * 256, item='body bits = 256 × 256')]


@claim('msg.square', S, '65 536 = 2¹⁶ = 256 × 256, while 1679 = 23 × 73 admits a single frame',
       quotes=[('index.html', "where Arecibo's 1679 = 23×73 left only one possible frame"),
               ('index.html', 'The bit count invites a square: 65 536 = 2¹⁶ = 256×256'),
               ('README.md', "The body is 65 536 = 2¹⁶ = 256 × 256 bits, the obvious square"),
               ('README.md', "(where Arecibo's 1679 = 23 × 73 left only one possible frame)")])
def _(ctx):
    facs = [(a, 1679 // a) for a in range(2, 41) if 1679 % a == 0]
    squares = [a for a in range(2, 65537) if a * a == 65536]
    return [expect_eq(2 ** 16, 65536, item='2^16'),
            expect_eq(squares, [256], item='the only square frame of 65 536 bits'),
            expect(facs == [(23, 73)] and isprime(23) and isprime(73), facs, '23 × 73, both prime',
                   'one rectangle (and its transpose)', item='1679')]


@claim('msg.not-bitmap', S, 'Read directly, the body is scattered noise, not a direct bitmap',
       quotes=[('index.html', 'Read directly, though, the 256×256 body is scattered noise: it is not a direct bitmap'),
               ('README.md', 'but read directly it is scattered noise: not a direct bitmap')])
def _(ctx):
    c0 = census(ctx.seed())
    alphabet = {1, 3, 6, 7, 8}
    odd = {k: v for k, v in c0.items() if k not in alphabet}
    return expect(bool(odd) and c0 != census(ctx.decoded()), f'generation 0 census {c0}',
                  'not the drawing', f'generation 0 has {sum(odd.values())} components of sizes outside {{1, 3, 6, 7, 8}}')


@claim('msg.header-bytes', S, 'Header ff ff 06 90 28 41 44 88 44 88, footer f8 3e 00 00 00 00 00 00 0f ff',
       quotes=[('README.md', 'Header = `ff ff 06 90 28 41 44 88 44 88`'),
               ('README.md', 'Footer = `f8 3e 00 00 00 00 00 00 0f ff`')])
def _(ctx):
    f = ctx.frame()
    d = ctx.embedded_json('index.html')
    return [expect_eq(f['header'].hex(' '), 'ff ff 06 90 28 41 44 88 44 88', item='header'),
            expect_eq(f['footer'].hex(' '), 'f8 3e 00 00 00 00 00 00 0f ff', item='footer'),
            expect_eq((d['header_hex'], d['footer_hex']), (f['header'].hex(' '), f['footer'].hex(' ')),
                      item='the home page data embeds the same bytes')]


@claim('msg.header-rule', S, 'After the ff ff fiducial, four 16-bit words are four successive 4×4 Margolus states',
       quotes=[('README.md', 'A 10-byte header is a *worked example of the rule* —'), ('README.md', 'four successive 4×4 Margolus states; the footer encodes the iteration count in run-lengths'), ('index.html', 'The header is a FFFF fiducial followed by four 16-bit words that are, remarkably, four successive states of a 4×4 Margolus grid'),
               ('index.html', 'four 4×4 states, each one Margolus step from the last'),
               ('README.md', 'four 16-bit words that are four successive 4×4 Margolus states')])
def _(ctx):
    h = ctx.frame()['header']
    bits = np.unpackbits(np.frombuffer(h[2:], dtype=np.uint8))
    states = [bits[16 * s:16 * s + 16].reshape(4, 4) for s in range(4)]
    words = ['%04x' % int.from_bytes(h[2 + 2 * s:4 + 2 * s], 'big') for s in range(4)]
    chain = [bool((step(states[s], s) == states[s + 1]).all()) for s in range(3)]
    other = [bool((step(states[s], s + 1) == states[s + 1]).all()) for s in range(3)]
    moving = [bool((states[s] != states[s + 1]).any()) for s in range(3)]
    note = (f'words {words}; generation t = 0, 1, 2 maps each state to the next: {chain}; '
            f'with the other partition phase: {other}; the last step leaves 0x{words[3]} unchanged: {not moving[2]}')
    return [expect(all(chain), chain, 'each one Margolus step from the last', note, item='rule on the 4 × 4 torus'),
            expect(h[:2] == b'\xff\xff', h[:2].hex(), 'ffff', item='fiducial')]


@claim('msg.footer', S, 'The footer run lengths 5, 5, 5, 53 multiply to 6625',
       quotes=[('index.html', 'The footer encodes the iteration count in run-lengths'),
               ('README.md', 'run-lengths 5 · 5 · 5 · 53 = **6625**, the iteration'),
               ('asis-stereo.js', 'footer run lengths 5, 5, 5, 53, 12 give 5 x 5 x 5 x 53 = 6625 generations')])
def _(ctx):
    runs = footer_runs(ctx.frame()['footer'])
    return [expect_eq(runs, [5, 5, 5, 53, 12], item='run lengths'),
            expect_eq(runs[0] * runs[1] * runs[2] * runs[3], 6625, item='product of the first four')]


@claim('msg.rule', S, 'The stated rule (clockwise single rotation, partition offset t & 1) yields the published image at 6625',
       quotes=[('README.md', 'reversible Margolus block automaton, single-rotation clockwise; block offset flips'),
               ('README.md', 'a 2×2 block rotates iff its active-pixel count is exactly 1'),
               ('README.md', '`image_decodee_t6625.png` — the decoded bit-plane image at generation 6625.')])
def _(ctx):
    from PIL import Image
    png = np.array(Image.open(ctx.path('image_decodee_t6625.png')).convert('L'))
    s = png.shape[0] // N
    blocks = png.reshape(N, s, N, s)
    uniform = bool((blocks.min(axis=(1, 3)) == blocks.max(axis=(1, 3))).all())
    img = (blocks[:, 0, :, 0] > 127).astype(np.uint8)
    dec = ctx.decoded()
    diff = int((img != dec).sum())
    # control: the counter-clockwise rule (the inverse) run forward does not give the image
    g = ctx.seed()
    for t in range(6625):
        g = step(g, t, inverse=True)
    ctrl = int((g != img).sum())
    return [expect(uniform and diff == 0, f'{diff} of 65 536 pixels differ', 'identical',
                   f'PNG {png.shape[0]} px = {s}× upscale of 256 × 256', item='clockwise rule, 6625 steps'),
            expect(ctrl > 0, f'{ctrl} pixels differ', 'different', 'control: counter-clockwise rule', item='control')]


@claim('msg.conservation', S, '625 active pixels, conserved at every generation (0 to 6625)',
       quotes=[('README.md', '**Conservation:** 625 active pixels, conserved at every generation.'),
               ('index.html', 'Run forward 6625 steps, the 625 active pixels condense'),
               ('asis-stereo.js', '625 pixels before and after the 6625 generations')])
def _(ctx):
    g, pops = ctx.seed(), set()
    for t in range(6626):
        pops.add(int(g.sum()))
        if t < 6625:
            g = step(g, t)
    return expect(pops == {625}, sorted(pops), 625)


@claim('msg.roundtrip', S, '6625 steps forward then 6625 back with the inverse rule return the seed bit for bit',
       quotes=[('index.html', 'body SHA-256'), ('README.md', 'compared with the seed bit for bit and through the SHA-256 of'), ('README.md', 'forward 6625 then backward 6625 (the same blocks, rotated counter-clockwise)'),
               ('index.html', 'the automaton runs 6625 generations forward, then 6625 back with the inverse rule'),
               ('index.html', 'The reconstruction of the pixel pattern is exact and machine-verified (a SHA-256 round-trip).')])
def _(ctx):
    g = ctx.decoded()
    for t in range(6624, -1, -1):
        g = step(g, t, inverse=True)
    seed = ctx.seed()
    diff = int((g != seed).sum())
    h0 = hashlib.sha256(np.packbits(seed).tobytes()).hexdigest()
    h1 = hashlib.sha256(np.packbits(g).tobytes()).hexdigest()
    return [expect(diff == 0, f'{diff} bits differ', 0, item='bits'),
            expect(h0 == h1 and h0 == hashlib.sha256(ctx.frame()['body']).hexdigest(), h1[:16] + '…', h0[:16] + '…',
                   item='SHA-256 of the body before and after')]


@claim('msg.sha256', S, 'SHA-256 of the file 3239ac27…7c589984, of the 8192-byte body 2efe68c4…5a149034',
       quotes=[('index.html', '8 192-byte body; the 8 212-byte file (with header and footer) hashes to'), ('asis-stereo.html', 'SHA-256 of the 8212 bytes'), ('README.md', 'SHA-256 of the file `3239ac27…7c589984`; of the 8192-byte body `2efe68c4…5a149034`'),
               ('asis-stereo.js', "const SHA256 = '3239ac27d714bc4490959027e1e6adde51b091c7b0cfda5270ec80d47c589984'")])
def _(ctx):
    hf = hashlib.sha256(ctx.message()).hexdigest()
    hb = hashlib.sha256(ctx.frame()['body']).hexdigest()
    return [expect(hf.startswith('3239ac27') and hf.endswith('7c589984'), hf, '3239ac27…7c589984', item='file'),
            expect(hb.startswith('2efe68c4') and hb.endswith('5a149034'), hb, '2efe68c4…5a149034', item='body'),
            expect_eq(hf, '3239ac27d714bc4490959027e1e6adde51b091c7b0cfda5270ec80d47c589984', item='asis-stereo.js constant')]


@claim('msg.embedded', S, 'asis-proofs.js embeds the 8212-byte file the live cards recompute from',
       quotes=[('asis-stereo.html', 'binaire.bin on this server is the embedded message, byte for byte'), ('index.html', 'recomputed in your browser from the embedded 8 212-byte file'),
               ('README.md', 'Embeds `binaire.bin` as base64 + the exact CA stepper and its inverse')])
def _(ctx):
    m = re.search(r'const B64\s*=\s*"([A-Za-z0-9+/=]+)"', ctx.src('asis-proofs.js'))
    if not m:
        return FAIL(note='no base64 payload found in asis-proofs.js')
    b = base64.b64decode(m.group(1))
    return expect(b == ctx.message(), f'{len(b)} bytes, ' + ('identical' if b == ctx.message() else 'different'),
                  'binaire.bin (8212 bytes)')


@claim('msg.orientation', S, 'The first full 2×2 block of the image is at row 40, column 65 = header bytes 5 and 6; only one of 8 orientations matches',
       quotes=[('asis-stereo.js', 'orientation: first full 2x2 block at row 40, column 65 = header bytes 5 and 6'),
               ('asis-stereo.js', 'of the 8 orientations of the raster, only the published one puts that block at header bytes 5 and 6')])
def _(ctx):
    img, raw = ctx.decoded(), ctx.message()

    def first_block(a):
        full = a[:-1, :-1] & a[1:, :-1] & a[:-1, 1:] & a[1:, 1:]
        ys, xs = np.nonzero(full)
        return (int(ys[0]), int(xs[0])) if len(ys) else None
    views = [img, img.T, img[:, ::-1], img[::-1, :], np.rot90(img, 1), img[::-1, ::-1], np.rot90(img, -1), img[::-1, ::-1].T]
    firsts = [first_block(v) for v in views]
    match = [f for f in firsts if f == (raw[4], raw[5])]
    return [expect_eq(first_block(img), (40, 65), item='first full block (row, column)'),
            expect_eq((raw[4], raw[5]), (40, 65), item='header bytes 5 and 6'),
            expect_eq(len(match), 1, note=f'first blocks of the 8 views: {firsts}', item='orientations that match')]


@claim('msg.census', S, 'Component census at 6625: {1: 58, 3: 95, 6: 24, 7: 6, 8: 12} = 195 components, 625 pixels',
       quotes=[('README.md', '**{1: 58, 3: 95, 6: 24, 7: 6, 8: 12}** = 195 components, 625 pixels; size alphabet {1,3,6,7,8}.'),
               ('index.html', 'a clean alphabet {1, 3, 6, 7, 8}'),
               ('index.html', 'census {1:58, 3:95, 6:24, 7:6, 8:12}'),
               ('asis-stereo.js', 'component census {1: 58, 3: 95, 6: 24, 7: 6, 8: 12}')])
def _(ctx):
    c = census(ctx.decoded())
    d = ctx.embedded_json('index.html')['census_hist']
    return [expect_eq(c, {1: 58, 3: 95, 6: 24, 7: 6, 8: 12}, item='census'),
            expect_eq((sum(c.values()), sum(k * v for k, v in c.items())), (195, 625), item='components, pixels'),
            expect_eq({int(k): v for k, v in d.items()}, c, item='home page data census_hist')]


@claim('msg.heavy-mass', S, 'Heavy mass 282 = pixels in blobs of 6 to 8 px (24·6 + 6·7 + 12·8)',
       quotes=[('README.md', '"Heavy mass 282" = the heavy-blob **pixel** count (24·6 + 6·7 + 12·8), not a molecular weight.'),
               ('index.html', 'heavy mass 282')])
def _(ctx):
    _, _, sz = label8(ctx.decoded())
    m = int(sz[(sz >= 6) & (sz <= 8)].sum())
    return [expect_eq(m, 282, item='mass'), expect_eq(24 * 6 + 6 * 7 + 12 * 8, 282, item='24·6 + 6·7 + 12·8'),
            expect_eq(ctx.embedded_json('index.html')['mass_star'], m, item='home page data mass_star')]


@claim('msg.heavy-mass-curve', S, 'Heavy mass stays near 57 px until ~6000, passes half its rise at 6377, ~80 % of the rise in the last 625 generations',
       quotes=[('index.html', 'heavy-atom mass (pixels in blobs of 6 to 8 px) stays near its starting 57 px until about generation 6000, first passes half of its rise at generation 6377 and reaches 282 px only at 6625'),
               ('index.html', 'about 80 % of the rise comes in the final 625 generations')], cost='slow')
def _(ctx):
    m = scan(ctx)['mass68']
    m0, top = int(m[0]), int(m[6625])
    half = m0 + 0.5 * (top - m0)
    first_half = int(np.nonzero(m >= half)[0][0])
    share = (top - m[6000]) / (top - m0)
    early = m[:6001]
    return [expect_eq((m0, top), (57, 282), item='start and end'),
            expect_eq(first_half, 6377, note=f'threshold {half} px', item='first passes half of the rise'),
            expect_rounds_to(100 * share, '80', note='share of the rise after generation 6000', item='final 625 generations'),
            expect(np.percentile(early, 95) < m0 + 0.25 * (top - m0), f'mean {early.mean():.1f}, 95th percentile {np.percentile(early, 95):.0f}, max {early.max()} px',
                   'near 57 px', item='stays near its start until about 6000')]


@claim('msg.clock', S, 'A compression proxy has a unique global minimum at exactly 6625 over 20 000 generations: 611 B',
       quotes=[('index.html', 'a minimum-description-length / compression proxy has a unique global minimum at exactly generation 6625'),
               ('index.html', 'zlib-compressed size over 20 000 generations min 611 B @ 6625'),
               ('index.html', 'blind-clock minimum 611 B @ 6625'),
               ('README.md', 'A compression / minimum-description-length proxy has a global minimum')], cost='slow')
def _(ctx):
    s = scan(ctx)
    out = []
    for key, label in (('zlib9', 'zlib level 9, MSB-first'), ('gzip9', 'gzip level 9'), ('zlib9_lsb', 'zlib level 9, LSB-first')):
        z = s[key]
        am = int(np.argmin(z))
        out.append(expect(am == 6625 and int((z == z.min()).sum()) == 1, f'argmin {am}, min {int(z.min())} B, unique {int((z == z.min()).sum()) == 1}',
                          '6625, unique', item=label))
    out.append(expect_eq(int(s['zlib9'][6625]), 611, item='zlib size at 6625'))
    d = ctx.embedded_json('index.html')
    out.append(expect_eq((d['clock_star'], d['clock_min']), (6625, int(s['zlib9'][6625])), item='home page data clock_star, clock_min'))
    return out


@claim('msg.clock-curve', S, 'The compression curve drawn on the home page is the recomputed one',
       quotes=[('index.html', 'The curves and tables on this page are drawn from data embedded in it, computed offline from the same bytes.')],
       cost='slow')
def _(ctx):
    d = ctx.embedded_json('index.html')['clock']
    z = scan(ctx)['zlib9']
    pts = [(int(p[0]), int(p[1])) if isinstance(p, (list, tuple)) else (int(p['g']), int(p['s'])) for p in d]
    bad = [(g, v, int(z[g])) for g, v in pts if 0 <= g < len(z) and int(z[g]) != v]
    gs = [g for g, _ in pts]
    return expect(not bad, f'{len(pts) - len(bad)} of {len(pts)} points equal (generations {min(gs)}–{max(gs)})',
                  'zlib-9 size per generation', f'first differences {bad[:4]}' if bad else '')


@claim('msg.noise', S, 'One bit flip at generation 0 costs ~a quarter of the heavy atoms (76 % over 40 trials), eight leave 27 %; at depth 100 recovery stays above 95 %',
       quotes=[('index.html', 'bit-flips at generation 0'), ('index.html', 'depth 100 (hardened)'), ('index.html', 'depth 6625 (original)'), ('index.html', 'costs on average a quarter of the heavy atoms (76 % recovered over 40 trials); eight flips leave 27 %'),
               ('index.html', 'decoding the same target at a depth of 100 instead of 6625 keeps composition recovery above 95 %'),
               ('index.html', 'noise-robustness curves')], cost='slow')
def _(ctx):
    """The home page plots the same experiment as the analysis page's Noise tab. Each plotted point (a 40-trial mean)
    is tested against a large reference (252 trials at depth 6625, 1008 at depth 100) by resampling 40-trial means:
    the per-trial recoveries are far from normal, so a normal test would misfire."""
    from . import checks_analysis as A
    d = ctx.embedded_json('index.html')['noise']
    nz = A._nz(ctx)
    out = [expect(all(d[k] == nz[k] for k in ('deep', 'shallow', 'flips', 'trials', 'deep_depth', 'shallow_depth')),
                  'identical', 'the analysis page Noise data', item='same experiment as the analysis page')]
    mc = A._mc(ctx)['levels']
    tests = 2 * sum(1 for f in d['flips'] if f)
    for key, depth in (('deep', d['deep_depth']), ('shallow', d['shallow_depth'])):
        for f in d['flips']:
            site = d[key][str(f)]
            if f == 0:
                out.append(expect(site == 1.0, 1.0, site, 'no flip: the decode is exact', item=f'{key} 0 flips'))
                continue
            ref = mc[depth][f]
            boot = A._boot40(ref['comp'], 31 * depth + f)
            pv = A._p_two_sided(boot, site)
            st = 'PASS' if pv >= 0.01 else 'WARN' if pv >= 0.01 / tests else 'FAIL'
            out.append(Result(st, round(ref['mean'], 4), round(site, 4),
                              f'expected from {ref["n"]} trials; two-sided p = {pv:.4f} for a 40-trial mean'
                              + (f' (below 0.01, above the family-wise {0.01 / tests:.4f} for {tests} points)' if st == 'WARN' else ''),
                              f'{key} depth {depth}, {f} flips'))
    one, eight = mc[d['deep_depth']][1], mc[d['deep_depth']][8]
    for f, ref, txt in ((1, one, '76 %'), (8, eight, '27 %')):
        lo, hi = np.percentile(A._boot40(ref['comp'], 77 + f), [0.5, 99.5])
        shown = round(d['deep'][str(f)] * 100)
        out.append(expect(lo - 0.005 <= shown / 100 <= hi + 0.005 and f'{shown} %' == txt, f'{100 * ref["mean"]:.1f} % expected', txt,
                          f'a 40-trial mean falls in [{100 * lo:.0f}, {100 * hi:.0f}] % 99 % of the time', item=f'text: {f} flip(s)'))
    q = 1 - one['mean']
    out.append(Result('PASS' if abs(q - 0.25) <= 1.96 * one['se'] else 'WARN', f'{100 * q:.1f} % of the heavy atoms lost on average', 'a quarter',
                      'expected loss for one flip from the reference trials; "a quarter" is loose (closer to a fifth)' if abs(q - 0.25) > 1.96 * one['se'] else '',
                      item='text: a quarter'))
    worst = min(mc[d['shallow_depth']][f]['mean'] for f in d['flips'] if f)
    out.append(expect(worst > 0.95 and min(d['shallow'][str(f)] for f in d['flips']) > 0.95, round(worst, 4), '> 95 %', item='text: depth 100'))
    return out
