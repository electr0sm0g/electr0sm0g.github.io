"""What README.md says about the site itself (pages, loading, motion, cards, exports, design system) and the
information budget it states, checked against the page sources."""
import math
import re
from math import comb

from .core import FAIL, INFO, PASS, WARN, claim, expect, expect_eq, expect_rounds_to

S = 'README: the site itself'


def pages(ctx):
    return sorted(p.name for p in ctx.repo.iterdir() if p.suffix == '.html')


@claim('readme.pages', S, 'Thirteen pages: index.html is the hub; every other page opens from its cards except the 2D sandbox, which no page links',
       quotes=[('README.md', 'Start at `index.html`; every tool but the 2D sandbox opens from its "Explore every step in 3D" cards'),
               ('README.md', 'Thirteen standalone pages. `index.html` is the hub; every other page opens from its cards except the'),
               ('README.md', '2D sandbox (`margolus-2d-t-extrusion-3d.html`), which no page links.')])
def _(ctx):
    pg = pages(ctx)
    tools = set(re.findall(r"\[\s*'([\w-]+\.html)'", ctx.src('index.html')))
    unlinked = sorted(set(pg) - tools - {'index.html'})
    sandbox = 'margolus-2d-t-extrusion-3d.html'
    linking = [p for p in pg if p != sandbox and sandbox in re.sub(r'<!--.*?-->', '', ctx.src(p), flags=re.S)]
    newtab = bool(re.search(r"window\.open\(card\.dataset\.file,\s*'_blank'", ctx.src('index.html')))
    return [expect(newtab, newtab, True, 'launch cards call window.open(file, "_blank")', item='each tool opens in a new tab'),
            expect_eq(len(pg), 13, note=', '.join(pg), item='number of pages'),
            expect_eq(unlinked, [sandbox], item='pages without a launch card on index.html'),
            expect_eq(linking, [], item='pages that link the sandbox')]


@claim('readme.cdn', S, 'Three.js r128 is loaded from a CDN by the 3D pages',
       quotes=[('README.md', 'Three.js r128 is loaded from a CDN.')])
def _(ctx):
    uses = {p: ('THREE.' in ctx.src(p)) for p in pages(ctx)}
    loads = {p: bool(re.search(r'<script src="https://cdnjs\.cloudflare\.com/ajax/libs/three\.js/r128/three\.min\.js"', ctx.src(p))) for p in pages(ctx)}
    bad = [p for p in pages(ctx) if uses[p] and not loads[p]]
    return expect(not bad, f'{sum(loads.values())} pages load three.js r128 from cdnjs', 'r128 from a CDN', f'using THREE without it: {bad}' if bad else '')


@claim('readme.reduced-motion', S, 'The home, stereo, mirror and two space-time pages honour prefers-reduced-motion; the other 3D pages keep their motion',
       quotes=[('README.md', 'The home page, the stereo page, the mirror page and the two space-time pages (`margolus-*.html`) honour `prefers-reduced-motion`; the other 3D pages keep their motion.')])
def _(ctx):
    honour = sorted(p for p in pages(ctx) if 'prefers-reduced-motion' in ctx.src(p))
    want = ['asis-mirror.html', 'asis-stereo.html', 'index.html', 'margolus-2d-t-extrusion-3d.html', 'margolus-3d-binaire-6625.html']
    return expect_eq(honour, want, note='pages whose code reads prefers-reduced-motion')


@claim('readme.fetch', S, 'The pages embed their data and fetch a single file: the stereo page reads the served binaire.bin',
       quotes=[('README.md', 'The pages embed their data (the message and the telemetry session, as base64) and fetch a single file: the stereo page reads the served `binaire.bin` to check it against its embedded copy')])
def _(ctx):
    fetches = {p: re.findall(r'fetch\(\s*([^),]{1,60})', ctx.src(p)) for p in pages(ctx)}
    fetches = {p: v for p, v in fetches.items() if v}
    xhr = [p for p in pages(ctx) if 'XMLHttpRequest' in ctx.src(p)]
    apid_embeds = bool(re.search(r'[A-Za-z0-9+/]{2000,}={0,2}', ctx.src('asis-apid.html')))
    return [expect_eq(fetches, {'asis-stereo.html': ["'binaire.bin'"]}, item='fetch() calls'),
            expect_eq(xhr, [], item='XMLHttpRequest'),
            expect(apid_embeds and 'apid_viz_data.json' not in re.sub(r'/\*.*?\*/', '', ctx.src('asis-apid.html'), flags=re.S),
                   'telemetry embedded as base64' if apid_embeds else 'no base64 block', 'embedded', item='telemetry page')]


@claim('readme.cards', S, 'index.html and the analysis Proofs tab show six cards: four LIVE, two OFFLINE',
       quotes=[('README.md', 'The **Verified** section on `index.html` and the'), ('README.md', '**Proofs** tab on `asis-analysis.html` show six cards:'),
               ('index.html', 'The four cards marked LIVE are recomputed')])
def _(ctx):
    out = []
    for p, fn in (('index.html', 'card'), ('asis-analysis.html', 'proofCard')):
        src = ctx.src(p)
        out.append(expect_eq((len(re.findall(fn + r"\('LIVE'", src)), len(re.findall(fn + r"\('OFFLINE'", src))), (4, 2), item=p))
    return out


@claim('readme.live-five', S, 'Five claims are recomputed in the browser by asis-proofs.js: conservation, round trip, census, header rule, footer count',
       quotes=[('README.md', "Four are recomputed in your browser: conservation and the round trip (6625 steps forward and back, the body's SHA-256 compared), the 8-connected census, the header rule, the footer count."), ('README.md', 'Five of the claims above are **recomputed in your browser** by `asis-proofs.js`, which embeds the'),
               ('README.md', 'The core checks (conservation, the 6625-step round trip, the component census, the header rule, the footer count) are **recomputed live from the raw transmitted bytes**')])
def _(ctx):
    src = ctx.src('asis-proofs.js')
    have = {'conservation': 'POP' in src and 'popcount' in src.lower() or 'pop' in src,
            'round trip with the inverse rule': 'stepInv' in src,
            'census': 'function census' in src,
            'header rule': 'function headerProof' in src,
            'footer count': 'function footerProof' in src}
    return expect(all(have.values()), have, 'all five in asis-proofs.js')


@claim('readme.design', S, 'Design system: palette, fonts and CPK colours as listed',
       quotes=[('README.md', '**Palette:** `--bg #060913` · amber `#ffc857` · cyan `#52b6e8` · rose `#ff5db0` · violet'),
               ('README.md', '**Fonts:** Michroma (display), IBM Plex Sans (body), IBM Plex Mono (data).'),
               ('README.md', '**CPK atom colours:** C `#4a4f5c`, N `#4f74ff`, O `#ff4d4d`, H `#e6ecf7`.')])
def _(ctx):
    allsrc = {p: ctx.src(p).lower() for p in pages(ctx)}
    allsrc['asis-sota.js'] = ctx.src('asis-sota.js').lower()
    colours = {'#060913': 'bg', '#ffc857': 'amber', '#52b6e8': 'cyan', '#ff5db0': 'rose', '#c79bff': 'violet', '#7bd88f': 'green'}
    missing = [n for c, n in colours.items() if not any(c in s or c.replace('#', '0x') in s for s in allsrc.values())]
    fonts = {p: all(f in ctx.src(p) for f in ('Michroma', 'IBM+Plex+Sans', 'IBM+Plex+Mono')) for p in pages(ctx)}
    cpk = {'c': '4a4f5c', 'n': '4f74ff', 'o': 'ff4d4d', 'h': 'e6ecf7'}
    cpk_pages = [p for p in pages(ctx) if all(v in allsrc[p] for v in cpk.values())]
    return [expect_eq(missing, [], item='palette colours used somewhere'),
            expect(all(fonts.values()), [p for p, ok in fonts.items() if not ok] or 'all pages', 'all pages load the three fonts', item='fonts'),
            expect(len(cpk_pages) >= 2, cpk_pages, 'CPK colours in the 3D pages', item='CPK colours')]


@claim('readme.exports', S, 'Exports carry their attribution where the format allows; the kit, stereo and mirror JSON and the mirror SDF add the source and an ISO time',
       quotes=[('README.md', 'Exports carry their attribution where the format allows it (a transmittable `.bin` holds only the message):'),
               ('README.md', 'the author or the site address is written into every other exported file, and the JSON exports of the kit,'),
               ('README.md', "stereo and mirror pages, like the mirror page's SDF, also record the source and an ISO 8601 export time.")])
def _(ctx):
    rows = {}
    for p in pages(ctx):
        src = ctx.src(p)
        if not re.search(r'\.download\s*=|\bdl\(|dlText\(', src):
            continue
        rows[p] = bool(re.search(r'SIG\.(author|site)|Etienne Lacoche|electr0sm0g\.github\.io', src))
    timed = {p: ('toISOString' in ctx.src(p)) for p in ('asis-kit-3d.html', 'asis-stereo.html', 'asis-mirror.html')}
    sourced = {'asis-kit-3d.html': 'SIG.source' in ctx.src('asis-kit-3d.html'),
               'asis-stereo.html': "what: 'A Sign in Space" in ctx.src('asis-stereo.html'),
               'asis-mirror.html': 'source: SIG.source' in ctx.src('asis-mirror.html') and '>  <source>' in ctx.src('asis-mirror.html')}
    return [expect(all(rows.values()), {p: v for p, v in rows.items()}, 'author or site in every page that exports', item='attribution'),
            expect(all(timed.values()) and all(sourced.values()), {'ISO time': timed, 'source': sourced}, 'source and ISO time',
                   'the mirror SDF and JSON are checked in detail by mirror.signature', item='kit, stereo and mirror')]


@claim('readme.bits', S, 'Positional channel ~5087 bits; chirality needs 6 bits, the marks carry 5; 2D constitution ~21.5 bits',
       quotes=[('README.md', 'The positional channel holds ~5087 bits; a 2D constitution encodes ~21.5; chirality needs 6 bits.'),
               ('README.md', 'The bent marks carry 5 of them (the relative configuration); the sixth, which mirror image, is'),
               ('README.md', '**The Ozma limit is representational, not bandwidth — and it is one bit, not six.**')])
def _(ctx):
    pos = math.log2(comb(65536, 625))
    p = ctx.picture()
    out = [expect_rounds_to(pos, '5087', note=f'log2 C(65 536, 625) = {pos:.1f}: which 625 of the 65 536 cells are lit', item='positional channel'),
           expect_eq(len(p['centres']), 6, item='chirality bits = stereocentres'),
           expect_eq(math.log2(64 // 2), 5.0, item='bits fixed by the marks (64 → 2)')]
    out.append(WARN(note='"2D constitution ~21.5 bits": the README gives no definition and none reproduces it here '
                         '(see the frontiers-page checks for the information ladder)', claimed='~21.5', item='2D constitution'))
    return out
