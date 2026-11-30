"""The site as a whole (files, links, heads, icon, preview card, signature, engines) and the provenance
statements (dates, people, sources), checked against the repository and the local corpus of sources."""
import hashlib
import html
import io
import json
import re
import subprocess
from pathlib import Path

import numpy as np

from .core import FAIL, INFO, PASS, SKIP, WARN, claim, expect, expect_eq

S1 = 'Site integrity'
S2 = 'Provenance'
SITE = 'https://electr0sm0g.github.io/'


def pages(ctx):
    return sorted(p.name for p in ctx.repo.iterdir() if p.suffix == '.html')


def repo_files(ctx):
    return sorted(p.name for p in ctx.repo.iterdir() if p.is_file() and not p.name.startswith('.'))


def tree_files(ctx):
    """Every file of the repository, as a relative path, without hidden files and Python caches."""
    out = []
    for p in ctx.repo.rglob('*'):
        rel = p.relative_to(ctx.repo)
        if p.is_file() and not any(part.startswith('.') or part == '__pycache__' for part in rel.parts):
            out.append(rel.as_posix())
    return sorted(out)


CHECKER_DIR = 'verify'


# ---------------------------------------------------------------- files and links
@claim('site.layout', S1, 'The repository layout in the README lists exactly the files of the site: the site at the root, the checker in verify/',
       quotes=[('README.md', 'Keep the pages, scripts and data at the repository root, since the'),
               ('README.md', 'only the claim checker, which no page loads, has a folder of its own (`verify/`).'),
               ('README.md', '## 9. Repository layout')])
def _(ctx):
    readme = ctx.src('README.md')
    block = readme.split('## 9. Repository layout', 1)[1].split('```')[1]
    files = set(tree_files(ctx)) - {'README.md'}
    listed, listed_dirs = set(), set()
    for line in block.splitlines():
        head = re.split(r'\s{2,}', line.strip())[0] if line.strip() else ''
        for name in re.split(r',\s*', head):
            if re.fullmatch(r'(?:[\w-]+/)*[\w.-]+\.\w+|LICENSE', name):
                listed.add(name)
            elif re.fullmatch(r'(?:[\w-]+/)+', name):              # a folder: every file under it
                listed_dirs.add(name)
    covered = listed | {f for f in files if any(f.startswith(d) for d in listed_dirs)}
    subdirs = sorted(p.name for p in ctx.repo.iterdir() if p.is_dir() and not p.name.startswith('.'))
    nested = sorted(f for f in files if '/' in f and not f.startswith(CHECKER_DIR + '/'))
    web = sorted(f for f in files if f.startswith(CHECKER_DIR + '/') and not f.endswith(('.py', '.md')))
    loaded = sorted(pg for pg in pages(ctx) if re.search(r'(?:src|href)\s*=\s*["\']' + CHECKER_DIR + '/', ctx.src(pg)))
    return [expect_eq(sorted(files - covered), [], item='files missing from the README layout'),
            expect_eq(sorted(listed - files) + sorted(d for d in listed_dirs if not any(f.startswith(d) for f in files)), [],
                      item='listed files or folders absent from the repository'),
            expect_eq(subdirs, [CHECKER_DIR], item='folders'),
            expect_eq(nested + web, [], note='pages, scripts and data at the root; only Python and its README in verify/',
                      item='what sits outside the root'),
            expect_eq(loaded, [], item='pages that load a file from verify/')]


@claim('site.links', S1, 'Every local file a page links to, loads or opens exists',
       quotes=[('index.html', 'Each tool is a self-contained interactive built on the same engine.')])
def _(ctx):
    files = set(repo_files(ctx))
    missing = {}
    for pg in pages(ctx) + ['README.md']:
        src = ctx.src(pg)
        refs = set()
        for r in re.findall(r'(?:href|src)\s*=\s*["\']([^"\'#?]+)', src):
            if not re.match(r'^(https?:|mailto:|data:|//|javascript:|blob:)', r) and '${' not in r:
                refs.add(r)
        code = re.sub(r'/\*.*?\*/', ' ', src, flags=re.S)                 # comments are not references
        code = re.sub(r'(?<![:"\'\\])//[^\n]*', ' ', code)
        for m in re.finditer(r'["\'`]((?:asis-[\w-]+|margolus-[\w-]+|index)\.html|[\w-]+\.(?:js|json|bin))["\'`]', code if pg.endswith('.html') else ''):
            ctxt = code[max(0, m.start() - 60):m.start()]
            if re.search(r'(download|dl\(|dlText\(|name:|fnameBase|\.zip)', ctxt):   # names of exported files
                continue
            refs.add(m.group(1))
        refs |= set(re.findall(r'\]\(([\w.-]+\.(?:html|js|json|png|bin|svg|ico|md))\)', src))
        for r in refs:
            if '/' in r:
                continue
            if r not in files:
                missing.setdefault(pg, set()).add(r)
    real = {pg: sorted(v) for pg, v in missing.items() if v}
    note = 'download names, comments and code inside exports are not counted as links'
    return expect(not real, real or 'all present', 'all present', note)


@claim('site.heads', S1, "Every page's head has a description, Open Graph tags and the site icon",
       quotes=[('README.md', 'Its address in the tags is absolute (`https://electr0sm0g.github.io/og-image.png`), so previews show it only once it is published.'), ('README.md', "Every page's `<head>` carries a description, Open Graph tags and the site icon."),
               ('README.md', 'use the same card for every page, `og-image.png`')])
def _(ctx):
    out = []
    for pg in pages(ctx):
        src = ctx.src(pg)
        head = src.split('</head>', 1)[0]
        meta = re.findall(r'<meta\s+(?:name|property)="([^"]+)"\s+content="([^"]*)"', head)
        keys = [k for k, _ in meta]
        m = dict(meta)
        title = html.unescape(re.search(r'<title>(.*?)</title>', head, re.S).group(1))
        url = SITE if pg == 'index.html' else SITE + pg
        need = ['description', 'og:type', 'og:site_name', 'og:title', 'og:description', 'og:url', 'og:image', 'og:image:width',
                'og:image:height', 'og:image:alt', 'twitter:card']
        icons = re.findall(r'<link rel="(icon|apple-touch-icon)" href="([^"]+)"', head)
        ok = (all(keys.count(k) == 1 for k in need) and html.unescape(m['og:title']) == title and m['og:description'] == m['description']
              and m['og:url'] == url and m['og:image'] == SITE + 'og-image.png' and m['twitter:card'] == 'summary_large_image'
              and sorted(icons) == [('apple-touch-icon', 'apple-touch-icon.png'), ('icon', 'favicon.ico'), ('icon', 'favicon.svg')])
        out.append(expect(ok, 'complete' if ok else {k: keys.count(k) for k in need}, 'one of each tag, own URL, shared card, icons', item=pg))
    return out


@claim('site.card', S1, 'The preview card is 1200 × 630 and shows the body read directly, then the same bits at generation 6625',
       quotes=[('README.md', 'the body of\n`binaire.bin` read directly, then the same bits at generation 6625.'.replace('\n', ' '))])
def _(ctx):
    from PIL import Image
    im = np.array(Image.open(ctx.path('og-image.png')).convert('RGB')).astype(int)
    h, w, _ = im.shape
    out = [expect_eq((w, h), (1200, 630), item='size')]
    # panel colours by hue, so that cells dimmed by the caption fade still count (background is #0a0f1d)
    R, G, B = im[..., 0], im[..., 1], im[..., 2]
    cyan = (B >= 110) & (B - R >= 60) & (G - R >= 40)
    amber = (R >= 140) & (R - B >= 70) & (G >= 0.55 * R)

    def panel(mask, ref, label, lit):
        """Find where the bitmap (2 px per cell) sits in the card by cross-correlation, then compare cell by cell.
        The caption is printed over the bottom rows of each panel; those rows are reported, not compared."""
        E = np.kron(ref, np.ones((2, 2), int)).astype(float)
        H, W = mask.shape
        F = np.fft.rfft2(mask.astype(float), s=(H + 512, W + 512))
        Gk = np.fft.rfft2(E[::-1, ::-1], s=(H + 512, W + 512))
        corr = np.fft.irfft2(F * Gk, s=(H + 512, W + 512))
        y1, x1 = np.unravel_index(np.argmax(corr), corr.shape)
        y0, x0 = y1 - 511, x1 - 511
        if y0 < 0 or x0 < 0 or y0 + 512 > H or x0 + 512 > W:
            return FAIL(note=f'bitmap not found entirely inside the card (offset {x0}, {y0})', item=label)
        cell = im[y0:y0 + 512, x0:x0 + 512].reshape(256, 2, 256, 2, 3).mean(axis=(1, 3))
        got = lit(cell)
        bright = cell.max(axis=2) > 90
        overlay = sorted({int(r) for r, c in np.argwhere(bright & ~ref.astype(bool) & ~got)})   # text over the panel
        top = overlay[0] if overlay else 256
        diff = int((got[:top] != ref[:top].astype(bool)).sum())
        hidden = int(ref[top:].sum())
        return expect(diff == 0, f'{diff} of {top * 256} cells differ in rows 0–{top - 1} (offset {x0}, {y0})', 0,
                      f'rows {top}–255 lie under the caption ({hidden} lit cells there, not compared)' if top < 256 else '', item=label)
    out.append(panel(cyan, ctx.seed(), 'cyan bitmap = generation 0 (binaire.bin read directly)',
                     lambda c: (c[..., 2] - c[..., 0] >= 25) & (c[..., 2] >= 40)))
    out.append(panel(amber, ctx.decoded(), 'amber bitmap = generation 6625',
                     lambda c: (c[..., 0] - c[..., 2] >= 25) & (c[..., 0] >= 40)))
    return out


@claim('site.icon', S1, 'The icon is the decoded layout: the five molecules as five amber pixels at their real positions',
       quotes=[('README.md', 'five molecules of generation 6625 as five amber pixels at their real positions.')])
def _(ctx):
    svg = ctx.src('favicon.svg')
    rects = [tuple(map(float, r)) for r in re.findall(r'<rect x="([\d.]+)" y="([\d.]+)" width="([\d.]+)" height="([\d.]+)"/>', svg)]
    centres = np.array([(x + w / 2, y + h / 2) for x, y, w, h in rects])
    p = ctx.picture()
    cen = np.array([p['centroid'][m['name']] for m in p['molecules']])
    # match each square to a molecule by the best uniform scale + translation (same aspect ratio)
    from itertools import permutations
    best = None
    for perm in permutations(range(5)):
        A, B = cen[list(perm)], centres
        a0, b0 = A - A.mean(0), B - B.mean(0)
        s = (a0 * b0).sum() / (a0 * a0).sum()
        res = float(np.sqrt(((s * a0 - b0) ** 2).sum(1).mean()))
        if best is None or res < best[0]:
            best = (res, s, perm)
    from PIL import Image
    ico = ctx.path('favicon.ico').read_bytes()
    n = int.from_bytes(ico[4:6], 'little')
    sizes = sorted(ico[6 + 16 * i] or 256 for i in range(n))
    touch = Image.open(ctx.path('apple-touch-icon.png'))
    return [expect(len(rects) == 5 and best[0] < 1.5, f'rms {best[0]:.2f} grid units after scale {best[1]:.3f}', 'same layout',
                   'five squares on a 32-unit grid against the molecule centroids (uniform scale, no rotation)', item='layout'),
            expect_eq(sizes, [16, 32, 48], item='favicon.ico sizes'),
            expect_eq((touch.size, touch.mode), ((180, 180), 'RGB'), item='apple-touch-icon.png')]


@claim('site.signature', S1, 'One signature across the site, with the public address; no other e-mail address',
       quotes=[('index.html', 'Etienne Lacoche · Researcher · <etienne.lacoche@pm.me> · https://electr0sm0g.github.io')])
def _(ctx):
    emails = {}
    for f in tree_files(ctx):                    # the checker's own files in verify/ included
        if f.endswith(('.html', '.js', '.json', '.md', '.py')):
            for e in re.findall(r'(?<![\w.+-])[\w.+-]{1,64}@[\w-]{1,63}\.[A-Za-z][\w.]{1,30}', ctx.src(f)):
                if not e.endswith(('.png', '.js')):
                    emails.setdefault(e, set()).add(f)
    sigs = set()
    for pg in pages(ctx):
        m = re.search(r"email:\s*'([^']+)'.*?site:\s*'([^']+)'", ctx.src(pg), re.S)
        if m:
            sigs.add(m.groups())
    own = {e: v for e, v in emails.items() if 'lacoche' in e}
    vendor = {e: sorted(v) for e, v in emails.items() if e not in own}
    return [expect_eq(sorted(own), ['etienne.lacoche@pm.me'], note='the private address never appears', item="the author's address"),
            INFO(f'third-party addresses inside vendored code: {vendor}', item='vendored code'),
            expect_eq(sigs, {('etienne.lacoche@pm.me', 'https://electr0sm0g.github.io')}, item='SIG objects of the pages')]


@claim('site.engines', S1, 'The shared scripts expose what the README engines table says',
       quotes=[('README.md', "`window.ASISStereo` — `analyse()`, `decode()`, `step()`, `components()`"),
               ('README.md', "`window.ASISProofs` — `derive()`, `payload()`, `census()`, `pack()`, `TSTAR`, `POP`, `N`"),
               ('README.md', "`ASISSota.{enhance, environment, polish, composer, starfield, nebula}`"),
               ('README.md', "`ASISFx.{overlay, aurora, bloom}`")])
def _(ctx):
    def exported(src, pattern):
        m = re.search(pattern, src, re.S)
        return set(re.findall(r'(\w+)\s*(?::|,)', m.group(1) + ',')) if m else set()
    out = []
    st = exported(ctx.src('asis-stereo.js'), r'const api = \{(.*?)\};')
    out.append(expect({'analyse', 'decode', 'step', 'components'} <= st, sorted(st), 'analyse, decode, step, components', item='asis-stereo.js'))
    pr = exported(ctx.src('asis-proofs.js'), r'global\.ASISProofs = \{(.*?)\};')
    out.append(expect({'derive', 'payload', 'census', 'pack', 'TSTAR', 'POP', 'N'} <= pr, sorted(pr), 'derive … N', item='asis-proofs.js'))
    so = exported(ctx.src('asis-sota.js'), r'global\.ASISSota = \{(.*?)\};')
    out.append(expect({'enhance', 'environment', 'polish', 'composer', 'starfield', 'nebula'} <= so, sorted(so), 'enhance … nebula', item='asis-sota.js'))
    fx = ctx.src('asis-fx.js')
    out.append(expect(all(re.search(r'\b' + k + r'\b', fx) for k in ('overlay', 'aurora', 'bloom')) and 'ASISFx' in fx, 'overlay, aurora, bloom found', 'ASISFx', item='asis-fx.js'))
    return out


@claim('site.references-json', S1, 'asis-references.json: 5 monomers, 23 references, 6 groups, 4 provenance fields',
       quotes=[('README.md', 'machine-readable citation export: 5 monomers, 23 references,'), ('README.md', '6 groups, 4 provenance fields (generated from `asis-refs.js`).')])
def _(ctx):
    d = ctx.json_file('asis-references.json')
    def n(k):
        v = d.get(k)
        return len(v) if isinstance(v, (list, dict)) else None
    got = {k: n(k) for k in ('monomers', 'refs', 'groups', 'provenance')}
    if got['refs'] is None:
        got['refs'] = n('references')
    return expect_eq(got, {'monomers': 5, 'refs': 23, 'groups': 6, 'provenance': 4}, note=f'provenance fields: {sorted(d.get("provenance", {}))}')


@claim('site.live', S1, 'The live site serves exactly the files of the repository', cost='online',
       quotes=[('README.md', 'The site is a static bundle served by GitHub Pages from the root of the `main` branch of `electr0sm0g/electr0sm0g.github.io`, at https://electr0sm0g.github.io.'), ('README.md', 'push to `main` redeploys it')])
def _(ctx):
    out = []
    try:
        head = subprocess.run(['git', '-C', str(ctx.repo), 'rev-parse', '--short', 'HEAD'], capture_output=True, text=True).stdout.strip()
    except Exception:
        head = 'local'
    for f in repo_files(ctx):
        if f in ('README.md', 'LICENSE'):
            continue
        url = SITE + f + f'?v={head}'
        try:
            served = ctx.fetch(url, binary=True)
        except Exception as e:
            out.append(FAIL(note=f'{type(e).__name__}: {e}', item=f))
            continue
        local = ctx.path(f).read_bytes()
        out.append(expect(served == local, hashlib.sha256(served).hexdigest()[:12], hashlib.sha256(local).hexdigest()[:12], item=f))
    return out


# ---------------------------------------------------------------- provenance
CORPUS_DIRS = ['official', 'discord', 'audit_site', 'note']


def corpus(ctx):
    def load():
        docs = {}
        for d in CORPUS_DIRS:
            base = ctx.work / d
            if not base.exists():
                continue
            for p in base.rglob('*'):
                if not p.is_file() or 'congrats' in p.name.lower() or p.suffix.lower() not in ('.html', '.txt', '.md', '.json', '.xml', '.csv', '.warc'):
                    continue
                if p.stat().st_size > 120_000_000:
                    continue
                try:
                    t = p.read_text(encoding='utf-8', errors='replace')
                except Exception:
                    continue
                if any(k in t for k in ('Decoding a message from the stars', 'What a Blind Decoder', 'Etienne Lacoche ·')):
                    continue                      # a saved copy of this site or of its paper: not an independent source
                docs[str(p.relative_to(ctx.work))] = re.sub(r'\s+', ' ', html.unescape(re.sub(r'<[^>]+>', ' ', t)))
        return docs
    return ctx.data('corpus', load)


def find_sources(ctx, regex, exclude=('audit_site', 'note')):
    """Documents of the local corpus (official pages, Discord dumps, archives) where the regex matches, with a snippet."""
    hits = []
    for name, text in corpus(ctx).items():
        if any(name.startswith(e) for e in exclude):
            continue
        m = re.search(regex, text, re.I)
        if m:
            hits.append((name, text[max(0, m.start() - 40): m.end() + 60].strip()))
    return hits


def have_corpus(ctx):
    return any((ctx.work / d).exists() for d in CORPUS_DIRS[:2])


def provenance(ctx, regex, what, item=''):
    if not have_corpus(ctx):
        return SKIP('needs the local corpus of sources (--work)', item=item)
    hits = find_sources(ctx, regex)
    if not hits:
        return WARN(note=f'no source in the local corpus matches /{regex}/', claimed=what, item=item)
    hits.sort(key=lambda h: (not h[0].startswith('official'), len(h[1])))
    name, snip = hits[0]
    return INFO(f'{len(hits)} source(s); e.g. {name}: “…{snip}…”', claimed=what, item=item)


@claim('prov.transmission', S2, 'Transmitted on 24 May 2023 by the ExoMars Trace Gas Orbiter as a simulated message',
       quotes=[('index.html', 'On 24 May 2023 the ExoMars orbiter transmitted a simulated extraterrestrial message.'),
               ('README.md', 'On 24 May 2023 the ExoMars Trace Gas'), ('index.html', 'SETI Institute / ESA · 2023 · decoded 2024')])
def _(ctx):
    d = r'(May 24(th)?,? 2023|24(th)? May,? 2023)'
    o = r'(ExoMars|Trace Gas Orbiter|TGO)'
    return provenance(ctx, d + r'[^.]{0,250}' + o + '|' + o + r'[^.]{0,250}' + d, '24 May 2023, ExoMars TGO')


@claim('prov.authors', S2, 'Message by Daniela de Paulis with Giacomo Miceli and Roy Smits; SETI Institute, ESA, INAF, Green Bank',
       quotes=[('index.html', 'Daniela de Paulis with Giacomo Miceli and Roy Smits, A Sign in Space ( asignin.space ), SETI Institute Artist-in-Residence with ESA, INAF, Green Bank Observatory (2023).'),
               ('README.md', 'composed by de Paulis with Giacomo Miceli and Roy Smits.')])
def _(ctx):
    return [provenance(ctx, r'Giacomo Miceli[^\n]{0,600}Roy Smits|Roy Smits[^\n]{0,600}Giacomo Miceli', 'Miceli and Smits', item='Miceli, Smits'),
            provenance(ctx, r'Daniela de Paulis[^.]{0,200}SETI Institute|SETI Institute[^.]{0,200}Daniela de Paulis', 'de Paulis, SETI Institute', item='de Paulis, SETI'),
            provenance(ctx, r'(ESA|European Space Agency)[^.]{0,200}INAF[^.]{0,200}Green Bank', 'ESA, INAF, Green Bank Observatory', item='partners')]


@claim('prov.decoders', S2, 'The community decode is credited to K. Chaffin & K. Chaffin (2024)',
       quotes=[('index.html', 'Community decode: K. Chaffin & K. Chaffin (2024).')])
def _(ctx):
    return [provenance(ctx, r'Ken (and|&) Keli Chaffin|Keli (and|&) Ken Chaffin|K(en|eli)? Chaffin', 'Ken and Keli Chaffin', item='names'),
            provenance(ctx, r'(decoded|solved|solution)[^.]{0,200}(June,? 2024|2024)', 'decoded in 2024', item='2024')]


@claim('prov.community-rule', S2, 'The single-pixel-nearer reading was posted on the ASIS Discord on 13 June 2024',
       quotes=[('asis-stereo.js', 'rule posted by __kaycee__, ASIS Discord, 2024-06-13'),
               ('README.md', "(the reading proposed on the project's Discord in June 2024)")])
def _(ctx):
    if not have_corpus(ctx):
        return SKIP('needs the local corpus of sources (--work)')
    for name, text in corpus(ctx).items():
        for m in re.finditer(r"single dot represents what.s in front and the two dots represent what.s behind the plane", text):
            before = text[max(0, m.start() - 700):m.start()]
            k = before.rfind('__kaycee__,,2024-06-13')
            if k >= 0 and not re.search(r',\d{17,20},\d{17,20},(?!__kaycee__)\w', before[k:]):   # same Discord row
                return INFO(f'{name}: “…{before[k:k + 34]} … {text[m.start() - 120:m.end()]}…”', claimed='__kaycee__, 2024-06-13')
    return WARN(note='the message was not found in the local Discord dumps', claimed='__kaycee__, 2024-06-13')


@claim('prov.margolus', S2, 'The automaton: N. Margolus, Physica D 10 (1984)', cost='online',
       quotes=[('index.html', 'Automaton: N. Margolus, Physica D 10 (1984).')])
def _(ctx):
    r = json.loads(ctx.fetch('https://api.crossref.org/works/10.1016/0167-2789(84)90252-5'))['message']
    title = r.get('title', [''])[0]
    year = r.get('issued', {}).get('date-parts', [[None]])[0][0]
    return expect(r.get('volume') == '10' and year == 1984 and 'Margolus' in json.dumps(r.get('author', [])) and 'Physica D' in json.dumps(r.get('container-title', [])),
                  f'{title}, {r.get("container-title")} {r.get("volume")} ({year})', 'Physica D 10 (1984)')
