"""The results block of asis-verify.html: written from a full run (verify_site.py --update-page) and read back by
the claims of checks_verify.py.

The block is gzip + base64 inside <script id="results" type="application/gzip-base64">, so the words it quotes from
other pages are not text of this page when other claims scan the page sources (links, motion, fonts, addresses)."""
import base64
import gzip
import json
import platform
import re
import time
from pathlib import Path

from . import history

PAGE = 'asis-verify.html'
BLOCK = re.compile(r'(<script id="results" type="application/gzip-base64">)(.*?)(</script>)', re.S)


def short(v, n):
    if v is None:
        return None
    s = v if isinstance(v, str) else json.dumps(v, ensure_ascii=False, default=str)
    return s if len(s) <= n else s[:n - 1] + '…'


def versions():
    out = {'python': platform.python_version()}
    for name, mod in (('numpy', 'numpy'), ('scipy', 'scipy'), ('pillow', 'PIL'), ('rdkit', 'rdkit')):
        try:
            out[name] = __import__(mod).__version__
        except Exception:  # noqa: BLE001  (optional libraries)
            out[name] = None
    return out


def sanitise(data, ctx):
    """No path of the machine that ran the checker goes into the page."""
    text = json.dumps(data, ensure_ascii=False)
    for p, label in ((ctx.repo, '<site>'), (ctx.raw, '<telemetry capture>'), (ctx.work, '<work>'), (Path.home(), '~')):
        if p:
            for form in {str(p), str(Path(p).resolve())}:
                if len(form) > 1:
                    text = text.replace(form, label)
    left = re.findall(r'(?:/home/|/Users/|/root/|[A-Z]:\\\\Users)[^"\s]{0,40}', text)
    if left:
        raise ValueError(f'local paths left in the page data: {left[:3]}')
    return json.loads(text)


def build(results, counts, subs, ctx, claims, seconds, online, quick, have_raw, have_corpus):
    module = {c.id: c.module.rsplit('.', 1)[-1] for c in claims}
    sections = []
    for r in results:
        if r['section'] not in sections:
            sections.append(r['section'])
    rows = []
    for r in results:
        rows.append({'id': r['id'], 's': sections.index(r['section']), 'm': module.get(r['id'], ''), 't': r['title'],
                     'st': r['status'], 'c': r['cost'], 'sec': r['seconds'],
                     'q': [[q['file'], short(q['quote'], 240), q['found']] for q in r['quotes']],
                     'r': [[x['status'], x['item'], short(x['computed'], 160), short(x['claimed'], 120), short(x['note'], 360)]
                           for x in r['results']]})
    data = {'v': 1,
            'run': {'date': time.strftime('%Y-%m-%dT%H:%MZ', time.gmtime()), 'seconds': round(seconds),
                    'online': bool(online), 'quick': bool(quick), 'telemetry': bool(have_raw), 'corpus': bool(have_corpus),
                    'versions': versions()},
            'counts': counts, 'subresults': subs, 'sections': sections, 'claims': rows,
            'history': {'before': history.BEFORE, 'after': history.AFTER, 'runs': history.RUNS, 'fixes': history.FIXES}}
    return sanitise(data, ctx)


def encode(data):
    raw = json.dumps(data, ensure_ascii=False, separators=(',', ':')).encode('utf-8')
    blob = base64.b64encode(gzip.compress(raw, 9, mtime=0)).decode('ascii')
    return '\n'.join(blob[i:i + 120] for i in range(0, len(blob), 120))


def write(ctx, data):
    path = ctx.path(PAGE)
    src = path.read_text(encoding='utf-8')
    if not BLOCK.search(src):
        raise KeyError(f'no results block in {PAGE}')
    lines = encode(data)
    path.write_text(BLOCK.sub(lambda m: m.group(1) + '\n' + lines + '\n' + m.group(3), src, count=1), encoding='utf-8')
    return len(lines)


def read(ctx):
    def load():
        m = BLOCK.search(ctx.src(PAGE))
        if not m:
            raise KeyError(f'no results block in {PAGE}')
        blob = re.sub(r'\s+', '', m.group(2))
        return json.loads(gzip.decompress(base64.b64decode(blob)).decode('utf-8')) if blob else None
    return ctx.data(('page-results',), load)
