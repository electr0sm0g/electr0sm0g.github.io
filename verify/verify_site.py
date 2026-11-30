#!/usr/bin/env python3
"""verify_site.py — recompute every claim of electr0sm0g.github.io from primary data.

  python3 verify_site.py                      all claims that run offline (exit code 1 if any fails)
  python3 verify_site.py --quick              skip the slow recomputations
  python3 verify_site.py --online             also the claims that need the network (references,
                                              the live site byte for byte)
  python3 verify_site.py --only stereo,msg    claims whose id or section starts with one of these
  python3 verify_site.py --list               list the registered claims, run nothing
  python3 verify_site.py --report out.md --json out.json --coverage
  python3 verify_site.py --update-page        write this run's results into asis-verify.html

Each claim is a recomputation from binaire.bin, the telemetry capture or chemistry, compared with the
words the site uses; the words themselves are checked to still be on the page. Nothing runs the site's
JavaScript. See asis_verify/core.py for how a claim is written.
"""
import argparse
import importlib
import json
import os
import pkgutil
import sys
import time
import traceback
from pathlib import Path

sys.dont_write_bytecode = True                 # leave no __pycache__ in the site's repository
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from asis_verify import core, page  # noqa: E402
from asis_verify.core import CLAIMS, Ctx, Result, WS, prose_statements  # noqa: E402

COLOR = {'PASS': '\033[32m', 'FAIL': '\033[31m', 'ERROR': '\033[31m', 'WARN': '\033[33m', 'SKIP': '\033[90m',
         'INFO': '\033[36m'}
RESET = '\033[0m'


IMPORT_ERRORS = []


def load_modules():
    """Import every asis_verify/checks_*.py; a module that fails to import becomes an ERROR claim, not a crash."""
    import asis_verify
    from asis_verify.core import claim, Result
    for m in sorted(pkgutil.iter_modules(asis_verify.__path__), key=lambda m: m.name):
        if m.name.startswith('checks_'):
            try:
                importlib.import_module('asis_verify.' + m.name)
            except Exception as e:  # noqa: BLE001
                msg = f'{type(e).__name__}: {e}'
                IMPORT_ERRORS.append((m.name, msg))
                claim(f'import.{m.name}', 'Modules', f'module {m.name} could not be imported')(
                    lambda ctx, msg=msg: Result('ERROR', note=msg))


def short(v, n=90):
    s = v if isinstance(v, str) else json.dumps(v, ensure_ascii=False, default=str)
    return s if len(s) <= n else s[:n - 1] + '…'


def run_claim(ctx, c, args):
    """-> (list of Result, quote report, seconds)"""
    quotes = [(f, q, ctx.has_quote(f, q)) for f, q in c.quotes]
    if c.cost == 'online' and not args.online:
        return [Result('SKIP', note='needs --online')], quotes, 0.0
    if c.cost == 'slow' and args.quick:
        return [Result('SKIP', note='slow; skipped by --quick')], quotes, 0.0
    t0 = time.time()
    try:
        r = c.fn(ctx)
        res = r if isinstance(r, list) else [r]
        if not res:
            res = [Result('ERROR', note='claim returned nothing')]
    except Exception as e:  # an exception is never a pass
        res = [Result('ERROR', note=f'{type(e).__name__}: {e}  [{traceback.extract_tb(e.__traceback__)[-1].lineno}]')]
    missing = [f'{f}: "{q}"' for f, q, ok in quotes if not ok]
    if missing:
        res.append(Result('FAIL', note='quote not found on the site: ' + '; '.join(missing), item='quote'))
    return res, quotes, time.time() - t0


def overall(res):
    st = [r.status for r in res]
    for s in ('ERROR', 'FAIL', 'WARN', 'PASS', 'INFO', 'SKIP'):
        if s in st:
            return s
    return 'SKIP'


def coverage(ctx, claims):
    """Which numeric statements of each page contain at least one registered quote."""
    files = sorted({p.name for p in ctx.repo.iterdir() if p.suffix in ('.html',)} | {'README.md', 'apid_viz_data.json'})
    quotes = {}
    for c in claims:
        for f, q in c.quotes:
            quotes.setdefault(f, []).append(WS.sub(' ', q))
    out = {}
    for f in files:
        try:
            st = prose_statements(ctx.src(f), is_html=f.endswith('.html'), is_json=f.endswith('.json'))
        except FileNotFoundError:
            continue
        seen, rows = set(), []
        for s in st:
            if s in seen:
                continue
            seen.add(s)
            hit = any(q in s or (len(s) >= 25 and s in q) for q in quotes.get(f, []))
            rows.append((hit, s))
        out[f] = rows
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--repo', help='site repository (default: the folder above verify/, or $ASIS_SITE)')
    ap.add_argument('--raw', help='raw telemetry capture, a clone of github.com/BatchDrake/ASignInSpace (default: $ASIS_RAW, '
                                  'or asis-repo/ or ASignInSpace/ next to the site); without it the telemetry claims are skipped')
    ap.add_argument('--work', help='earlier computations and the corpus of sources (default: $ASIS_WORK or work/ next to the site); '
                                   'without it the provenance and DFT-result claims are skipped')
    ap.add_argument('--online', action='store_true', help='also run the claims that need the network')
    ap.add_argument('--quick', action='store_true', help='skip slow recomputations')
    ap.add_argument('--only', help='comma-separated prefixes of claim ids or sections')
    ap.add_argument('--list', action='store_true', help='list claims and exit')
    ap.add_argument('--json', help='write the full results as JSON')
    ap.add_argument('--report', help='write a Markdown report')
    ap.add_argument('--coverage', action='store_true', help='report which numeric statements no claim quotes')
    ap.add_argument('--update-page', action='store_true',
                    help='write the results of this run into asis-verify.html (needs a full run: no --only)')
    ap.add_argument('--cpus', help='restrict this process to these CPUs, e.g. 8-23')
    ap.add_argument('-v', '--verbose', action='store_true', help='print every sub-result')
    args = ap.parse_args()
    if args.cpus and hasattr(os, 'sched_setaffinity'):
        lo, _, hi = args.cpus.partition('-')
        os.sched_setaffinity(0, set(range(int(lo), int(hi or lo) + 1)))

    load_modules()
    claims = CLAIMS
    if args.only:
        pre = [p.strip().lower() for p in args.only.split(',') if p.strip()]
        claims = [c for c in claims if any(c.id.lower().startswith(p) or c.section.lower().startswith(p) for p in pre)]
    if args.list:
        for c in claims:
            print(f'{c.id:42s} {c.cost:6s} {c.section:28s} {c.title}')
        print(f'{len(claims)} claims')
        return 0

    if args.update_page and args.only:
        ap.error('--update-page needs a full run (no --only)')
    ctx = Ctx(repo=args.repo, raw=args.raw, work=args.work, online=args.online, quick=args.quick)
    ctx.results = {}                           # status of every claim run so far; the page claims compare with it
    tty = sys.stdout.isatty()
    results, t_all = [], time.time()
    section = None
    for c in claims:
        if c.section != section:
            section = c.section
            print(f'\n== {section}')
        res, quotes, dt = run_claim(ctx, c, args)
        st = overall(res)
        ctx.results[c.id] = st
        main_r = next((r for r in res if r.status == st), res[0])
        col, rs = (COLOR.get(st, ''), RESET) if tty else ('', '')
        detail = ''
        if main_r.computed is not None or main_r.claimed is not None:
            detail = f' — computed {short(main_r.computed, 60)}' + (f', site {short(main_r.claimed, 40)}' if main_r.claimed is not None else '')
        note = f' ({main_r.note})' if main_r.note and st != 'PASS' else ''
        print(f'{col}{st:5s}{rs} {c.id:40s} {c.title}{detail}{note}' + (f'  [{dt:.1f} s]' if dt > 2 else ''))
        if args.verbose or st in ('FAIL', 'ERROR', 'WARN'):
            for r in res:
                if len(res) > 1 and (args.verbose or r.status in ('FAIL', 'ERROR', 'WARN')):
                    print(f'        {r.status:5s} {r.item}: computed {short(r.computed, 70)} site {short(r.claimed, 40)} {r.note}')
        results.append({'id': c.id, 'section': c.section, 'title': c.title, 'cost': c.cost, 'status': st,
                        'seconds': round(dt, 2), 'quotes': [{'file': f, 'quote': q, 'found': ok} for f, q, ok in quotes],
                        'results': [r.to_dict() for r in res]})
    counts = {s: sum(1 for r in results if r['status'] == s) for s in core.STATUSES}
    subs = {s: sum(1 for r in results for x in r['results'] if x['status'] == s) for s in core.STATUSES}
    print(f'\n{len(results)} claims in {time.time() - t_all:.0f} s: ' + ', '.join(f'{v} {k}' for k, v in counts.items() if v)
          + f'   (sub-results: ' + ', '.join(f'{v} {k}' for k, v in subs.items() if v) + ')')
    cov = coverage(ctx, CLAIMS) if (args.coverage or args.report) else None
    if cov and args.coverage:
        print('\ncoverage of numeric statements (statements that contain a registered quote):')
        for f, rows in cov.items():
            print(f'  {f:34s} {sum(h for h, _ in rows):4d} / {len(rows):4d}')
    if args.json:
        Path(args.json).write_text(json.dumps({'counts': counts, 'subresults': subs, 'claims': results,
                                               'coverage': {f: [{'covered': h, 'statement': s} for h, s in rows] for f, rows in (cov or {}).items()}},
                                              ensure_ascii=False, indent=1))
    if args.report:
        write_report(args.report, results, counts, subs, cov, ctx)
    if args.update_page:
        from asis_verify.checks_site import have_corpus
        data = page.build(results, counts, subs, ctx, CLAIMS, time.time() - t_all, args.online, args.quick,
                          ctx.raw is not None and Path(ctx.raw).is_dir(), have_corpus(ctx))
        n = page.write(ctx, data)
        print(f'\nwrote the results of this run into {page.PAGE} ({n} characters of gzip + base64)')
    return 1 if counts['FAIL'] or counts['ERROR'] else 0


def write_report(path, results, counts, subs, cov, ctx):
    L = ['# Claims of electr0sm0g.github.io, recomputed', '',
         f'Site repository: `{ctx.repo}`. Claims: {len(results)} — ' + ', '.join(f'{v} {k}' for k, v in counts.items() if v) + '.', '']
    sec = None
    for r in results:
        if r['section'] != sec:
            sec = r['section']
            L += ['', f'## {sec}', '', '| Status | Claim | Recomputed | Site | Note |', '|---|---|---|---|---|']
        for x in r['results']:
            label = r['title'] + (f' — {x["item"]}' if x['item'] else '')
            L.append(f"| {x['status']} | {label} | {short(x['computed'], 80) if x['computed'] is not None else ''} | "
                     f"{short(x['claimed'], 50) if x['claimed'] is not None else ''} | {x['note']} |".replace('\n', ' '))
    if cov:
        L += ['', '## Coverage: numeric statements that no claim quotes', '']
        for f, rows in cov.items():
            miss = [s for h, s in rows if not h]
            L.append(f'- **{f}**: {len(rows) - len(miss)} of {len(rows)} covered')
            for s in miss:
                L.append(f'  - {s[:300]}')
    Path(path).write_text('\n'.join(L) + '\n', encoding='utf-8')


if __name__ == '__main__':
    sys.exit(main())
