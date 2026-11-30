"""The claim checker's own page (asis-verify.html): the results it shows against a fresh run, the sixteen corrections
against the git history of the site, the instructions against the runner, and what the page says of the method."""
import inspect
import re
import subprocess
import tempfile
from collections import Counter
from pathlib import Path

from . import history, page
from .core import CLAIMS, STATUSES, Ctx, INFO, SKIP, WARN, claim, expect, expect_eq

S = 'Claim checker page'
P = page.PAGE
REPO = 'https://github.com/electr0sm0g/electr0sm0g.github.io'


def shown(ctx):
    d = page.read(ctx)
    if d is None:
        raise ValueError(f'{P} carries no results: run verify_site.py --update-page')
    return d


@claim('verify.page-results', S, 'The page shows the results of a run of this checker: the same claims and titles, and the statuses of this run',
       quotes=[(P, 'compares the statuses shown here with the ones it has just computed, for every claim both runs could compute.'),
               (P, 'All claims, as the last run left them')])
def _(ctx):
    d = shown(ctx)
    reg = {c.id: c for c in CLAIMS}
    rows = {x['id']: x for x in d['claims']}
    out = [expect_eq(sorted(set(reg) ^ set(rows)), [], note='registered here but not shown, or shown but not registered', item='the same claims'),
           expect_eq(sorted(i for i in set(reg) & set(rows) if reg[i].title != rows[i]['t']), [], item='the same titles'),
           (lambda tally: expect(tally == d['counts'], 'equal' if tally == d['counts'] else tally, 'equal' if tally == d['counts'] else d['counts'],
                                 'the tally of the statuses shown against the counts shown', item='the counts shown add up the statuses shown'))(
               {s: sum(1 for x in d['claims'] if x['st'] == s) for s in STATUSES}),
           expect_eq(sorted({x['s'] for x in d['claims']}), list(range(len(d['sections']))), item='every section shown has claims')]
    ran = {i: s for i, s in getattr(ctx, 'results', {}).items() if not i.startswith('verify.')}
    if len(ran) < len([i for i in reg if not i.startswith('verify.')]):
        out.append(SKIP('a partial run (--only): run the whole checker to compare every status', item='statuses against this run'))
    else:
        both = {i: (s, rows[i]['st']) for i, s in ran.items() if i in rows and 'SKIP' not in (s, rows[i]['st'])}
        differ = {i: f'{a} in this run, {b} on the page' for i, (a, b) in both.items() if a != b}
        note = (f'against the results the page held when this run started; {len(ran) - len(both)} claims skipped by one of the '
                'two runs are not compared')
        out.append(expect(True, f'{len(both)} statuses equal', 'equal', note, item='statuses against this run') if not differ else
                   WARN(differ, 'equal', note + '; other library versions or data can explain a difference', item='statuses against this run'))
    feat = re.search(r'const FEATURED = \[([^\]]*)\]', ctx.src(P))
    ids = re.findall(r"'([\w.-]+)'", feat.group(1)) if feat else []
    out.append(expect(bool(ids) and all(i in rows for i in ids), ids, 'claims that exist', item='"Rebuilt from their method" shows'))
    opens = set(re.findall(r'data-open="([\w.-]+)"', ctx.src(P)))
    out.append(expect_eq(sorted(opens - set(rows)), [], item='claims the page text links to'))
    return out


def at_revision(ctx, rev, files):
    """A Ctx on the given files as they were at a revision of the site, or None without the git history."""
    tmp = Path(tempfile.mkdtemp(prefix='asis-verify-'))
    for f in files:
        r = subprocess.run(['git', '-C', str(ctx.repo), 'show', f'{rev}:{f}'], capture_output=True, timeout=60)
        if r.returncode:
            return None
        (tmp / f).write_bytes(r.stdout)
    return Ctx(repo=tmp, raw=tmp, work=tmp)


@claim('verify.fixes', S, 'Sixteen statements contradicted by the first run, none about the decode, all corrected: the page against the git history',
       quotes=[(P, 'Sixteen statements contradicted, then corrected'), (P, 'None concerns the decode itself: four telemetry cards, six statements about the designer (one of them in the README),'),
               (P, 'the description of the Noise tab, the exports of the mirror page and four facts the README stated about the site. All sixteen were'),
               (P, 'corrected the same day, and the next run found no contradiction.')])
def _(ctx):
    d = shown(ctx)
    F, (first, after) = history.FIXES, history.RUNS
    reg = {c.id: c for c in CLAIMS}
    out = [expect_eq(d['history'], {'before': history.BEFORE, 'after': history.AFTER, 'runs': history.RUNS, 'fixes': F},
                     item='the page shows asis_verify/history.py'),
           expect_eq((len(F), len({f['claim'] for f in F}), first['FAIL']), (16, 16, 16), item='sixteen corrections, sixteen claims, sixteen FAILs'),
           expect_eq(dict(Counter(f['area'] for f in F)), {'Telemetry': 4, 'Designer': 6, 'Analysis': 1, 'Mirror page': 1, 'README': 4},
                     item='four telemetry cards, six about the designer, the Noise tab, the mirror exports, four README facts'),
           expect_eq([f['claim'] for f in F if f['area'] == 'Designer' and f['file'] == 'README.md'], ['designer.clock-deep'],
                     item='one designer statement in the README'),
           expect_eq(sorted(f['claim'] for f in F if f['claim'] not in reg), [], item='every corrected claim is still checked'),
           expect_eq(sorted(f['claim'] for f in F if f['claim'] in reg and reg[f['claim']].module.endswith(('checks_message', 'checks_picture'))), [],
                     note='the decode and the drawing are checked by checks_message and checks_picture', item='none concerns the decode'),
           expect(all(sum(r[s] for s in STATUSES) == r['claims'] for r in history.RUNS) and after['PASS'] == first['PASS'] + first['FAIL']
                  and after['FAIL'] == 0 and all(after[s] == first[s] for s in ('WARN', 'INFO', 'SKIP')),
                  [(r['PASS'], r['FAIL'], r['WARN'], r['INFO'], r['SKIP']) for r in history.RUNS], 'the 16 FAILs become PASS, nothing else moves',
                  item='the two runs')]
    now_bad = [f['claim'] for f in F if not ctx.has_quote(f['file'], f['after']) or ctx.has_quote(f['file'], f['before'])]
    out.append(expect_eq(now_bad, [], note='the corrected words are on the site, the old ones are gone', item='this version'))
    files = sorted({f['file'] for f in F})
    old, new = at_revision(ctx, history.BEFORE, files), at_revision(ctx, history.AFTER, files)
    if old is None or new is None:
        out.append(SKIP('needs the git history of the site (a full clone)', item='the git history'))
        return out
    bad = [f['claim'] for f in F if not (old.has_quote(f['file'], f['before']) and not new.has_quote(f['file'], f['before'])
                                         and new.has_quote(f['file'], f['after']) and not old.has_quote(f['file'], f['after']))]
    out.append(expect_eq(bad, [], note=f'each old wording is in {history.BEFORE} and gone in {history.AFTER}; each new one the reverse',
                         item='the git history'))
    msg = subprocess.run(['git', '-C', str(ctx.repo), 'log', '-1', '--format=%s', history.AFTER], capture_output=True, text=True).stdout.strip()
    out.append(expect_eq(msg, 'Fix the 16 statements the claim checker contradicted', item=f'commit {history.AFTER}'))
    return out


@claim('verify.how-to-run', S, 'The instructions match the runner: its options, the files linked, where the telemetry capture is looked for',
       quotes=[(P, 'python3 verify_site.py --quick'), (P, 'git clone https://github.com/BatchDrake/ASignInSpace ../../ASignInSpace'),
               (P, 'The telemetry claims read the raw capture of the session (about 170 MB).'),
               (P, 'Clone it next to the site, where the checker looks for it, or give its path with --raw')])
def _(ctx):
    raw = Path(ctx.raw) if ctx.raw else None
    if raw is not None and (raw / '.git').exists():
        mb = sum(p.stat().st_size for p in raw.rglob('*') if p.is_file()) / 1e6
        size = expect(150 <= mb <= 190, f'{mb:.0f} MB', 'about 170 MB', 'the clone on disk, its .git included', item='size of the capture clone')
    else:
        size = SKIP('needs a git clone of the capture (--raw)', item='size of the capture clone')
    runner = (Path(__file__).resolve().parent.parent / 'verify_site.py').read_text(encoding='utf-8')
    parser = set(re.findall(r"add_argument\('(-[\w-]+)'", runner)) | set(re.findall(r"add_argument\('-\w', '(--[\w-]+)'", runner))
    table = ctx.src(P).split('<tbody id="options">', 1)[1].split('</tbody>', 1)[0]
    listed = set(re.findall(r'<code>(-{1,2}[\w-]+)', table))
    links = re.findall(re.escape(REPO) + r'/(?:blob|tree)/main/([\w./-]+)', ctx.src(P))
    missing = sorted({l for l in links if not (ctx.repo / l.rstrip('/')).exists()})
    looks = inspect.getsource(Ctx.__init__)
    return [expect_eq(sorted(listed - parser), [], item='options the page lists that the runner lacks'),
            expect_eq(sorted(parser - listed - {'--cpus', '--verbose'}), [], note='--cpus (pin to some CPUs) is left out', item='options of the runner the page omits'),
            expect_eq(missing, [], note=f'{len(set(links))} links into the repository', item='files linked on GitHub'),
            expect("self.repo.parent / 'ASignInSpace'" in looks, 'repo.parent / ASignInSpace' if "'ASignInSpace'" in looks else looks[:80],
                   'next to the site', item='default place of the capture'),
            size]


@claim('verify.independent', S, "Nothing runs the site's JavaScript, and every claim names the words of the site it checks",
       quotes=[(P, "Nothing here runs the site's JavaScript."), (P, 'Every claim names the exact words of the page that make it.')])
def _(ctx):
    base = Path(__file__).resolve().parent.parent
    src = {p.relative_to(base).as_posix(): p.read_text(encoding='utf-8') for p in base.rglob('*.py') if '__pycache__' not in p.parts}
    commands = sorted({m for s in src.values() for m in re.findall(r"subprocess\.\w+\(\s*\[\s*'([\w.-]+)'", s)} |
                      {m for s in src.values() for m in re.findall(r"run = lambda \*a: subprocess\.run\(\['([\w.-]+)'", s)})
    engines = sorted({f for f, s in src.items() if re.search(r'^\s*(?:import|from)\s+(?:execjs|py_mini_racer|quickjs|selenium|playwright|pyppeteer|dukpy|js2py)\b', s, re.M)
                      or re.search(r"\[\s*'(?:node|nodejs|deno|bun|chromium|google-chrome)'", s)})
    unquoted = sorted(c.id for c in CLAIMS if not c.quotes)
    return [expect_eq(commands, ['git'], note='the only program the checker starts', item='external commands'),
            expect_eq(engines, [], item='JavaScript engines or browsers'),
            expect_eq(unquoted, [], note=f'{len(CLAIMS)} claims, {sum(len(c.quotes) for c in CLAIMS)} quotes', item='claims without quoted words')]
