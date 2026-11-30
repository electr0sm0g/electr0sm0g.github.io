# verify/ — the site's claims, recomputed

`verify_site.py` takes the claims the site makes (numbers, counts, identities, statements of method, provenance),
registered one by one, and recomputes each from primary data: `binaire.bin`, the raw ExoMars TGO telemetry capture and chemistry
(RDKit). It never runs the site's JavaScript: every value is recomputed by an independent Python implementation,
and the words of the site that make each claim are checked to still be on the page. The page
[`asis-verify.html`](https://electr0sm0g.github.io/asis-verify.html) shows the results of its last full run.

```bash
python3 -m venv .venv && . .venv/bin/activate
pip install numpy pillow rdkit scipy          # RDKit for the chemistry, SciPy optional
python3 verify_site.py --quick                # skip the slow recomputations
python3 verify_site.py                        # everything that runs offline (a few minutes)
python3 verify_site.py --online               # also the references and the live site, byte for byte
python3 verify_site.py --only stereo,msg -v   # some sections, every sub-result
python3 verify_site.py --report report.md --json report.json --coverage
python3 verify_site.py --list                 # the registered claims
python3 verify_site.py --update-page          # write the results of this run into asis-verify.html
```

The exit code is 1 if any claim fails or raises.

## What a result means

| Status | Meaning |
|---|---|
| PASS | the recomputed value agrees with the site, at the precision the site prints |
| FAIL | the recomputation contradicts the site, or the quoted words are no longer on the page |
| WARN | agrees only loosely (a random draw several standard errors away, a slightly different definition), or the claim is not defined well enough to recompute |
| INFO | provenance: not recomputable; the supporting source was located in a saved corpus and quoted |
| SKIP | needs the network (`--online`) or data this run does not have, or slow and `--quick` was given |
| ERROR | the check itself failed; never counted as a pass |

`--coverage` lists, page by page, the sentences with a number that no claim quotes, so what is not checked is
visible.

## Data it reads

- the site: the folder above this one (`--repo` to point elsewhere);
- the raw telemetry capture, a clone of https://github.com/BatchDrake/ASignInSpace, looked for next to the site
  (`ASignInSpace/` or `asis-repo/`) or given with `--raw`; without it the telemetry claims are skipped;
- earlier results and a corpus of saved sources (`--work`): the official pages and Discord exports for the
  provenance claims, the DFT optical rotations of the mirror page (not recomputed: those runs take hours). They are
  not distributed with the site; without them those claims are skipped.

## Layout

```
verify_site.py            runner: options, report, coverage, --update-page
asis_verify/core.py       framework (claims, results, quotes), the automaton, decode, components, the drawing
                          read as chemistry, shared scans (compression clock, noise trials)
asis_verify/checks_*.py   one module per area of the site
asis_verify/history.py    the first run: the statements it contradicted and how each now reads
asis_verify/page.py       the results block of asis-verify.html (gzip + base64), written and read back
```

| Module | Covers |
|---|---|
| `checks_message.py` | the file, header and footer, the rule, decode = published image, conservation, round trip, hashes, census, compression clock, heavy-mass curve, noise robustness |
| `checks_picture.py` | size code, marks, molecules and names, families, kit vs chain, formula multisets, six points, assembly path, pentapeptides, the stereo channel |
| `checks_analysis.py` | the analysis, frontiers and space-time pages |
| `checks_designer.py` | the designer and zero-water pages |
| `checks_apid.py` | the telemetry page and its data, from the raw packets |
| `checks_chem3d.py` | the 3D kit, assembly lab and mirror pages, and the references |
| `checks_site.py` | files and links, page heads, preview card, icon, signature, the live site; provenance |
| `checks_readme.py` | what the README says about the site itself and the information budget |
| `checks_verify.py` | the checker's page: its results against a fresh run, the corrections against the git history |

## Writing a claim

See the docstring of `asis_verify/core.py`: a claim is a function that recomputes a value and compares it with
what the site says, registered with the exact words of the site that make it.
