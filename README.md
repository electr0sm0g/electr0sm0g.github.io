# A Sign in Space — Decoding a First-Contact Message

An interactive, build-less web exhibit that reconstructs, step by step, the decode of a
simulated extraterrestrial message, and what a blind decoder can and cannot recover from it.
Every page is a self-contained HTML instrument. The core checks (conservation, the 6625-step
round trip, the component census, the header rule, the footer count) are **recomputed live
from the raw transmitted bytes** (`binaire.bin`) in your browser; the curves and tables are
drawn from data embedded in the pages, computed offline from the same bytes.

> **The story in one line:** the 65 536-bit body of the transmission is not a bitmap but the
> seed of a reversible cellular automaton; run it exactly 6625 steps and the scrambled field
> condenses into five amino-acid constitution graphs plus six points — a molecular *kit* and its
> assembly topology — recovered by a receiver who only had to find the right generation.

*Etienne Lacoche · Researcher · etienne.lacoche@pm.me · https://electr0sm0g.github.io*

---

## Table of contents
1. [Scientific premise](#1-scientific-premise)
2. [Quick start](#2-quick-start)
3. [The pages (what each one does)](#3-the-pages)
4. [Shared engines & data assets](#4-shared-engines--data-assets)
5. [The verified science (ground truth)](#5-the-verified-science)
6. [Live re-derivation & provenance](#6-live-re-derivation--provenance)
7. [Design system](#7-design-system)
8. [Publishing (GitHub Pages)](#8-publishing)
9. [Repository layout](#9-repository-layout)

---

## 1. Scientific premise

"A Sign in Space" ([asignin.space](https://www.asignin.space)), a project by Daniela de Paulis,
SETI Institute artist-in-residence, with ESA, INAF and the Green Bank Observatory; the message was
composed by de Paulis with Giacomo Miceli and Roy Smits. On 24 May 2023 the ExoMars Trace Gas
Orbiter transmitted it toward Earth as a simulated ET message. This exhibit is a
**blind-decoder** account — what a receiver with no key can and cannot recover (the footer states
the number of generations; a compression clock also finds it without the footer). The narrative
arc, told across the pages:

1. **Framing is self-signalling.** The body is 65 536 = 2¹⁶ = 256 × 256 bits, the obvious square
   (where Arecibo's 1679 = 23 × 73 left only one possible frame), but read directly it is
   scattered noise: not a direct bitmap. A 10-byte header is a *worked example of the rule* —
   four successive 4×4 Margolus states; the footer encodes the iteration count in run-lengths
   (5 · 5 · 5 · 53 = 6625).
2. **The blind clock.** A compression / minimum-description-length proxy has a global minimum
   at **generation 6625** — where the scrambled field is most structured.
3. **The image resolves.** 625 active pixels condense into five compact clusters + six points;
   a connected-component census gives a clean size alphabet **{1, 3, 6, 7, 8}**.
4. **Pixel → atom, forced by valence.** Blob sizes {6, 7, 8} → {C, N, O}; only one assignment
   satisfies the drawn bond degrees (C reaches degree 4, N degree 3, O degree 2).
5. **Five monomers, forced by the graph.** Abu, Nva, Nle (the +CH₂ methylene ladder), plus
   mAsp (branched, 2 × COOH) and Dab (2 × NH₂).
6. **A kit, not a chain.** Peptide bonds are condensations (−1 O, −2 H each). The decode keeps
   **12 O and 52 H intact** across five disjoint molecules → the free kit, the zero-water
   maximum-composition fixed point.
7. **Six points = assembly topology.** Isolated pixels sit near pairwise midpoints, tracing an
   undirected path Abu–Nva–mAsp–Dab–Nle.
8. **The Ozma problem.** The constitution alone leaves 6 stereocenters → 2⁶ = 64 stereoisomers;
   twelve bent bond marks fix five of the six bits (64 → 2, a mirror pair). The last bit, which
   mirror image, has no channel in a flat picture.
9. **Robustness & limits.** Noise curves, blind decodability vs target complexity, the
   information ladder.

---

## 2. Quick start

No build step, no dependencies to install. Two ways to run:

**Locally**
```bash
# from the repository root
python3 -m http.server 8787
# then open http://localhost:8787/index.html
```
A local server is the reliable way to run it, since browsers restrict pages opened from
`file://`. The pages embed their data (the message and the telemetry session, as base64) and
fetch a single file: the stereo page reads the served `binaire.bin` to check it against its
embedded copy, a check it skips under `file://`.

**Checking the claims** — the claim checker in `verify/` (Python 3 with numpy and Pillow; RDKit for the
chemistry) recomputes what the pages say; see `asis-verify.html` for what it covers and its options.
```bash
cd verify && python3 verify_site.py --quick
```

**On the web** — the site is a static bundle; see [§8 Publishing](#8-publishing) for GitHub
Pages. Start at `index.html`; every tool but the 2D sandbox opens from its "Explore every step in 3D" cards
(each opens in a **new tab**).

Browser: any modern Chromium/Firefox/Safari. Three.js r128 is loaded from a CDN. The home page,
the stereo page, the mirror page and the two space-time pages (`margolus-*.html`) honour
`prefers-reduced-motion`; the other 3D pages keep their motion.

---

## 3. The pages

Thirteen standalone pages. `index.html` is the hub; every other page opens from its cards except the
2D sandbox (`margolus-2d-t-extrusion-3d.html`), which no page links.

### `index.html` — the narrative hub
Scroll-driven story of the whole decode over a fixed 3D molecular stage (starfield + nebula),
with inline figures at each step and a live **Verified** panel.
- **3D stage:** the five decoded monomers rendered from real MMFF94 geometry — ball-and-stick
  with CPK colours, van-der-Waals-proportional radii, **all 52 hydrogens shown**, and **double
  bonds drawn as double rods** (the 6 carbonyls).
- **Inline figures:** blind-clock curve, census histogram, zero-water staircase, noise curves.
- **Verified panel:** six cards. Four are recomputed in your browser: conservation and the round
  trip (6625 steps forward and back, the body's SHA-256 compared), the 8-connected census, the
  header rule, the footer count. Two cite offline results: the blind-clock Monte-Carlo null and
  the closed-loop 5/5 pixel → SMILES check. See [§6](#6-live-re-derivation--provenance).
- **Launch cards** open each tool in a new tab.

### `asis-kit-3d.html` — the 5-monomer kit in 3D
A ten-step interactive walkthrough of the kit: census → element assignment → the five monomers
→ assembly animation → chirality (wedges/rings) → why a kit and not a peptide.
- **Controls:** ‹ Prev / Next › steps, Settings, **▶ Assemble** animation, **↔ View the
  enantiomer**, drag-orbit / wheel-zoom, ← → to step.
- **Exports:** PNG (high-DPI), **SDF/MOL** (3D coordinates + bonds), JSON — all signed with
  embedded provenance.

### `asis-stereo.html` — the stereo channel
The stereochemistry carried by the drawing, re-derived live from the bytes: 12 of the 95 bond
segments are bent, two on each of the six stereocenters and nowhere else.
- **Views:** the decoded field with the bent marks and the stereocenters highlighted (hover any
  pixel, click a molecule to zoom on its stereocenter); the chance test (exact probabilities with
  a live random draw); the 64 → 2 stereoisomer grid under the two depth rules; a drag-to-turn
  relief view of each molecule; the six points and the chain they mark.
- **Verified panel:** every statement is an assertion recomputed in the browser.
- **Exports:** JSON (all derived numbers), PNG. Deep link: `?pol=W` selects the other depth rule.

### `asis-mirror.html` — the mirror pair
The two kits the drawing allows, in 3D, face to face through the picture itself. The decoded image,
recomputed from the bytes, is a sheet; the **L kit** (reading K, single pixel nearer) floats in front of
it and the **D kit** (reading W, wide end nearer) behind it, each molecule registered on its drawing.
- **Steps:** one picture (face-on, the two kits cast the same image) → two readings (dashed lines join
  each atom to its image across the picture) → no rotation makes them one (a D molecule turned onto its
  L twin: NH₂ and H trade places; only a reflection superposes them) → equal in all but handedness
  (energies, distances, signed volumes, torsions, CIP labels, computed [α]D) → which side is the front
  (from behind, the same pixels give the D kit).
- **Models:** RDKit 2026.09 / MMFF94, built from the drawn graph itself (every model atom is a drawn
  atom or H dot). For each reading, a separate conformer search (400 ETKDG conformers); the model is the
  minimum within 1 kcal/mol of the lowest that lies closest to that reading of the drawing. The D models
  are not reflections of the L ones; the page checks that they are mirror images.
- **Verified panel:** ten statements recomputed in the browser (the engine's statements, both readings,
  atom-by-atom registration, handedness from the coordinates, fit to each reading, reflection, same
  projection, non-superposability, distances).
- **Exports:** SDF for each kit, JSON (models and checks), PNG. Deep links: `?step=1…5`,
  `&mol=Abu|Nva|mAsp|Dab|Nle`, and on step 3 `&do=rotate|reflect`. Built by
  `work/mirror_pair/build_mirror_pair.py` and `make_page.py` (outside this repository).

### `asis-assembly-lab.html` — the assembly laboratory
Atom-exact census across assembly states: **Kit (5 free monomers)**, **Linear pentapeptide**,
**Cyclic pentapeptide**, and partial assemblies (1 or 2 bonds) — each with its C/N/O/H/heavy
counts, so you can watch condensation move the composition off the kit.
- **Controls:** Kit / Linear / Cyclic toggles, Clear, an ostensive sandbox.
- **Exports:** PNG, **MOL/SDF**, **STL** (3D-printable mesh).

### `asis-designer.html` — the message design studio
Inverse anti-cryptography: **draw a target**, choose a rule/depth, and get a real transmittable
`.bin` that is self-signalling. The footer gives the depth exactly (product of its run lengths),
and the cold reconstruction is verified. The page also tests whether the message is **blindly
decodable**: a blind compression clock (a coarse scan, then every generation around its lowest
point) either lands exactly on your chosen depth, lands close to it, or misses — the verdict says
which (the filled-disc preset is found exactly at 120 and missed at 6625: what decides it is whether the
depth falls on the clock's coarse scan, not how deep it is).
- **Controls:** drawing canvas, grid size (64–4096), dithering (Bayer4/Bayer8/Floyd–Steinberg/
  Atkinson/Otsu), rule picker, **Encode & verify ▸**, condensation-timeline replay.
- **Exports:** `.bin` (transmittable), PNG, JSON (with provenance), animated **GIF**, **WebM**
  video, **ZIP** of frame `.bin`s. The hand-off to a standalone full-screen viewer is switched
  off: that page (`asis-webgpu.html`) is not in this repository.

### `asis-analysis.html` — clock · cone · noise · proofs
Tabbed analysis dashboard.
- **Clock:** compressed-size curve over 20 000 generations with the minimum at 6625.
- **Cone:** the space-time cone of CA slices condensing to the amber t = 6625 floor.
- **Noise:** recovery of the 42 heavy atoms against the number of bit flips at generation 0 (0 to 8), at
  depth 6625 and at depth 100, 40 trials per point.
- **Proofs:** the same six cards as the index (four recomputed live, two cited offline).

### `asis-frontiers.html` — the information ladder
Static plots: (A) the **information ladder** — what the atom census leaves open, in bits (which
five monomers; the configuration bits the drawing carries or lacks); (B) **blind decodability vs
target complexity** on 32/48/64 grids; a **persistent-homology** panel; condensation energetics.
- **Export:** PNG (all panels).

### `asis-zero-water.html` — the zero-water figure
The publication figure: the kit as the maximum-composition fixed point, every assembly ≥ 1
water away, drawn as a staircase.
- **Exports:** PNG and **SVG** (vector, with embedded provenance comment).

### `asis-apid.html` — decoding every APID
A data-visualisation of the full ESA/TGO telemetry session — 13 494 packets across 25 APIDs
(application process IDs), plus 229 230 idle-fill packets on APID 0x7FF. Every claim is recomputed and adversarially re-verified against the
raw packet log.
- **Views:** packet timeline, memory-dump choreography (addresses climb 0 → 8212 =
  `binaire.bin`), telecommand acks, an interactive attitude/quaternion reconstruction (drag to
  orbit, sun-lit panels, boresight trail), and the memory map.
- **Exports:** none; the decoded session is in `apid_viz_data.json`.

### `asis-verify.html` — the claim checker
What `verify/verify_site.py` checks and what it found. The checker recomputes in Python, from primary data
(`binaire.bin`, the raw TGO telemetry, chemistry with RDKit), the claims of the pages, the README and the data
files one by one, and checks that the words making each claim are still on the page; it never runs the site's
JavaScript.
- **Views:** the results of its last full run, by section and claim by claim, with what was recomputed
  against what the page says (filter by status, section or text); the statements its first run contradicted
  and how each now reads; what it cannot check; how to run it.
- **Exports:** none; the results are embedded in the page (`verify_site.py --update-page` rewrites them).
  Deep link: `?claim=<id>` opens one claim.

### `margolus-3d-binaire-6625.html` — the real space-time volume
A three.js point-cloud of the **real** `binaire.bin` evolving as a 2D + t volume, the 625
conserved particles condensing into the image at t = 6625.
- **Controls:** Play/Pause, One step, t = 0 reset, → t = 6625 jump; history and speed sliders
  under Settings; orbit / zoom.

### `margolus-2d-t-extrusion-3d.html` — the automaton sandbox
A block-automaton explorer shown as a 2D + t extrusion point cloud: the decode's single-rotation
rule or Critters, on random seeds, with selectable grid, density and sampling. *(Not linked from
the index hub, but fully functional.)*
- **Controls:** Play/Pause, One step, Reset, Settings.

---

## 4. Shared engines & data assets

Reused across pages — do not reinvent.

| File | Exposes | Purpose |
|---|---|---|
| `asis-sota.js` | `ASISSota.{enhance, environment, polish, composer, starfield, nebula}` | three.js r128 post-processing (bloom/FXAA), matte materials, starfield + nebula backdrop. **Colour-true grade:** tone-mapping off, no sRGB re-encode, bloom a whisper. |
| `asis-fx.js` | `ASISFx.{overlay, aurora, bloom}` | DOM aurora backdrop, vignette, SVG-noise grain, optional scanline; a 2D-canvas additive-bloom compositor. |
| `asis-refs.js` | `window.ASIS_REFS` — `monomers`, `refs`, `groups`, `abioticLabel`, `refLink()`, `monomerLine()`, `sectionHTML()`, `chemblURL()` | Single source of truth for chemistry (ChEMBL, EMBL-EBI) and literature (PubMed/DOI) citations. |
| `asis-stereo.js` | `window.ASISStereo` — `analyse()`, `decode()`, `step()`, `components()` | Drawing → bond graph → stereocenters → bent marks → CIP labels under both depth rules; chance model; six-point gap table. No DOM: also runs under Node. |
| `asis-proofs.js` | `window.ASISProofs` — `derive()`, `payload()`, `census()`, `pack()`, `TSTAR`, `POP`, `N` | Embeds `binaire.bin` as base64 + the exact CA stepper and its inverse; `derive()` recomputes the decode live in-browser (conservation, round trip, census, header rule, footer count). The stepper and the header/footer checks are internal. |

**Data assets**
- `binaire.bin` — 8212 bytes. The 8192 central bytes are the real 256×256 message (MSB-first);
  the 10-byte header + 10-byte footer are the self-signalling frame. **The ground truth.**
  SHA-256 of the file `3239ac27…7c589984`; of the 8192-byte body `2efe68c4…5a149034` (the hash
  the round-trip cards compare).
- `apid_viz_data.json` — the decoded TGO telemetry session for `asis-apid.html`.
- `image_decodee_t6625.png` — the decoded bit-plane image at generation 6625.
- `asis-references.json` — machine-readable citation export: 5 monomers, 23 references,
  6 groups, 4 provenance fields (generated from `asis-refs.js`).

---

## 5. The verified science

Every number below was independently re-derived from `binaire.bin` for this project; the
conservation, the round trip, the census, the header and the footer are also recomputed live in
the browser (see [§6](#6-live-re-derivation--provenance)).

**The cellular automaton**
- **Rule:** reversible Margolus block automaton, single-rotation clockwise; block offset flips
  each step (`off = generation & 1`); a 2×2 block rotates iff its active-pixel count is exactly 1.
- **Grid:** 256 × 256, toroidal. **Target generation:** 6625.
- **Conservation:** 625 active pixels, conserved at every generation.
- **Reversibility:** forward 6625 then backward 6625 (the same blocks, rotated counter-clockwise)
  returns the seed **bit-for-bit**; the pages redo this round trip on every visit and compare the
  body's SHA-256 before and after.

**The header & footer (self-signalling frame)**
- Header = `ff ff 06 90 28 41 44 88 44 88`: `ff ff` fiducial + four 16-bit words that are four
  successive 4×4 Margolus states — the message teaching its own rule.
- Footer = `f8 3e 00 00 00 00 00 00 0f ff`: run-lengths 5 · 5 · 5 · 53 = **6625**, the iteration
  count.

**The census at generation 6625** (8-connected components)
- **{1: 58, 3: 95, 6: 24, 7: 6, 8: 12}** = 195 components, 625 pixels; size alphabet {1,3,6,7,8}.
- 42 heavy atoms: size-6 → C (24), size-7 → N (6), size-8 → O (12) ⇒ aggregate **C₂₄N₆O₁₂**.
- 58 singletons = **52 hydrogens** + **6 assembly points**; the 95 size-3 components are the
  drawn bond segments.
- "Heavy mass 282" = the heavy-blob **pixel** count (24·6 + 6·7 + 12·8), not a molecular weight.

**The five monomers** (ChEMBL identities, MMFF94 geometries)

| Code | Name | Formula | Stereocenters | Origin |
|---|---|---|---|---|
| Abu | 2-aminobutyric acid | C₄H₉NO₂ | 1 | meteoritic + spark-discharge |
| Nva | norvaline | C₅H₁₁NO₂ | 1 | meteoritic + spark-discharge |
| Nle | norleucine | C₆H₁₃NO₂ | 1 | listed as meteoritic + spark-discharge |
| mAsp | 3-methylaspartic acid | C₅H₉NO₄ | 2 | listed as meteoritic; not a spark-discharge product. Drawn as the erythro isomer (the glutamate-mutase metabolite is L-threo) |
| Dab | 2,4-diaminobutyric acid | C₄H₁₀N₂O₂ | 1 | meteoritic (Murchison) + spark-discharge; also cyanobacterial |

Sources: Kvenvolden et al. 1971 and Meierhenrich et al. 2004 (Murchison), Ring et al. 1972
(spark discharge), Georgiou 2018, Table 1 (meteoritic α-amino acids) — see `asis-refs.js`.

Abu → Nva → Nle is the +CH₂ methylene ladder. **6 stereocenters total → 2⁶ = 64 stereoisomers
(32 enantiomeric pairs)** for the constitution alone; the drawing narrows this to 2 (below).

**The stereo channel** (`asis-stereo.html`)
- Of the 95 size-3 segments, **83 are straight and 12 are bent**. The 12 bent ones lie on bonds
  of the six stereocenters, **two per center, one pointing each way**, and nowhere else. Of the
  5.5 × 10¹⁴ ways to choose 12 segments among 95, 11 664 do that: **P = 2 × 10⁻¹¹**.
- Read as depth cues they fix every center relative to the others: the five α-carbons share one
  handedness (one identical pixel template) and mAsp is the **erythro** isomer. **64 → 2**
  stereoisomers, a mirror pair: (S)-Abu, (S)-Nva, (S)-Nle, (S)-Dab, (2S,3R)-mAsp if the single
  pixel of the mark is the near end (the reading proposed on the project's Discord in June 2024),
  its mirror image if the wide end is. Not confirmed by the authors of the message.
- The 3D models (the five monomers, the linear and the cyclic pentapeptide) show the first of
  these two; **View the enantiomer** shows the other.
- **The mirror pair** (`asis-mirror.html`) shows both at once. Lifting the drawing into 3D by one
  reading or the other gives two kits that are reflections of each other through the picture plane:
  seen face-on they cast the same picture, so no computation on the bytes can tell them apart. The
  D models, from their own conformer search, coincide with the reflected L models (rms < 0.001 Å);
  the best rotation leaves 1.37–2.03 Å. Only signed quantities differ, among them the computed
  optical rotation ((2S,3R)-mAsp +92, its mirror image −92; earlier work, not a measurement).

**Closed-loop pixel → structure validation.** Reconstructing each monomer's bond graph from the
pixel field (37 heavy–heavy edges + 6 carbonyl second-strokes + 52 bonds to hydrogen = 95
size-3 segments) yields graphs that are element-labelled **graph-isomorphic to the MMFF94
reference for 5/5 monomers**, and RDKit canonical SMILES match the reference **5/5**.

**The key claims, with their honest strength**
- **Kit vs chain** is settled by the census (12 O / 52 H intact vs 8 O / 44 H for a linear
  pentapeptide). The kit is the zero-water maximum-composition fixed point.
- **Assembly topology** Abu–Nva–mAsp–Dab–Nle is the best-of-60 Hamiltonian path (residual 40.3
  px vs 67.8 for the runner-up; six points near pairwise midpoints, p ≈ 0.0014). Best-*supported*,
  not proven certain.
- **Identity** is fixed by the *drawn bond graph*, not the census: the census alone is a coarse
  invariant — 25 856 combinations of five formulae (repeats allowed), taken from the 710
  amino-acid-like formulae with C 1–12, H ≥ 1, N 1–4, O 2–6 and 1 to 3 rings or double bonds, add
  up to C₂₄H₅₂N₆O₁₂ (14.7 bits of ambiguity; each formula also stands for several isomers).
- **The Ozma limit is representational, not bandwidth — and it is one bit, not six.** The
  positional channel holds ~5087 bits; a 2D constitution encodes ~21.5; chirality needs 6 bits.
  The bent marks carry 5 of them (the relative configuration); the sixth, which mirror image, is
  not encodable in a flat picture without a convention shared with the sender.
- **The blind clock minimum at 6625 is real.** A gzip complexity dip ~19 % below baseline; across
  60 random 625-pixel seeds the deepest null dip is far shallower (Monte-Carlo P < 0.017).

---

## 6. Live re-derivation & provenance

Five of the claims above are **recomputed in your browser** by `asis-proofs.js`, which embeds the
raw bytes, the exact stepper and its inverse. The **Verified** section on `index.html` and the
**Proofs** tab on `asis-analysis.html` show six cards:

- **LIVE** (recomputed on page load): conservation, and the round trip — 6625 steps forward, then
  6625 steps of the inverse rule, compared with the seed bit for bit and through the SHA-256 of
  the 8192-byte body; 8-connected census; header-rule check (four 4×4 states); footer run-length
  product = 6625.
- **OFFLINE** (saved results, method + counts stated): the blind-clock Monte-Carlo null
  (P < 0.017); the closed-loop pixel → SMILES validation (5/5, a deterministic RDKit check).

The other figures (clock curve, cone, noise curves, tables) are drawn from data embedded in the
pages, computed offline from the same bytes. The stereo page recomputes its whole analysis from
the bytes in the browser (`asis-stereo.js`).

Outside the browser, `verify/verify_site.py` recomputes the claims of every page in Python, from the same
bytes, the raw telemetry and RDKit, and reports what it cannot recompute; `asis-verify.html` shows its results.

Exports carry their attribution where the format allows it (a transmittable `.bin` holds only the message):
the author or the site address is written into every other exported file, and the JSON exports of the kit,
stereo and mirror pages, like the mirror page's SDF, also record the source and an ISO 8601 export time.

---

## 7. Design system

- **Palette:** `--bg #060913` · amber `#ffc857` · cyan `#52b6e8` · rose `#ff5db0` · violet
  `#c79bff` · green `#7bd88f`.
- **Fonts:** Michroma (display), IBM Plex Sans (body), IBM Plex Mono (data).
- **CPK atom colours:** C `#4a4f5c`, N `#4f74ff`, O `#ff4d4d`, H `#e6ecf7`.
- **Visual grade — fidelity first:** tone-mapping off, no sRGB re-encode, bloom gated to genuine
  highlights only, matte materials, perceptual colormaps with colorbars for continuous fields.
  More information per pixel, not more glow.
  
---

## 8. Publishing

The site is a static bundle served by GitHub Pages from the root of the `main` branch of
`electr0sm0g/electr0sm0g.github.io`, at https://electr0sm0g.github.io. There is no build step: a
push to `main` redeploys it. Keep the pages, scripts and data at the repository root, since the
pages load the shared scripts by relative path; only the claim checker, which no page loads, has a
folder of its own (`verify/`).

Every page's `<head>` carries a description, Open Graph tags and the site icon. Link previews
(Discord, Slack, X, messaging apps) use the same card for every page, `og-image.png`: the body of
`binaire.bin` read directly, then the same bits at generation 6625. Its address in the tags is absolute
(`https://electr0sm0g.github.io/og-image.png`), so previews show it only once it is published. The
icon (`favicon.svg`, `favicon.ico`, `apple-touch-icon.png`) is the decoded layout itself: the
five molecules of generation 6625 as five amber pixels at their real positions.

---

## 9. Repository layout

```
index.html                        Narrative hub + 3D molecular stage + Verified panel
asis-kit-3d.html                  10-step 3D kit walkthrough (PNG/SDF/JSON export)
asis-stereo.html                  The stereo channel: bent marks, chance test, 64 → 2 (JSON/PNG)
asis-mirror.html                  The mirror pair: L and D kits through the picture (SDF/JSON/PNG)
asis-assembly-lab.html            Kit ⇌ peptide atom-exact census (PNG/MOL/STL)
asis-designer.html                Message design studio (.bin/PNG/JSON/GIF/WebM/ZIP)
asis-analysis.html                Clock · cone · noise · proofs (tabbed)
asis-frontiers.html               Information ladder plots (PNG)
asis-zero-water.html              Zero-water fixed-point figure (PNG/SVG)
asis-apid.html                    TGO telemetry: every APID decoded
asis-verify.html                  The claim checker: what verify/verify_site.py checks and found
margolus-3d-binaire-6625.html     Real bit-plane space-time point cloud
margolus-2d-t-extrusion-3d.html   Block-automaton sandbox (2D+t extrusion)

asis-sota.js                      three.js post-processing + starfield/nebula engine
asis-fx.js                        DOM aurora / vignette / grain / 2D bloom
asis-refs.js                      Chemistry + literature citations (ChEMBL/PubMed)
asis-proofs.js                    Embedded bytes + exact CA stepper (live re-derivation)
asis-stereo.js                    Drawing → stereocenters → bent marks → configuration (no DOM)
asis-references.json              Machine-readable citation export

binaire.bin                       The transmitted message (8212 bytes) — ground truth
apid_viz_data.json                Decoded TGO telemetry session
image_decodee_t6625.png           The decoded image at generation 6625
og-image.png                      Link-preview card (body read directly → generation 6625)
favicon.svg, favicon.ico          Site icon: the five molecules of generation 6625
apple-touch-icon.png              The same icon for phone home screens (180 × 180)
LICENSE                           Apache License 2.0

verify/verify_site.py             Claim checker (Python): recomputes every claim of the site
verify/asis_verify/               Its modules: core.py (framework, automaton) + one checks_*.py per area
verify/README.md                  How to run the checker and read its results
```

The code is released under the Apache License 2.0 (see `LICENSE`).

---

*The reconstruction of the pixel pattern is exact and machine-verified (a SHA-256 round-trip).
Its reading as chemistry is inferred, and its resolution is bounded — the exhibit is careful
throughout to separate what is proven from what is best-supported.*
