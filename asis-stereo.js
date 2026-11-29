/* asis-stereo.js — the stereo channel of the ASIS message, derived from the 8212 transmitted bytes.
   No DOM, no dependency: runs in a browser (window.ASISStereo) and in Node (module.exports).

   Conventions
     raster  body bits most-significant first, row by row: img[y*256 + x]; x = column (right), y = row (down).
             This is the orientation of the official decoded image.
     rule    Margolus block automaton: a 2x2 block holding exactly one live cell turns it by a quarter
             turn; the block partition shifts by one cell every generation.
     depth   polarity K ("apex in front"): on a bent 3-pixel mark the single pixel is nearer the viewer
             than the two-pixel side (rule posted by __kaycee__, ASIS Discord, 2024-06-13);
             polarity W ("wide end in front") is the opposite, the reading of a solid wedge.

   Every statement is recorded in result.checks = [{name, ok, value}]; result.ok is their conjunction. */
(function (global) {
  'use strict';
  const N = 256;
  const SHA256 = '3239ac27d714bc4490959027e1e6adde51b091c7b0cfda5270ec80d47c589984';
  const ELEMENT = {1: 'H', 6: 'C', 7: 'N', 8: 'O'};
  const VALENCE = {1: 1, 6: 4, 7: 3, 8: 2};
  const NAMES = {C4N1O2: 'Abu', C5N1O2: 'Nva', C6N1O2: 'Nle', C4N2O2: 'Dab', C5N1O4: 'mAsp'};
  const FULL = {Abu: '2-aminobutanoic acid', Nva: '2-aminopentanoic acid (norvaline)',
    Nle: '2-aminohexanoic acid (norleucine)', Dab: '2,4-diaminobutanoic acid', mAsp: '3-methylaspartic acid'};
  const CHAIN = ['Abu', 'Nva', 'mAsp', 'Dab', 'Nle'];

  // ------------------------------------------------------------------ decode
  function unpack(raw) {
    const g = new Uint8Array(N * N);
    for (let i = 0; i < 8192; i++) { const b = raw[10 + i]; for (let k = 0; k < 8; k++) g[i * 8 + k] = (b >> (7 - k)) & 1; }
    return g;
  }
  function step(g, t) {                       // in place; bottom-left -> top-left -> top-right -> bottom-right
    const off = t & 1;
    for (let by = 0; by < N; by += 2) for (let bx = 0; bx < N; bx += 2) {
      const y0 = (by + off) % N, x0 = (bx + off) % N, y1 = (y0 + 1) % N, x1 = (x0 + 1) % N;
      const ia = y0 * N + x0, ib = y0 * N + x1, ic = y1 * N + x0, id = y1 * N + x1;
      const a = g[ia], b = g[ib], c = g[ic], d = g[id];
      if (a + b + c + d === 1) { g[ia] = c; g[ib] = a; g[ic] = d; g[id] = b; }
    }
  }
  function footerRuns(raw) {
    const bits = [];
    for (let i = raw.length - 10; i < raw.length; i++) for (let k = 0; k < 8; k++) bits.push((raw[i] >> (7 - k)) & 1);
    const runs = []; let k = 0;
    for (let i = 1; i <= bits.length; i++) if (i === bits.length || bits[i] !== bits[k]) { runs.push(i - k); k = i; }
    return runs;
  }
  function popcount(g) { let s = 0; for (let i = 0; i < g.length; i++) s += g[i]; return s; }
  function generationsOf(raw) { const r = footerRuns(raw); return r[0] * r[1] * r[2] * r[3]; }
  function decode(raw) {
    const g = unpack(raw), T = generationsOf(raw);
    for (let t = 0; t < T; t++) step(g, t);
    return g;
  }

  // ------------------------------------------------------------------ small helpers
  function components(img) {                  // 8-connected, each sorted by x then y, in raster order of discovery
    const seen = new Uint8Array(N * N), out = [];
    for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) {
      if (!img[y * N + x] || seen[y * N + x]) continue;
      seen[y * N + x] = 1;
      const stack = [[x, y]], comp = [];
      while (stack.length) {
        const [cx, cy] = stack.pop(); comp.push([cx, cy]);
        for (let dx = -1; dx <= 1; dx++) for (let dy = -1; dy <= 1; dy++) {
          const nx = cx + dx, ny = cy + dy;
          if (nx >= 0 && nx < N && ny >= 0 && ny < N && img[ny * N + nx] && !seen[ny * N + nx]) { seen[ny * N + nx] = 1; stack.push([nx, ny]); }
        }
      }
      comp.sort((p, q) => p[0] - q[0] || p[1] - q[1]);
      out.push(comp);
    }
    return out;
  }
  function cmpKey(a, b) {                      // Python-style comparison of nested lists of numbers
    if (!Array.isArray(a)) return a - b;
    for (let i = 0; i < Math.min(a.length, b.length); i++) { const c = cmpKey(a[i], b[i]); if (c) return c; }
    return a.length - b.length;
  }
  function comb(n, k) { let r = 1n; for (let i = 1n; i <= BigInt(k); i++) r = r * (BigInt(n) - BigInt(k) + i) / i; return r; }
  function pairs(list) { const out = []; for (let i = 0; i < list.length; i++) for (let j = i + 1; j < list.length; j++) out.push([list[i], list[j]]); return out; }
  const hyp = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1]);

  function dashEnds(px) {
    const [[x1, y1], [x2, y2], [x3, y3]] = px;
    if ((x2 - x1) * (y3 - y1) - (y2 - y1) * (x3 - x1) === 0) {
      const d = [x3 - x2, y3 - y2];
      return {bent: false, ends: [{anchor: [x3, y3], step: d}, {anchor: [x1, y1], step: [-d[0], -d[1]]}]};
    }
    const apex = px.find(p => px.every(q => q === p || Math.max(Math.abs(p[0] - q[0]), Math.abs(p[1] - q[1])) === 1));
    const base = px.filter(q => q !== apex);
    const mid = [(base[0][0] + base[1][0]) / 2, (base[0][1] + base[1][1]) / 2];
    const u = [apex[0] - mid[0], apex[1] - mid[1]];
    return {bent: true, apex, ends: [{anchor: apex, step: u}, {anchor: mid, step: [-u[0], -u[1]]}]};
  }

  // ------------------------------------------------------------------ analysis
  function analyse(raw, decoded) {
    const checks = [];
    const check = (name, ok, value) => { checks.push({name, ok: !!ok, value: value === undefined ? '' : String(value)}); return !!ok; };
    const need = (ok, msg) => { if (!ok) throw new Error('ASIS stereo analysis stopped: ' + msg); };

    const runs = footerRuns(raw), generations = runs[0] * runs[1] * runs[2] * runs[3];
    check('footer run lengths 5, 5, 5, 53, 12 give 5 x 5 x 5 x 53 = 6625 generations', runs.join(',') === '5,5,5,53,12' && generations === 6625, generations);
    const seed = unpack(raw), img = decoded || decode(raw);
    check('625 pixels before and after the 6625 generations', popcount(seed) === 625 && popcount(img) === 625, popcount(seed) + ' -> ' + popcount(img));

    const comps = components(img), census = {};
    comps.forEach(c => { census[c.length] = (census[c.length] || 0) + 1; });
    check('component census {1: 58, 3: 95, 6: 24, 7: 6, 8: 12}', JSON.stringify(census) === '{"1":58,"3":95,"6":24,"7":6,"8":12}', JSON.stringify(census));
    let firstBlock = null;
    for (let r = 0; r < N - 1 && !firstBlock; r++) for (let c = 0; c < N - 1; c++) if (img[r * N + c] && img[r * N + c + 1] && img[(r + 1) * N + c] && img[(r + 1) * N + c + 1]) { firstBlock = [r, c]; break; }
    check('orientation: first full 2x2 block at row 40, column 65 = header bytes 5 and 6', firstBlock && firstBlock[0] === 40 && firstBlock[1] === 65 && raw[4] === 40 && raw[5] === 65, firstBlock);
    // the eight orientations of the raster (dihedral group): only the published one puts that block at header bytes 5-6
    const views = [(x, y) => [x, y], (x, y) => [y, x], (x, y) => [N - 1 - x, y], (x, y) => [x, N - 1 - y],
      (x, y) => [N - 1 - y, x], (x, y) => [N - 1 - x, N - 1 - y], (x, y) => [y, N - 1 - x], (x, y) => [N - 1 - y, N - 1 - x]];
    const firstOf = f => {
      for (let r = 0; r < N - 1; r++) for (let c = 0; c < N - 1; c++)
        if ([[c, r], [c + 1, r], [c, r + 1], [c + 1, r + 1]].every(([x, y]) => { const [u, v] = f(x, y); return img[v * N + u]; })) return [r, c];
      return null;
    };
    const firsts = views.map(firstOf), matching = firsts.filter(fb => fb && fb[0] === raw[4] && fb[1] === raw[5]).length;
    check('of the 8 orientations of the raster, only the published one puts that block at header bytes 5 and 6', matching === 1 && firsts[0] && firsts[0][0] === raw[4] && firsts[0][1] === raw[5], matching + ' of 8 match');

    const atoms = comps.filter(c => c.length >= 6), dots = comps.filter(c => c.length === 1).map(c => c[0]), dashes = comps.filter(c => c.length === 3);
    need(atoms.length === 42 && dots.length === 58 && dashes.length === 95, 'unexpected number of atoms, dots or marks');
    const owner = new Map(), atomPixels = [];
    atoms.forEach((c, i) => c.forEach(p => { owner.set(p[1] * N + p[0], {kind: 'a', i}); atomPixels.push([p[0], p[1], i]); }));
    dots.forEach((p, i) => owner.set(p[1] * N + p[0], {kind: 'd', i}));

    function target(anchor, stp) {
      const fx = anchor[0] + 2 * stp[0], fy = anchor[1] + 2 * stp[1];   // one empty pixel, then the neighbour
      let cand = [];
      for (let dx = -1; dx <= 1; dx++) for (let dy = -1; dy <= 1; dy++) {
        const o = owner.get((fy + dy) * N + (fx + dx));
        if (o) cand.push([Math.hypot(dx, dy), o]);
      }
      if (!cand.length) {                      // second mark of a double bond: it runs beside the atoms
        for (const [px, py, i] of atomPixels) {
          const d = Math.hypot(px - fx, py - fy);
          if (d <= 3.2 && (px - anchor[0]) * stp[0] + (py - anchor[1]) * stp[1] > 0) cand.push([d, {kind: 'a', i}]);
        }
      }
      need(cand.length > 0, 'a mark with a free end at ' + anchor);
      cand.sort((p, q) => p[0] - q[0]);
      const best = cand.filter(c => c[0] === cand[0][0]).map(c => c[1].kind + c[1].i);
      need(new Set(best).size === 1, 'ambiguous end at ' + anchor);
      return cand[0][1];
    }

    const Z = atoms.map(c => c.length);
    const xy = atoms.map(c => [c.reduce((s, p) => s + p[0], 0) / c.length, c.reduce((s, p) => s + p[1], 0) / c.length]);
    const marks = [], heavyPairs = new Map(), hOf = new Map();
    dashes.forEach(px => {
      const g = dashEnds(px), e = g.ends.map(en => target(en.anchor, en.step));
      const kinds = e.map(o => o.kind).sort().join('');
      need(kinds === 'aa' || kinds === 'ad', 'a mark that joins two dots');
      const m = {pixels: px, bent: g.bent, ends: e};
      if (g.bent) { m.apex = g.apex; m.apexEnd = e[0]; m.baseEnd = e[1]; }
      if (kinds === 'aa') { const key = Math.min(e[0].i, e[1].i) + '-' + Math.max(e[0].i, e[1].i); heavyPairs.set(key, (heavyPairs.get(key) || 0) + 1); }
      else { const a = e.find(o => o.kind === 'a').i, d = e.find(o => o.kind === 'd').i; need(!hOf.has(d), 'a hydrogen dot reached twice'); hOf.set(d, a); }
      marks.push(m);
    });
    const nHeavyDashes = [...heavyPairs.values()].reduce((s, v) => s + v, 0);
    const doubles = [...heavyPairs.entries()].filter(e => e[1] === 2).map(e => e[0].split('-').map(Number));
    check('43 marks between heavy atoms, 52 to hydrogens, 37 bonded pairs', nHeavyDashes === 43 && hOf.size === 52 && heavyPairs.size === 37, nHeavyDashes + ', ' + hOf.size + ', ' + heavyPairs.size);
    check('six double bonds, all C=O', doubles.length === 6 && doubles.every(([a, b]) => [Z[a], Z[b]].sort().join() === '6,8'), doubles.length);
    const pointIdx = dots.map((p, i) => i).filter(i => !hOf.has(i));
    check('six isolated pixels', pointIdx.length === 6, pointIdx.length);

    const hDots = [...hOf.keys()].sort((a, b) => a - b), hid = new Map(hDots.map((d, k) => [d, atoms.length + k]));
    const Zall = Z.concat(hDots.map(() => 1)), pos = xy.concat(hDots.map(d => [dots[d][0], dots[d][1]]));
    const nbr = Zall.map(() => []);
    heavyPairs.forEach((order, key) => { const [a, b] = key.split('-').map(Number); nbr[a].push([b, order]); nbr[b].push([a, order]); });
    hOf.forEach((a, d) => { nbr[a].push([hid.get(d), 1]); nbr[hid.get(d)].push([a, 1]); });
    check('every valence is satisfied (C 4, N 3, O 2, H 1)', nbr.every((l, i) => l.reduce((s, e) => s + e[1], 0) === VALENCE[Zall[i]]), Zall.length + ' atoms');

    const molOf = new Map(), mols = [];
    for (let i = 0; i < atoms.length; i++) {
      if (molOf.has(i)) continue;
      const stack = [i], members = []; molOf.set(i, mols.length);
      while (stack.length) { const a = stack.pop(); members.push(a); nbr[a].forEach(([b]) => { if (!molOf.has(b)) { molOf.set(b, mols.length); stack.push(b); } }); }
      const cnt = {C: 0, H: 0, N: 0, O: 0}; members.forEach(a => { cnt[ELEMENT[Zall[a]]]++; });
      const name = NAMES['C' + cnt.C + 'N' + cnt.N + 'O' + cnt.O];
      need(name, 'an unexpected molecule');
      mols.push({name, full: FULL[name], atoms: members.sort((a, b) => a - b), formula: ['C', 'H', 'N', 'O'].map(el => el + (cnt[el] > 1 ? cnt[el] : '')).join('')});
    }
    const nameOf = a => mols[molOf.get(a)].name;
    check('five molecules: Abu, Nva, Nle, Dab, mAsp', mols.map(m => m.name).sort().join() === 'Abu,Dab,Nle,Nva,mAsp', mols.map(m => m.name + ' ' + m.formula).join(', '));

    function spheres(centre, first, depth) {    // CIP: atomic numbers sphere by sphere, duplicates for double bonds
      const out = [[Zall[first]]]; let frontier = [[first, centre]];
      for (let s = 0; s < (depth || 5); s++) {
        const zs = [], nxt = [];
        for (const [node, parent] of frontier) {
          if (node === null) continue;
          for (const [b, order] of nbr[node]) {
            if (b !== parent) { zs.push(Zall[b]); nxt.push([b, node]); }
            for (let d = 1; d < order; d++) { zs.push(Zall[b]); nxt.push([null, null]); }
          }
        }
        out.push(zs.sort((p, q) => q - p)); frontier = nxt;
      }
      return out;
    }
    const centres = [];
    for (let i = 0; i < atoms.length; i++) {
      if (Zall[i] !== 6 || nbr[i].length !== 4) continue;
      const keyed = nbr[i].map(([b]) => ({b, key: spheres(i, b)}));
      if (new Set(keyed.map(k => JSON.stringify(k.key))).size !== 4) continue;
      keyed.sort((p, q) => cmpKey(q.key, p.key));
      centres.push({atom: i, ranked: keyed.map(k => k.b), mol: nameOf(i), role: nbr[i].some(([b]) => Zall[b] === 7) ? 'C2' : 'C3'});
    }
    check('six stereocenters: one in Abu, Nva, Nle, Dab, two in mAsp', centres.length === 6 && centres.map(c => c.mol).sort().join() === 'Abu,Dab,Nle,Nva,mAsp,mAsp', centres.map(c => c.mol + ' ' + c.role).join(', '));

    const atomId = o => o.kind === 'a' ? o.i : hid.get(o.i);
    const cset = new Set(centres.map(c => c.atom)), bent = marks.filter(m => m.bent), perCentre = new Map(centres.map(c => [c.atom, []]));
    let stray = 0;
    bent.forEach(m => {
      const a = atomId(m.apexEnd), b = atomId(m.baseEnd), hit = [a, b].filter(x => cset.has(x));
      if (hit.length !== 1) { stray++; return; }
      const c = hit[0], other = a === c ? b : a;
      let el = ELEMENT[Zall[other]]; if (el === 'C') el = 'CH3';
      perCentre.get(c).push({apexAtCentre: a === c, substituent: other, element: el, apex: m.apex, pixels: m.pixels, mark: marks.indexOf(m)});
    });
    check('12 of the 95 marks are bent, 83 are straight', bent.length === 12 && marks.length - bent.length === 83, bent.length + ' bent');
    check('every bent mark lies on a bond of exactly one stereocenter', stray === 0, stray + ' elsewhere');
    check('every stereocenter carries exactly two bent marks, one pointing each way', centres.every(c => { const g = perCentre.get(c.atom); return g.length === 2 && g[0].apexAtCentre !== g[1].apexAtCentre; }), [...perCentre.values()].map(g => g.length).join(','));
    centres.forEach(c => { c.glyphs = perCentre.get(c.atom); });

    // chance placement: 12 bent marks drawn at random among the 95
    const incident = new Map(centres.map(c => [c.atom, marks.map((m, k) => k).filter(k => marks[k].ends.some(o => atomId(o) === c.atom))]));
    const onCentre = new Set([].concat(...incident.values()));
    const observed = marks.map((m, k) => k).filter(k => marks[k].bent).join(',');
    const twoEach = new Set();
    (function rec(k, chosen) {
      if (k === centres.length) {
        const s = [...new Set(chosen)].sort((a, b) => a - b);
        if (s.length === 12 && centres.every(c => incident.get(c.atom).filter(m => s.includes(m)).length === 2)) twoEach.add(s.join(','));
        return;
      }
      for (const p of pairs(incident.get(centres[k].atom))) rec(k + 1, chosen.concat(p));
    })(0, []);
    const ways = comb(95, 12);
    const nullModel = {ways: ways.toString(), twoPerCentre: twoEach.size, probability: twoEach.size / Number(ways), marksOnCentres: onCentre.size,
      allOnCentres: Number(comb(onCentre.size, 12)) / Number(ways),
      pmf: Array.from({length: 13}, (_, k) => Number(comb(onCentre.size, k) * comb(95 - onCentre.size, 12 - k)) / Number(ways))};
    check('each stereocenter has four marks; the observed placement is one of the "two per center" sets', [...incident.values()].every(v => v.length === 4) && twoEach.has(observed), twoEach.size + ' sets of ' + ways.toString());

    const straightDirs = {};
    marks.filter(m => !m.bent).forEach(m => {
      const p = m.pixels, kind = p[0][1] === p[2][1] ? 'horizontal' : p[0][0] === p[2][0] ? 'vertical' : 'diagonal';
      const pair = m.ends.map(o => o.kind === 'd' ? 'H' : ELEMENT[Z[o.i]]).sort().join('-');
      (straightDirs[kind] = straightDirs[kind] || {})[pair] = ((straightDirs[kind] || {})[pair] || 0) + 1;
    });
    const sum = o => Object.values(o || {}).reduce((s, v) => s + v, 0);
    check('bonds in the same directions elsewhere are straight (8 horizontal, 1 vertical)', sum(straightDirs.horizontal) === 8 && sum(straightDirs.vertical) === 1, JSON.stringify({horizontal: straightDirs.horizontal, vertical: straightDirs.vertical}));

    function labels(polarity) {                 // x right, y up, z towards the viewer
      const out = {};
      centres.forEach(c => {
        const z = new Map();
        c.glyphs.forEach(g => { const front = polarity === 'K' ? !g.apexAtCentre : g.apexAtCentre; z.set(g.substituent, front ? 1 : -1); });
        const v = c.ranked.map(b => [pos[b][0] - pos[c.atom][0], -(pos[b][1] - pos[c.atom][1]), 4 * (z.get(b) || 0)]);
        const [a, b, cc, d] = v, sub = (p, q) => [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
        const A = sub(a, d), B = sub(b, d), C = sub(cc, d);
        const vol = A[0] * (B[1] * C[2] - B[2] * C[1]) - A[1] * (B[0] * C[2] - B[2] * C[0]) + A[2] * (B[0] * C[1] - B[1] * C[0]);
        out[c.atom] = vol < 0 ? 'R' : 'S';
      });
      return out;
    }
    const lab = {K: labels('K'), W: labels('W')};
    centres.forEach(c => { c.labelK = lab.K[c.atom]; c.labelW = lab.W[c.atom]; });
    const alpha = centres.filter(c => c.role === 'C2'), beta = centres.find(c => c.role === 'C3');
    check('the two polarities give mirror images at all six centers', centres.every(c => c.labelK !== c.labelW), centres.map(c => c.labelK + '/' + c.labelW).join(' '));
    check('apex in front: the five C-alpha are S and mAsp C3 is R, i.e. (2S,3R)', alpha.length === 5 && alpha.every(c => c.labelK === 'S') && beta && beta.labelK === 'R', centres.map(c => c.mol + ' ' + c.role + ' ' + c.labelK).join(', '));
    const template = new Set(alpha.map(c => {
      const x0 = Math.min(...atoms[c.atom].map(p => p[0])), y0 = Math.min(...atoms[c.atom].map(p => p[1]));
      const gN = c.glyphs.find(g => g.element === 'N'), gH = c.glyphs.find(g => g.element === 'H');
      if (!gN || !gH) return 'missing ' + c.mol;
      const rel = px => px.map(p => (p[0] - x0) + ':' + (p[1] - y0)).join(' ');
      const nb = atoms[gN.substituent], hp = pos[gH.substituent];
      return [rel(gN.pixels), rel(gH.pixels), (Math.min(...nb.map(p => p[0])) - x0) + ':' + (Math.min(...nb.map(p => p[1])) - y0), (hp[0] - x0) + ':' + (hp[1] - y0)].join(' | ');
    }));
    check('the five C-alpha are drawn with one identical pixel template', template.size === 1, template.size + ' template');
    check('mAsp C3: bent marks on C3-CH3 (apex at the carbon) and C3-H (apex at the hydrogen)', beta && beta.glyphs.map(g => g.element + (g.apexAtCentre ? '@C' : '@X')).sort().join() === 'CH3@C,H@X', beta ? beta.glyphs.map(g => g.element).join(',') : '');

    // the six isolated pixels
    const molPixels = {}; mols.forEach(m => { molPixels[m.name] = []; });
    atoms.forEach((c, i) => c.forEach(p => molPixels[nameOf(i)].push(p)));
    marks.forEach(m => { const a = m.ends.find(o => o.kind === 'a').i; m.pixels.forEach(p => molPixels[nameOf(a)].push(p)); m.mol = nameOf(a); });
    hOf.forEach((a, d) => molPixels[nameOf(a)].push(dots[d]));
    const nMolPixels = {}; Object.keys(molPixels).forEach(k => { nMolPixels[k] = molPixels[k].length; });
    const total = sum(nMolPixels);
    check('the molecules account for 619 pixels; with the six points, 625', total === 619, Object.entries(nMolPixels).map(e => e[0] + ' ' + e[1]).join(', '));
    const gaps = {}, points = pointIdx.map(i => dots[i]).sort((p, q) => p[1] - q[1] || p[0] - q[0]).map(p => {
      const ds = Object.keys(molPixels).map(n => { let best = Infinity, at = null; molPixels[n].forEach(q => { const d = hyp(p, q); if (d < best) { best = d; at = q; } }); return {mol: n, d: best, at}; }).sort((a, b) => a.d - b.d);
      const gap = [ds[0].mol, ds[1].mol].sort().join('-');
      gaps[gap] = (gaps[gap] || 0) + 1;
      return {x: p[0], y: p[1], distances: ds, gap};
    });
    check('each isolated pixel has two molecules within 50 px and every other beyond 70 px', points.every(p => p.distances[1].d < 50 && p.distances[2].d > 70), 'second ≤ ' + Math.max(...points.map(p => p.distances[1].d)).toFixed(1) + ', third ≥ ' + Math.min(...points.map(p => p.distances[2].d)).toFixed(1));
    check('points per gap: Abu–Nva 1, Nva–mAsp 2, mAsp–Dab 2, Dab–Nle 1; none between Nle and Abu', JSON.stringify(Object.keys(gaps).sort().map(k => k + ':' + gaps[k])) === '["Abu-Nva:1","Dab-Nle:1","Dab-mAsp:2","Nva-mAsp:2"]', JSON.stringify(gaps));

    // stereoisomer count: 2^6 configurations, filtered by what the drawing says
    const order6 = ['Abu', 'Nva', 'Nle', 'Dab'].map(n => alpha.find(c => c.mol === n)).concat([alpha.find(c => c.mol === 'mAsp'), beta]);
    const isomers = [];
    for (let bits = 0; bits < 64; bits++) {
      const cfg = order6.map((c, k) => (bits >> (5 - k)) & 1 ? 'R' : 'S');
      const sameAlpha = new Set(cfg.slice(0, 5)).size === 1;            // one template for the five C-alpha
      const c3ok = cfg[5] !== cfg[4];                                    // marks at C3: the erythro pair
      isomers.push({cfg, sameAlpha, c3ok, K: cfg.every((v, k) => v === order6[k].labelK), W: cfg.every((v, k) => v === order6[k].labelW)});
    }
    check('of the 64 stereoisomers, 4 share one handedness at the five C-alpha and 2 also match the marks at C3', isomers.filter(i => i.sameAlpha).length === 4 && isomers.filter(i => i.sameAlpha && i.c3ok).length === 2 && isomers.filter(i => i.K || i.W).length === 2, isomers.filter(i => i.sameAlpha && i.c3ok).map(i => i.cfg.join('')).join(' / '));

    return {ok: checks.every(c => c.ok), checks, img, generations, census, firstBlock,
      atoms: atoms.map((c, i) => ({id: i, el: ELEMENT[Z[i]], x: xy[i][0], y: xy[i][1], mol: nameOf(i), pixels: c})),
      hydrogens: hDots.map(d => ({id: hid.get(d), x: dots[d][0], y: dots[d][1], on: hOf.get(d)})),
      marks, bonds: [...heavyPairs.entries()].map(([k, o]) => ({a: +k.split('-')[0], b: +k.split('-')[1], order: o})),
      molecules: mols, centres, points, gaps, molPixels, nMolPixels, nullModel, straightDirs, isomers, order6: order6.map(c => c.mol + ' ' + c.role),
      Zall, pos, nbr, chain: CHAIN};
  }

  const api = {N, SHA256, FULL, CHAIN, unpack, step, decode, generationsOf, footerRuns, components, analyse, comb};
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else global.ASISStereo = api;
})(typeof window !== 'undefined' ? window : globalThis);
