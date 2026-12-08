import assert from 'node:assert/strict';
import fs from 'node:fs';
import path from 'node:path';
import zlib from 'node:zlib';
import { describe, it } from 'node:test';

import {
  BandConnector,
  connectBands,
  connectPathAsync,
  hungarian,
  makeRefinementSolver,
  packComplexVectors,
  unpackComplexVectors,
} from '../src/bandconnection.js';
import { PhononJson } from '../src/phononjson.js';

// ---------------------------------------------------------------- helpers

function rng(seed) {
  let s = seed >>> 0;
  return () => {
    s = (s * 1664525 + 1013904223) >>> 0;
    return s / 4294967296;
  };
}

// complex vector helpers: vectors are arrays of [re, im]
const unit = (dim, i) => Array.from({ length: dim }, (_, k) => [k === i ? 1 : 0, 0]);
const comb = (a, ca, b, cb) => a.map((x, k) => [
  ca[0] * x[0] - ca[1] * x[1] + cb[0] * b[k][0] - cb[1] * b[k][1],
  ca[0] * x[1] + ca[1] * x[0] + cb[0] * b[k][1] + cb[1] * b[k][0],
]);
const overlap2 = (a, b) => {
  let re = 0, im = 0;
  for (let k = 0; k < a.length; k++) {
    re += a[k][0] * b[k][0] + a[k][1] * b[k][1];
    im += a[k][0] * b[k][1] - a[k][1] * b[k][0];
  }
  return re * re + im * im;
};

/** random 2x2 unitary applied to the pair (a, b) */
function randomRotation(a, b, rand) {
  const t = rand() * Math.PI, p1 = rand() * 2 * Math.PI, p2 = rand() * 2 * Math.PI, p3 = rand() * 2 * Math.PI;
  const c = Math.cos(t), s = Math.sin(t);
  const ph = (x) => [Math.cos(x), Math.sin(x)];
  const mul = (z, r) => [z[0] * r, z[1] * r];
  return [
    comb(a, mul(ph(p1), c), b, mul(ph(p2), s)),
    comb(a, mul(ph(p3 + p1), -s), b, mul(ph(p3 + p2), c)),
  ];
}

/** solver-like output: modes sorted by frequency */
function sortedSolution(modes) {
  const sorted = modes.slice().sort((x, y) => x.f - y.f);
  return { freqs: sorted.map((x) => x.f), vectors: sorted.map((x) => x.v) };
}

function connectSynthetic(points, lineBreaks) {
  const freqs = points.map((p) => p.freqs);
  const packed = points.map((p) => packComplexVectors(p.vectors));
  return connectBands(freqs, packed, lineBreaks).orders;
}

// The previous implementation (greedy on |<e_i|e_j>|, continuous along the
// whole path), kept here as the reference for the real-material comparison.
function legacyStep(prev, cur, prevOrder) {
  const ov = (l, r) => {
    let a = 0, b = 0;
    for (let i = 0; i < l.length; i++) {
      a += l[i][0] * r[i][0] + l[i][1] * r[i][1];
      b += l[i][0] * r[i][1] - l[i][1] * r[i][0];
    }
    return Math.sqrt(a * a + b * b);
  };
  const metric = prev.map((p) => cur.map((c) => ov(p, c)));
  const co = [];
  for (let i = 0; i < metric.length; i++) {
    let mv = -1, mi = -1;
    for (let c = metric.length - 1; c >= 0; c--) {
      if (co.indexOf(c) !== -1) continue;
      if (metric[i][c] > mv) { mv = metric[i][c]; mi = c; }
    }
    co.push(mi);
  }
  return prevOrder.map((i) => co[i]);
}

// ---------------------------------------------------------------- tests

describe('band connection: building blocks', () => {
  it('Hungarian finds the optimal assignment where greedy does not', () => {
    // greedy (row by row) takes 0->0 (cost 0) and is then forced into 1->1 (cost 10)
    const cost = Float64Array.from([0, 1, 1, 10]);
    assert.deepEqual(Array.from(hungarian(cost, 2)), [1, 0]);
  });

  it('packs and unpacks eigenvectors losslessly', () => {
    const v = [[[1, 2], [3, 4]], [[5, 6], [7, 8]]];
    assert.deepEqual(unpackComplexVectors(packComplexVectors(v)), v);
  });
});

describe('band connection: synthetic cases', () => {
  it('follows the eigenvectors through a crossing, also when the crossing falls on a q-point', () => {
    const dim = 3;
    const rand = rng(7);
    const points = [];
    // branch A (vector e0) rises 1 -> 3, branch B (e1) falls 3 -> 1, C (e2) flat at 5;
    // A and B are degenerate at q = 4 (where the solver basis is arbitrary)
    for (let q = 0; q <= 8; q++) {
      let a = unit(dim, 0), b = unit(dim, 1);
      if (q === 4) [a, b] = randomRotation(a, b, rand);
      points.push(sortedSolution([
        { f: 1 + q * 0.25, v: a },
        { f: 3 - q * 0.25, v: b },
        { f: 5, v: unit(dim, 2) },
      ]));
    }
    const orders = connectSynthetic(points, [[0, points.length]]);
    for (let q = 0; q < points.length; q++) {
      const fA = points[q].freqs[orders[q][0]];
      const fB = points[q].freqs[orders[q][1]];
      assert.ok(Math.abs(fA - (1 + q * 0.25)) < 1e-12, `branch A at q=${q}: ${fA}`);
      assert.ok(Math.abs(fB - (3 - q * 0.25)) < 1e-12, `branch B at q=${q}: ${fB}`);
      if (q !== 4) {
        assert.ok(overlap2(points[q].vectors[orders[q][0]], unit(dim, 0)) > 0.999);
        assert.ok(overlap2(points[q].vectors[orders[q][1]], unit(dim, 1)) > 0.999);
      }
    }
  });

  it('is not confused by a random unitary rotation inside a degenerate pair', () => {
    // pair {e0, e1} degenerate at 2 until q = 5, then split into u = (e0+e1)/sqrt2
    // (rising) and w = (e0-e1)/sqrt2 (falling); branch e2 crosses the pair.
    const dim = 3;
    const s = Math.SQRT1_2;
    const u = comb(unit(dim, 0), [s, 0], unit(dim, 1), [s, 0]);
    const w = comb(unit(dim, 0), [s, 0], unit(dim, 1), [-s, 0]);
    const nq = 12;
    const results = [];
    for (let seed = 1; seed <= 20; seed++) {
      const rand = rng(seed);
      const points = [];
      for (let q = 0; q < nq; q++) {
        const modes = [{ f: 1 + 0.3 * q, v: unit(dim, 2) }];
        if (q <= 5) {
          const [a, b] = randomRotation(unit(dim, 0), unit(dim, 1), rand);
          modes.push({ f: 2, v: a }, { f: 2, v: b });
        } else {
          // the split vectors come with arbitrary phases
          const pa = rand() * 2 * Math.PI, pb = rand() * 2 * Math.PI;
          modes.push({ f: 2 + 0.1 * (q - 5), v: comb(u, [Math.cos(pa), Math.sin(pa)], u, [0, 0]) });
          modes.push({ f: 2 - 0.1 * (q - 5), v: comb(w, [Math.cos(pb), Math.sin(pb)], w, [0, 0]) });
        }
        points.push(sortedSolution(modes));
      }
      const orders = connectSynthetic(points, [[0, nq]]);
      const branchFreqs = [0, 1, 2].map((b) => points.map((p, q) => p.freqs[orders[q][b]]));
      // the e2 branch is followed through the pair
      const e2Branch = [0, 1, 2].find((b) => overlap2(points[0].vectors[orders[0][b]], unit(dim, 2)) > 0.99);
      for (let q = 0; q < nq; q++) {
        assert.ok(overlap2(points[q].vectors[orders[q][e2Branch]], unit(dim, 2)) > 0.999, `seed ${seed} q ${q}`);
      }
      // after the split each pair branch stays on one line (no swaps)
      for (const b of [0, 1, 2].filter((x) => x !== e2Branch)) {
        const f = branchFreqs[b];
        const dir = Math.sign(f[6] - f[5]);
        for (let q = 6; q < nq; q++) {
          assert.ok(Math.abs(f[q] - (2 + dir * 0.1 * (q - 5))) < 1e-12, `seed ${seed} branch ${b} q ${q}: ${f[q]}`);
        }
        for (let q = 0; q <= 5; q++) assert.equal(f[q], 2);
      }
      results.push(branchFreqs[e2Branch].join(','));
    }
    // the same picture for every random rotation
    assert.equal(new Set(results).size, 1);
  });

  it('restarts in frequency order at every line_breaks segment start', () => {
    const dim = 2;
    const points = [];
    // segment 1: e0 rises above e1; segment 2 (from q = 4) is a different
    // line of the path on which e1 is the rising band
    for (let q = 0; q < 8; q++) {
      const t = q < 4 ? q : q - 4;
      const [lo, hi] = q < 4 ? [0, 1] : [1, 0];
      points.push(sortedSolution([
        { f: 1 + 0.5 * t, v: unit(dim, lo) },
        { f: 2.2 - 0.1 * t, v: unit(dim, hi) },
      ]));
    }
    const orders = connectSynthetic(points, [[0, 4], [4, 8]]);
    assert.deepEqual(orders[0], [0, 1]);
    assert.deepEqual(orders[3], [1, 0]); // crossed inside segment 1
    assert.deepEqual(orders[4], [0, 1]); // fresh start
    assert.deepEqual(orders[7], [1, 0]);
    // without the break the branches would have been carried over
    const continuous = connectSynthetic(points, [[0, 8]]);
    assert.notDeepEqual(continuous[4], [0, 1]);
  });

  it('keeps the eigenvalues and eigenvectors themselves unchanged (only permutes)', () => {
    const rand = rng(3);
    const dim = 4;
    const points = [];
    for (let q = 0; q < 6; q++) {
      const modes = [];
      for (let i = 0; i < dim; i++) modes.push({ f: i + rand(), v: unit(dim, i) });
      points.push(sortedSolution(modes));
    }
    const orders = connectSynthetic(points, [[0, 6]]);
    for (let q = 0; q < 6; q++) {
      assert.deepEqual(orders[q].slice().sort((a, b) => a - b), [0, 1, 2, 3]);
    }
  });
});

// ---------------------------------------------------------------- real data

function loadMaterial(name) {
  const file = path.join(process.cwd(), 'data/phonondb2017', `${name}.json.gz`);
  if (!fs.existsSync(file)) return null;
  return JSON.parse(zlib.gunzipSync(fs.readFileSync(file)).toString('utf8'));
}

async function solvePath(data) {
  const phonon = new PhononJson();
  phonon.computeAllRuntimeEigenvectorsWithBandConnectionAsync = async () => true;
  await new Promise((resolve) => phonon.getFromInternalJson(data, resolve, {}));
  const raw = [];
  for (let q = 0; q < phonon.kpoints.length; q++) raw.push(await phonon.solveRuntimeEigenSystem(q));
  return { phonon, raw };
}

const REAL = [['mp-149', false], ['mp-39823', false], ['mp-561394', true]];

describe('band connection: real materials (new vs previous greedy connection)', () => {
  for (const [name, slow] of REAL) {
    it(`${name}: permutation-only, resets at breaks; differences from the old connection are diagnosed`, async (t) => {
      if (slow && process.env.PHONON_BAND_REAL !== '1') {
        t.skip('Set PHONON_BAND_REAL=1 to include the 60-atom material (about 20 s).');
        return;
      }
      const data = loadMaterial(name);
      if (!data || !data.dynamical_matrix) {
        t.skip(`missing data/phonondb2017/${name}.json.gz`);
        return;
      }
      const { phonon, raw } = await solvePath(data);
      const nq = raw.length;
      const n = raw[0].eigenvaluesCm1.length;
      const starts = new Set(phonon.line_breaks.map((lb) => lb[0]));

      const orders = [];
      const stats = await connectPathAsync({
        kpoints: phonon.kpoints,
        lineBreaks: phonon.line_breaks,
        solveAt: makeRefinementSolver(phonon.dynamical_matrix),
        solveIndex: (q) => ({ freqs: raw[q].eigenvaluesCm1, packed: packComplexVectors(raw[q].eigenvectors) }),
        onPoint: (q, solved, order) => { orders.push(order); },
      });

      let legacy = [];
      let prev = null;
      for (let q = 0; q < nq; q++) {
        prev = q === 0 ? [...Array(n).keys()] : legacyStep(raw[q - 1].eigenvectors, raw[q].eigenvectors, prev);
        legacy.push(prev);
      }

      const identity = [...Array(n).keys()];
      for (let q = 0; q < nq; q++) {
        assert.deepEqual(orders[q].slice().sort((a, b) => a - b), identity, `${name} q=${q} is a permutation`);
        if (starts.has(q)) assert.deepEqual(orders[q], identity, `${name} q=${q} segment start`);
      }

      // compare the links q-1 -> q inside segments
      let differing = 0, degenerateTarget = 0, degenerateSegmentStart = 0, visible = 0;
      for (let q = 1; q < nq; q++) {
        if (starts.has(q)) continue;
        const f0 = raw[q - 1].eigenvaluesCm1, f1 = raw[q].eigenvaluesCm1;
        const linkOld = new Int32Array(n), linkNew = new Int32Array(n);
        for (let b = 0; b < n; b++) {
          linkOld[legacy[q - 1][b]] = legacy[q][b];
          linkNew[orders[q - 1][b]] = orders[q][b];
        }
        for (let i = 0; i < n; i++) {
          if (linkOld[i] === linkNew[i]) continue;
          differing++;
          if (Math.abs(f1[linkOld[i]] - f1[linkNew[i]]) <= 0.05) degenerateTarget++;
          else if (starts.has(q - 1) && f0.some((f, k) => k !== i && Math.abs(f - f0[i]) <= 0.05)) degenerateSegmentStart++;
          else visible++;
        }
      }
      t.diagnostic(`${name}: ${differing} differing links; ${degenerateTarget} inside degenerate groups, `
        + `${degenerateSegmentStart} from degenerate modes at a segment start, ${visible} visible; stats ${JSON.stringify(stats)}`);
      if (name === 'mp-149') {
        // silicon: every difference is between equivalent (degenerate) modes
        assert.equal(visible, 0);
      }
    });
  }
});
