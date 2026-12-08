// Known-answer tests for the eigenvector physics computed in the browser
// (src/phonon_physics.js, src/phonon_properties.js). The same numbers are
// asserted for the independent Python reference implementation in
// python/phononweb/tests/test_physics_reference.py.
import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import zlib from 'node:zlib';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

import {
    angularMomentum, buildSymmetryOperator, applySymmetryOperator, inner, pamFromEigenvalue,
    toEigenvector, detectVectorConvention, diagonalizeInSubspace
} from '../src/phonon_physics.js';
import { PhononPropertyCalculator, ensureEigenvectorProperties } from '../src/phonon_properties.js';
import { PhononJson } from '../src/phononjson.js';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const close = (a, b, tol = 1e-9) => Math.abs(a - b) < tol;

async function loadMaterial(rel) {
    let file = path.join(root, rel);
    let text = rel.endsWith('.gz') ? zlib.gunzipSync(fs.readFileSync(file)).toString() : fs.readFileSync(file, 'utf8');
    let phonon = new PhononJson();
    await new Promise((resolve) => phonon.getFromJson(JSON.parse(text), resolve));
    // J, helicity and PAM are computed on demand (as when picked in the plot)
    await ensureEigenvectorProperties(phonon);
    return phonon;
}

const s = Math.SQRT1_2;
const circular = [[[s, 0], [0, s], [0, 0]]];          // (x + i y)/sqrt(2), one atom

test('single atom circular motion: J_z = +1 and PAM m = +1 under C4', () => {
    let e = toEigenvector(circular, [1], false);
    assert.deepEqual(angularMomentum(e).map(x => Math.round(x * 1e9) / 1e9), [0, 0, 1]);
    let phonon = { lat: [[1, 0, 0], [0, 1, 0], [0, 0, 1]], atom_pos_red: [[0, 0, 0]], atom_numbers: [1] };
    let C4 = [[0, -1, 0], [1, 0, 0], [0, 0, 1]];
    let op = buildSymmetryOperator(phonon, C4, [0, 0, 0], [0, 0, 0], false);
    let lam = inner(e, applySymmetryOperator(op, e));
    assert.ok(close(lam[0], 0) && close(lam[1], -1), `lambda = ${lam}`);   // exp(-i pi/2)
    let m = pamFromEigenvalue(lam, [0, 0, 0], [0, 0, 0], 4);
    assert.equal(m.integer, 1);
});

test('helicity and cycloidicity use the Cartesian direction of q', () => {
    let phonon = {
        natoms: 1, atom_numbers: [6], atom_pos_red: [[0, 0, 0]],
        lat: [[1, 0, 0], [-0.5, Math.sqrt(3) / 2, 0], [0, 0, 5]],
        kpoints: [[0.5, 0, 0]], eigenvalues: [[100]],
        vec: [[circular]],                        // [q][band][atom][xyz][re,im]
        line_breaks: [[0, 1]]
    };
    let r = new PhononPropertyCalculator(phonon).computeAll();
    assert.ok(close(r.angular_momentum_z[0][0], 1));
    assert.ok(close(r.helicity[0][0], 0));
    // q_hat = (sqrt(3)/2, 1/2, 0) for this cell; q_hat x z = (1/2, -sqrt(3)/2, 0)
    assert.ok(close(r.cycloidicity_x[0][0], 0.5) && close(r.cycloidicity_y[0][0], -Math.sqrt(3) / 2));
});

test('displacement-like vectors are recognised and mass-weighted', () => {
    // two orthogonal eigenvectors of a diatomic chain, stored as u = e / sqrt(m)
    let m = [1, 16];
    let e1 = [Math.sqrt(m[0]), Math.sqrt(m[1])].map(x => x / Math.hypot(1, 4));   // acoustic
    let e2 = [Math.sqrt(m[1]), -Math.sqrt(m[0])].map(x => x / Math.hypot(1, 4));  // optical
    let asDisp = (e) => e.map((c, k) => [[c / Math.sqrt(m[k]), 0], [0, 0], [0, 0]]);
    let phonon = { vec: [[asDisp(e1), asDisp(e2)]] };
    assert.equal(detectVectorConvention(phonon, m), 'displacement');
    let back = toEigenvector(phonon.vec[0][1], m, true);
    assert.ok(close(back[0], e2[0] / Math.hypot(...e2)) && close(back[6], e2[1] / Math.hypot(...e2)));
});

test('graphene: PAM at K (C3) and at Gamma (C6)', async () => {
    let ph = await loadMaterial('data/localdb/graphene/data.json');
    let K = 30;
    assert.ok(ph.kpoints[K].every((x, i) => close(x, [1 / 3, 1 / 3, 0][i], 1e-5)));
    assert.equal(ph.pam_order[K], 3);
    assert.deepEqual([...ph.pam[K]].sort(), [0, 0, 1, 1, 2, 2]);
    // circular in-plane pair at 1236.7 cm^-1: m = 1 has J_z = -1, m = 2 has J_z = +1
    let pair = ph.eigenvalues[K].map((f, b) => b).filter(b => Math.abs(ph.eigenvalues[K][b] - 1236.7) < 1);
    let got = Object.fromEntries(pair.map(b => [ph.pam[K][b], Math.round(ph.angular_momentum_z[K][b])]));
    assert.deepEqual(got, { 1: -1, 2: 1 });

    assert.equal(ph.pam_order[0], 6);
    assert.deepEqual([...ph.pam[0]].sort(), [0, 1, 2, 3, 4, 5]);
    for (let b = 0; b < 3; b++) {
        if (ph.pam[0][b] === 1) assert.ok(close(ph.angular_momentum_z[0][b], 1, 1e-6));
        if (ph.pam[0][b] === 5) assert.ok(close(ph.angular_momentum_z[0][b], -1, 1e-6));
    }
    // inside Gamma-M only the in-plane C2 along q survives
    assert.equal(ph.pam_order[10], 2);
    assert.ok(ph.pam[10].every(m => m === 0 || m === 1));
    // eigenvalues and their order are never modified
    assert.ok(close(ph.eigenvalues[K][2], 1236.7, 0.1));
});

test('silicon (phonopy data): atomic-phase convention detected, 4_1 screw PAM defined', async () => {
    let ph = await loadMaterial('data/phonondb2017/mp-149.json.gz');
    assert.equal(ph.addatomphase, true);
    assert.equal(ph.atom_phase_convention, true);
    // the first segment Gamma-X lies along a 4_1 screw axis
    let [start, end] = ph.symmetry_segments[0];
    for (let iq = start + 1; iq < end - 1; iq++) {
        assert.equal(ph.pam_order[iq], 4);
        assert.ok(ph.pam[iq].every(m => Number.isInteger(m)), `PAM undefined at ${iq}: ${ph.pam[iq]}`);
    }
});

test('degenerate-subspace diagonalisation survives eigenphase collisions', () => {
    // two atoms swapped by the operation: eigenphases s and s + pi. With the
    // first Hermitian mixing constant c = 0.618 they collide when their sum is
    // 2 atan(c); the routine must still return exact eigenvectors.
    let phi0 = Math.atan(0.6180339887498949);
    for (let sum of [2 * phi0, 2 * phi0 + 0.3, 0.1]) {
        let s0 = (sum - Math.PI) / 2;
        let ab = 2 * s0;
        let op = { perm: Int32Array.from([1, 0]), phaseRe: Float64Array.from([Math.cos(ab), 1]),
                   phaseIm: Float64Array.from([Math.sin(ab), 0]), Rcart: [[1, 0, 0], [0, 1, 0], [0, 0, 1]] };
        let e1 = new Float64Array(12); e1[0] = 1;
        let e2 = new Float64Array(12); e2[6] = 1;
        let r = diagonalizeInSubspace([e1, e2], op);
        assert.ok(r.leakage < 1e-10, `leakage ${r.leakage} for phase sum ${sum}`);
    }
});

test('point group: a real C1 is C1, an unidentified group is null (not C1)', async () => {
    const { identifyPointGroupSymbol } = await import('../src/symmetry.js');
    const E = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    assert.equal(identifyPointGroupSymbol([E]), 'C1');
    let warn = console.warn, warned = 0;
    console.warn = () => { warned++; };
    try {
        // the identity twice (non-primitive cell) matches no point group
        assert.equal(identifyPointGroupSymbol([E, E]), null);
    } finally {
        console.warn = warn;
    }
    assert.equal(warned, 1);
});
