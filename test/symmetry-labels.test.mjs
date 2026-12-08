import test from 'node:test';
import assert from 'node:assert/strict';

import {
    axisAngleOf, rotoreflectionPart, isRotoreflection, classifyOperationLabel
} from '../src/symmetrylabels.js';
import * as mat from '../src/mat.js';

// rotation by phi about z, and the reflection through the xy plane
const Cz = (phi) => [
    [Math.cos(phi), -Math.sin(phi), 0],
    [Math.sin(phi), Math.cos(phi), 0],
    [0, 0, 1]
];
const SIGMA_H = [[1, 0, 0], [0, 1, 0], [0, 0, -1]];
const sigmaAbout = (n) => [0, 1, 2].map(i => [0, 1, 2].map(j => (i === j ? 1 : 0) - 2 * n[i] * n[j]));
const rotAbout = (n, phi) => {
    // Rodrigues
    let c = Math.cos(phi), s = Math.sin(phi);
    let K = [[0, -n[2], n[1]], [n[2], 0, -n[0]], [-n[1], n[0], 0]];
    return [0, 1, 2].map(i => [0, 1, 2].map(j =>
        (i === j ? c : 0) + s * K[i][j] + (1 - c) * n[i] * n[j]));
};

const CUBIC = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
const HEX = [[1, 0, 0], [-0.5, Math.sqrt(3) / 2, 0], [0, 0, 1.6]];

// R_frac = A^-1 R_cart A with the lattice vectors as the columns of A
function toFrac(R_cart, lat) {
    let A = mat.matrix_transpose(lat);
    let F = mat.matrix_multiply(mat.matrix_multiply(mat.matrix_inverse(A), R_cart), A);
    return F.map(row => row.map(Math.round));
}

// the same steps as SymmetryVisualizer.precomputeOperations
function labelOf(R_cart, lat) {
    let { axis, angle } = axisAngleOf(R_cart);
    let R_frac = toFrac(R_cart, lat);
    let rotoAngle = 0;
    if (isRotoreflection(R_frac)) ({ axis, angle: rotoAngle } = rotoreflectionPart(axis, angle));
    return { label: classifyOperationLabel(R_frac, [0, 0, 0], axis, lat), axis, rotoAngle };
}

const cases = [
    { n: 3, lat: HEX, ax: '[0 0 0 1]', sub: '₃' },
    { n: 4, lat: CUBIC, ax: '[0 0 1]', sub: '₄' },
    { n: 6, lat: HEX, ax: '[0 0 0 1]', sub: '₆' },
];

for (const { n, lat, ax, sub } of cases) {
    for (const sign of [1, -1]) {
        const deg = sign * 360 / n;
        test(`sigma_h C(${deg}°) about z is S${sub}${sign > 0 ? '⁺' : '⁻'} (${deg}°)`, () => {
            const R = mat.matrix_multiply(SIGMA_H, Cz(sign * 2 * Math.PI / n));
            const { label, axis, rotoAngle } = labelOf(R, lat);
            assert.equal(label, `S${sub}${sign > 0 ? '⁺' : '⁻'} (${deg}°) ∥ ${ax}`);

            // the decomposition R = sigma_h(axis) C(axis, rotoAngle) reproduces R
            assert.ok(Math.abs(rotoAngle - 2 * Math.PI / n) < 1e-9, 'rotation part is +2pi/n about the internal axis');
            const back = mat.matrix_multiply(sigmaAbout(axis), rotAbout(axis, rotoAngle));
            for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) {
                assert.ok(Math.abs(back[i][j] - R[i][j]) < 1e-9, `R[${i}][${j}]`);
            }
            // the internal axis points along +z for ⁺ and -z for ⁻: the label
            // sense is the rotation sense about the printed axis [..1]
            assert.ok(Math.abs(axis[2] - sign) < 1e-9);
        });
    }
}

test('Cartesian fallback prints the internal axis as is with sense +', () => {
    const R = mat.matrix_multiply(SIGMA_H, Cz(-2 * Math.PI / 4));
    const { axis, angle } = axisAngleOf(R);
    const part = rotoreflectionPart(axis, angle);
    assert.equal(classifyOperationLabel(toFrac(R, CUBIC), [0, 0, 0], part.axis, null),
        'S₄⁺ (90°) ∥ [0.00, 0.00, -1.00]');
});

test('inversion, mirrors and proper rotations keep their labels', () => {
    const I = [[-1, 0, 0], [0, -1, 0], [0, 0, -1]];
    assert.equal(labelOf(I, CUBIC).label, 'i (Inversion)');
    assert.equal(labelOf(SIGMA_H, CUBIC).label, 'σ (Mirror) ⟂ [0 0 1]');
    assert.equal(labelOf(Cz(2 * Math.PI / 4), CUBIC).label, 'C₄⁺ (90°) ∥ [0 0 1]');
    assert.equal(labelOf(Cz(-2 * Math.PI / 4), CUBIC).label, 'C₄⁻ (-90°) ∥ [0 0 1]');
    assert.equal(labelOf(Cz(2 * Math.PI / 3), HEX).label, 'C₃⁺ (120°) ∥ [0 0 0 1]');
    assert.equal(labelOf(Cz(-2 * Math.PI / 6), HEX).label, 'C₆⁻ (-60°) ∥ [0 0 0 1]');
    assert.equal(labelOf(Cz(Math.PI), CUBIC).label, 'C₂ (180°) ∥ [0 0 1]');
    for (const R of [I, SIGMA_H, Cz(Math.PI / 2)]) assert.equal(isRotoreflection(R), false);
});

test('S6 about a body diagonal of a cubic cell', () => {
    // sigma_h C(±60°) about [111], as in Oh (= -3 about [111])
    const n = [1, 1, 1].map(x => x / Math.sqrt(3));
    for (const sign of [1, -1]) {
        const R = mat.matrix_multiply(sigmaAbout(n), rotAbout(n, sign * Math.PI / 3));
        assert.equal(labelOf(R, CUBIC).label, `S₆${sign > 0 ? '⁺' : '⁻'} (${sign * 60}°) ∥ [1 1 1]`);
    }
});
