// spglib (WebAssembly) through src/symmetry.js on cells with more than 48
// operations: non-primitive cells have 48 x (lattice points) operations,
// which used to overflow the fixed 192-operation buffer.
import test from 'node:test';
import assert from 'node:assert/strict';

import spglibFactory from '../src/spglib.js';
import { computeSymmetry } from '../src/symmetry.js';

const A = 5.43; // Si lattice constant (Å)

function siPrimitive() {
    let h = A / 2;
    return {
        lat: [[0, h, h], [h, 0, h], [h, h, 0]],
        pos: [[0, 0, 0], [0.25, 0.25, 0.25]],
    };
}

function siConventional() {
    let fcc = [[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]];
    let pos = [];
    for (let p of fcc) pos.push(p, p.map(x => x + 0.25));
    return { lat: [[A, 0, 0], [0, A, 0], [0, 0, A]], pos };
}

function supercell({ lat, pos }, n) {
    let out = [];
    for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) for (let k = 0; k < n; k++) {
        for (let p of pos) out.push([(p[0] + i) / n, (p[1] + j) / n, (p[2] + k) / n]);
    }
    return { lat: lat.map(v => v.map(x => x * n)), pos: out };
}

// minimal phonon object: the structure plus a short path, as computeSymmetry expects
function phononFor({ lat, pos }) {
    return {
        lat,
        atom_pos_red: pos,
        atomic_numbers: pos.map(() => 14),
        kpoints: [[0, 0, 0], [0.05, 0, 0], [0.1, 0, 0], [0.15, 0, 0]],
        distances: [0, 0.05, 0.1, 0.15],
    };
}

async function opsFound(cell) {
    let phonon = phononFor(cell);
    await computeSymmetry(phonon);
    return phonon.crystal_symmetries.rotations.length;
}

test('primitive Si: 48 operations', async () => {
    assert.equal(await opsFound(siPrimitive()), 48);
});

test('conventional Si (8 atoms): 192 operations, the old limit', async () => {
    assert.equal(await opsFound(siConventional()), 192);
});

test('2x2x2 supercell of primitive Si (16 atoms): 384 operations', async () => {
    assert.equal(await opsFound(supercell(siPrimitive(), 2)), 384);
});

test('conventional Si 2x2x2 (64 atoms): 1536 operations', async () => {
    assert.equal(await opsFound(supercell(siConventional(), 2)), 1536);
});

test('raw wasm call without max_size keeps the old 192 capacity and reports the overflow', async () => {
    // older callers pass 7 arguments; the missing max_size means 192
    let spglib = await spglibFactory();
    let { lat, pos } = supercell(siPrimitive(), 2);
    let n = pos.length;
    let latPtr = spglib._malloc(9 * 8), posPtr = spglib._malloc(3 * n * 8), typPtr = spglib._malloc(n * 4);
    let rotPtr = spglib._malloc(192 * 9 * 4), trPtr = spglib._malloc(192 * 3 * 8);
    spglib.HEAPF64.set([0, 1, 2].flatMap(i => [0, 1, 2].map(j => lat[j][i])), latPtr / 8);
    spglib.HEAPF64.set(pos.flat(), posPtr / 8);
    spglib.HEAP32.set(pos.map(() => 14), typPtr / 4);
    let num = spglib.ccall('get_symmetry', 'number',
        ['number', 'number', 'number', 'number', 'number', 'number', 'number'],
        [latPtr, posPtr, typPtr, n, 1e-4, rotPtr, trPtr]);
    assert.equal(num, 0);
    assert.equal(spglib.ccall('get_symmetry_error_code', 'number', [], []), 8); // SPGERR_ARRAY_SIZE_SHORTAGE
    assert.match(spglib.ccall('get_symmetry_error_message', 'string', [], []), /array size/i);
    for (let p of [latPtr, posPtr, typPtr, rotPtr, trPtr]) spglib._free(p);
});
