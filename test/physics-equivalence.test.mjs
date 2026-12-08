// The optimised property computation (src/phonon_physics.js, src/phonon_properties.js)
// and its Web Worker transport (src/phononpropertiestransfer.js) must give the same
// numbers as the implementation before the performance work, kept verbatim in
// test/helpers/reference-physics/. Every computeAll() call made while loading a
// material is intercepted: the reference runs on a copy of the same input, the
// worker transport runs on another copy, and the results, the modes written back
// into phonon.vec and the phase convention are compared.
import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import zlib from 'node:zlib';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

import { PhononPropertyCalculator } from '../src/phonon_properties.js';
import { PhononPropertyCalculator as ReferenceCalculator } from './helpers/reference-physics/phonon_properties.js';
import {
    PROPERTY_INPUT_FIELDS, packPhononForWorker, unpackPhonon, computeForTransfer, applyWorkerReply
} from '../src/phononpropertiestransfer.js';
import { PhononJson } from '../src/phononjson.js';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const TOL = 1e-9;

function inputCopy(phonon) {
    let copy = {};
    for (let key of [...PROPERTY_INPUT_FIELDS, 'vec']) {
        if (phonon[key] !== undefined) copy[key] = structuredClone(phonon[key]);
    }
    return copy;
}

// largest |a - b| over two nested structures; throws on any structural difference
function maxDifference(a, b, where = '') {
    if (typeof a === 'number' && typeof b === 'number') {
        if (Number.isNaN(a) || Number.isNaN(b)) {
            assert.ok(Number.isNaN(a) && Number.isNaN(b), `NaN mismatch at ${where}`);
            return 0;
        }
        return Math.abs(a - b);
    }
    if (a === null || b === null || typeof a !== 'object' || typeof b !== 'object') {
        assert.equal(a, b, `mismatch at ${where}`);
        return 0;
    }
    let keysA = Object.keys(a), keysB = Object.keys(b);
    assert.deepEqual(keysA, keysB, `different keys at ${where}`);
    let max = 0;
    for (let k of keysA) max = Math.max(max, maxDifference(a[k], b[k], `${where}.${k}`));
    return max;
}

function compareState(label, expected, actual) {
    let d = maxDifference(expected.result, actual.result, `${label}:result`);
    d = Math.max(d, maxDifference(expected.vec, actual.vec, `${label}:vec`));
    assert.equal(actual.addatomphase, expected.addatomphase, `${label}: addatomphase`);
    assert.ok(d <= TOL, `${label}: max difference ${d}`);
    return d;
}

async function loadAndCompare(rel) {
    let calls = 0;
    let maxDiff = 0;
    let failure = null;   // the loaders catch errors from computeAll, so keep the first one
    let original = PhononPropertyCalculator.prototype.computeAll;
    PhononPropertyCalculator.prototype.computeAll = function () {
        try {
            return compareCall.call(this);
        } catch (e) {
            failure = failure || e;
            throw e;
        }
    };
    function compareCall() {
        let refInput = inputCopy(this.phonon);
        let workerInput = inputCopy(this.phonon);

        let result = original.call(this);
        let actual = { result, vec: this.phonon.vec, addatomphase: this.phonon.addatomphase };

        let refResult = new ReferenceCalculator(refInput).computeAll();
        maxDiff = Math.max(maxDiff, compareState(`${rel} call ${calls} (reference)`, { result: refResult, vec: refInput.vec, addatomphase: refInput.addatomphase }, actual));

        // worker transport: pack, clone as postMessage would, compute, clone back, apply
        let packed = packPhononForWorker(workerInput);
        assert.ok(packed, 'vectors can be packed for the worker');
        let inWorker = unpackPhonon(structuredClone(packed.payload));
        let { reply } = computeForTransfer(inWorker, (ph) => original.call(new PhononPropertyCalculator(ph)));
        applyWorkerReply(workerInput, structuredClone(reply));
        let workerResult = {};
        for (let key of Object.keys(result)) workerResult[key] = workerInput[key];
        maxDiff = Math.max(maxDiff, compareState(`${rel} call ${calls} (worker)`, actual, { result: workerResult, vec: workerInput.vec, addatomphase: workerInput.addatomphase }));

        calls++;
        return result;
    }
    let warn = console.warn;
    console.warn = () => {};
    try {
        let file = path.join(root, rel);
        let text = rel.endsWith('.gz') ? zlib.gunzipSync(fs.readFileSync(file)).toString() : fs.readFileSync(file, 'utf8');
        let phonon = new PhononJson();
        await new Promise((resolve) => phonon.getFromJson(JSON.parse(text), resolve));
        if (failure) throw failure;
        assert.ok(phonon.pam && phonon.helicity, 'properties attached to the phonon');
    } finally {
        PhononPropertyCalculator.prototype.computeAll = original;
        console.warn = warn;
    }
    assert.ok(calls > 0, 'computeAll was called');
    return { calls, maxDiff };
}

for (let rel of [
    'data/localdb/graphene/data.json',
    'data/phonondb2017/mp-149.json.gz',
    'data/phonondb2017/mp-39823.json.gz'   // 48 atoms, 144 bands, eigenvectors computed at load
]) {
    test(`optimised properties and worker transport match the reference: ${rel}`, async () => {
        await loadAndCompare(rel);
    });
}
