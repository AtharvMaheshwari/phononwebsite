// The optimised property computation (src/phonon_physics.js, src/phonon_properties.js)
// and its Web Worker transport (src/phononpropertiestransfer.js) must give the same
// numbers as the implementation before the performance work, kept verbatim in
// test/helpers/reference-physics/. The computation is split in two: computeModes()
// runs when a material loads (conventions, symmetry-adapted modes in phonon.vec) and
// computeProperties() only when a property is asked for (ensureEigenvectorProperties).
// Every computeModes() call made while loading a material is intercepted: the
// reference computeAll() runs on a copy of the same input, the worker transport runs
// on another copy (both stages), and the modes written back into phonon.vec, the
// phase convention and the results are compared; then the properties computed on
// demand are compared with the reference results of the last call.
import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import zlib from 'node:zlib';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

import {
    PhononPropertyCalculator, ensureEigenvectorProperties, hasEigenvectorProperties, EIGENVECTOR_PROPERTY_KEYS
} from '../src/phonon_properties.js';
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

const MODE_KEYS = ['vector_convention', 'atom_phase_convention'];

function pick(obj, keys) {
    let out = {};
    for (let k of keys) out[k] = obj[k];
    return out;
}

function readMaterial(rel) {
    let file = path.join(root, rel);
    let text = rel.endsWith('.gz') ? zlib.gunzipSync(fs.readFileSync(file)).toString() : fs.readFileSync(file, 'utf8');
    return JSON.parse(text);
}

async function loadAndCompare(rel) {
    let calls = 0, propertyCalls = 0;
    let maxDiff = 0;
    let failure = null;   // the loaders catch errors from computeModes, so keep the first one
    let lastReference = null;
    let originalModes = PhononPropertyCalculator.prototype.computeModes;
    let originalProperties = PhononPropertyCalculator.prototype.computeProperties;
    PhononPropertyCalculator.prototype.computeModes = function () {
        try {
            return compareCall.call(this);
        } catch (e) {
            failure = failure || e;
            throw e;
        }
    };
    PhononPropertyCalculator.prototype.computeProperties = function (state) {
        propertyCalls++;
        return originalProperties.call(this, state);
    };
    function compareCall() {
        let refInput = inputCopy(this.phonon);
        let workerInput = inputCopy(this.phonon);

        let modes = originalModes.call(this);
        let actual = { result: modes.result, vec: this.phonon.vec, addatomphase: this.phonon.addatomphase };

        let refResult = new ReferenceCalculator(refInput).computeAll();
        lastReference = refResult;
        maxDiff = Math.max(maxDiff, compareState(`${rel} call ${calls} (reference)`,
            { result: pick(refResult, MODE_KEYS), vec: refInput.vec, addatomphase: refInput.addatomphase }, actual));

        // worker transport, as computeAndApplyModes/ensureEigenvectorProperties use
        // it: pack, clone as postMessage would, compute, clone back, apply
        let packed = packPhononForWorker(workerInput);
        assert.ok(packed, 'vectors can be packed for the worker');
        let inWorker = unpackPhonon(structuredClone(packed.payload));
        let { reply } = computeForTransfer(inWorker, (ph) => originalModes.call(new PhononPropertyCalculator(ph)));
        let state = applyWorkerReply(workerInput, structuredClone(reply));
        maxDiff = Math.max(maxDiff, compareState(`${rel} call ${calls} (worker, modes)`, actual,
            { result: pick(workerInput, MODE_KEYS), vec: workerInput.vec, addatomphase: workerInput.addatomphase }));

        let packedAfter = packPhononForWorker(workerInput);
        let inWorker2 = unpackPhonon(structuredClone(packedAfter.payload));
        let workerProperties = structuredClone(originalProperties.call(new PhononPropertyCalculator(inWorker2), structuredClone(state)));
        maxDiff = Math.max(maxDiff, maxDifference(pick(refResult, EIGENVECTOR_PROPERTY_KEYS), workerProperties, `${rel} call ${calls} (worker, properties)`));

        calls++;
        return modes;
    }
    let warn = console.warn;
    console.warn = () => {};
    let phonon = new PhononJson();
    try {
        await new Promise((resolve) => phonon.getFromJson(readMaterial(rel), resolve));
        if (failure) throw failure;
        // nothing beyond the modes is computed at load
        assert.equal(propertyCalls, 0, 'no property computed at load');
        assert.ok(!hasEigenvectorProperties(phonon));
        for (let key of EIGENVECTOR_PROPERTY_KEYS) assert.equal(phonon[key], undefined, `${key} not computed at load`);
        // on demand: identical to the reference computeAll() of the last call
        assert.equal(await ensureEigenvectorProperties(phonon), true);
        assert.equal(propertyCalls, 1);
        maxDiff = Math.max(maxDiff, maxDifference(lastReference, pick(phonon, Object.keys(lastReference)), `${rel} (on demand)`));
        assert.ok(maxDiff <= TOL, `${rel}: max difference ${maxDiff}`);
        // cached: asking again computes nothing
        assert.equal(await ensureEigenvectorProperties(phonon), true);
        assert.equal(propertyCalls, 1);
    } finally {
        PhononPropertyCalculator.prototype.computeModes = originalModes;
        PhononPropertyCalculator.prototype.computeProperties = originalProperties;
        console.warn = warn;
    }
    assert.ok(calls > 0, 'computeModes was called');
    return { calls, maxDiff };
}

for (let rel of [
    'data/localdb/graphene/data.json',
    'data/phonondb2017/mp-149.json.gz',
    'data/phonondb2017/mp-39823.json.gz'   // 48 atoms, 144 bands, eigenvectors computed at load
]) {
    test(`optimised properties and worker transport match the reference: ${rel}`, async (t) => {
        let { calls, maxDiff } = await loadAndCompare(rel);
        t.diagnostic(`${calls} computeModes call(s), max difference ${maxDiff}`);
        assert.ok(maxDiff <= TOL);
    });
}

test('computeAll() equals computeModes() + computeProperties() and the reference', async () => {
    let json = readMaterial('data/localdb/graphene/data.json');
    assert.ok(Array.isArray(json.vectors));
    let phonon = new PhononJson();
    let warn = console.warn;
    console.warn = () => {};
    try {
        // the loaded object before any symmetry adaptation is not kept, so
        // adapt a fresh copy of the raw vectors with each implementation
        await new Promise((resolve) => phonon.getFromJson(structuredClone(json), resolve));
        let fresh = inputCopy(phonon);
        fresh.vec = json.vectors;   // not normalised by the loader; the same input for both
        let a = inputCopy(fresh), b = inputCopy(fresh);
        let all = new PhononPropertyCalculator(a).computeAll();
        let ref = new ReferenceCalculator(b).computeAll();
        assert.deepEqual(Object.keys(all), Object.keys(ref));
        assert.ok(maxDifference(ref, all, 'computeAll') <= TOL);
        assert.ok(maxDifference(b.vec, a.vec, 'vec') <= TOL);
    } finally {
        console.warn = warn;
    }
});

test('the plot dropdown computes the properties on demand and caches them', async () => {
    const { setupLegacyTestEnv, teardownLegacyTestEnv, loadPhononClasses } = await import('./helpers/legacy-test-env.mjs');
    let { dom } = setupLegacyTestEnv();
    let warn = console.warn;
    console.warn = () => {};
    let propertyCalls = 0;
    let originalProperties = PhononPropertyCalculator.prototype.computeProperties;
    PhononPropertyCalculator.prototype.computeProperties = function (state) {
        propertyCalls++;
        return originalProperties.call(this, state);
    };
    try {
        let { PhononWebpage } = await loadPhononClasses();
        document.body.insertAdjacentHTML('beforeend',
            '<label for="heatmap_property">Properties</label><select id="heatmap_property"><option value="none">Frequency only</option><option value="pam">PAM</option><option value="helicity">Helicity</option></select>');
        let refreshes = [];
        const dispersion = {
            setClickEvent() {}, update() {},
            refreshAppearance(options) { refreshes.push(options.heatmapProperty); }
        };
        let page = new PhononWebpage({ update() {} }, dispersion);
        page.setHeatmapPropertyDropdown(global.$('#heatmap_property'));
        page.updateSelectedModeInfoUI = () => {};
        page.phonon = new PhononJson();
        await new Promise((resolve) => page.phonon.getFromJson(readMaterial('data/localdb/graphene/data.json'), resolve));
        assert.equal(page.phonon.pam, undefined, 'nothing computed at load');
        assert.equal(propertyCalls, 0);

        global.$('#heatmap_property').val('pam').trigger('change');
        assert.equal(global.$('#heatmap_property').prop('disabled'), true, 'dropdown disabled while computing');
        assert.match(document.querySelector('label[for="heatmap_property"]').textContent, /computing/);
        await page.propertyComputation;
        assert.equal(propertyCalls, 1);
        assert.ok(Array.isArray(page.phonon.pam) && page.phonon.pam_order[0] === 6, 'PAM attached');
        assert.equal(global.$('#heatmap_property').prop('disabled'), false);
        assert.equal(document.querySelector('label[for="heatmap_property"]').textContent, 'Properties');
        assert.deepEqual(refreshes, ['pam'], 'plot recoloured after the computation');

        // another property of the same data: no recomputation
        global.$('#heatmap_property').val('helicity').trigger('change');
        await page.propertyComputation;
        assert.equal(propertyCalls, 1);
        assert.deepEqual(refreshes, ['pam', 'helicity']);
    } finally {
        PhononPropertyCalculator.prototype.computeProperties = originalProperties;
        console.warn = warn;
        teardownLegacyTestEnv(dom);
    }
});
