/*
 * Moving PhononPropertyCalculator.computeModes() and computeProperties() to a
 * Web Worker (src/phononpropertiesworker.js) and back.
 *
 * The worker receives the fields they read, with phonon.vec packed into one
 * Float64Array. For computeModes() it sends back the result, the state needed
 * later by computeProperties(), the modes computeModes() replaced in
 * phonon.vec (symmetry-adapted degenerate modes) and the phase convention it
 * set; for computeProperties() (which also receives that state) just the
 * result. Numbers go through Float64Arrays and structured clone, so they
 * arrive unchanged: applying a reply gives the same phonon object as running
 * the computation on the main thread.
 */

// everything computeModes()/computeProperties() read besides phonon.vec (see phonon_properties.js and phonon_physics.js)
export const PROPERTY_INPUT_FIELDS = [
    'kpoints', 'eigenvalues', 'lat', 'atom_pos_red', 'atom_numbers', 'atomic_numbers',
    'masses', 'natoms', 'addatomphase', 'highsym_indices', 'highsym_qpts', 'qindex',
    'line_breaks', 'symmetry_segments', 'segment_point_groups', 'crystal_symmetries'
];

/**
 * Pack the inputs of computeModes()/computeProperties(). Returns null when phonon.vec does not have
 * the regular [q][band][atom][xyz][re,im] shape (the caller then computes on
 * the main thread).
 */
export function packPhononForWorker(phonon) {
    let vec = phonon.vec;
    if (!Array.isArray(vec) || !vec.length) return null;
    let nq = vec.length;
    let first = vec.find(v => v);
    if (!Array.isArray(first) || !first.length || !Array.isArray(first[0])) return null;
    let nb = first.length, na = first[0].length;
    let present = new Uint8Array(nq);
    let data = new Float64Array(nq * nb * na * 6);
    let o = 0;
    for (let iq = 0; iq < nq; iq++) {
        let modes = vec[iq];
        if (!modes) { o += nb * na * 6; continue; }
        if (!Array.isArray(modes) || modes.length !== nb) return null;
        present[iq] = 1;
        for (let b = 0; b < nb; b++) {
            let mode = modes[b];
            if (!Array.isArray(mode) || mode.length !== na) return null;
            for (let k = 0; k < na; k++) {
                let atom = mode[k];
                if (!Array.isArray(atom) || atom.length !== 3) return null;
                for (let x = 0; x < 3; x++) {
                    let c = atom[x];
                    if (!Array.isArray(c) || c.length !== 2 || typeof c[0] !== 'number' || typeof c[1] !== 'number') return null;
                    data[o++] = c[0];
                    data[o++] = c[1];
                }
            }
        }
    }
    let fields = {};
    for (let key of PROPERTY_INPUT_FIELDS) {
        if (phonon[key] !== undefined) fields[key] = phonon[key];
    }
    return {
        payload: { fields, vec: { nq, nb, na, present, data } },
        transfer: [data.buffer, present.buffer]
    };
}

function modeFromFlat(data, o, na) {
    let mode = new Array(na);
    for (let k = 0; k < na; k++) {
        mode[k] = [
            [data[o], data[o + 1]],
            [data[o + 2], data[o + 3]],
            [data[o + 4], data[o + 5]]
        ];
        o += 6;
    }
    return mode;
}

function modeToFlat(mode, data, o) {
    for (let k = 0; k < mode.length; k++) {
        for (let x = 0; x < 3; x++) {
            data[o++] = mode[k][x][0];
            data[o++] = mode[k][x][1];
        }
    }
    return o;
}

/** Worker side: rebuild a plain phonon object from packPhononForWorker's payload. */
export function unpackPhonon(payload) {
    let phonon = Object.assign({}, payload.fields);
    let { nq, nb, na, present, data } = payload.vec;
    let stride = nb * na * 6;
    phonon.vec = new Array(nq);
    for (let iq = 0; iq < nq; iq++) {
        if (!present[iq]) continue;
        let modes = new Array(nb);
        for (let b = 0; b < nb; b++) modes[b] = modeFromFlat(data, iq * stride + b * na * 6, na);
        phonon.vec[iq] = modes;
    }
    return phonon;
}

/**
 * Worker side: run `compute(phonon)` (computeModes, returning { result, state })
 * and build the reply with its result, its state and the modes of phonon.vec
 * it replaced.
 */
export function computeForTransfer(phonon, compute) {
    let original = phonon.vec.map(modes => modes && modes.slice());
    let { result, state } = compute(phonon);
    let index = [];
    for (let iq = 0; iq < original.length; iq++) {
        if (!original[iq]) continue;
        for (let b = 0; b < original[iq].length; b++) {
            if (phonon.vec[iq][b] !== original[iq][b]) index.push(iq, b);
        }
    }
    let na = phonon.vec.find(v => v)[0].length;
    let data = new Float64Array(index.length / 2 * na * 6);
    let o = 0;
    for (let i = 0; i < index.length; i += 2) o = modeToFlat(phonon.vec[index[i]][index[i + 1]], data, o);
    let replaced = { index: Int32Array.from(index), na, data };
    return {
        reply: { result, state, replaced, addatomphase: phonon.addatomphase },
        transfer: [replaced.index.buffer, data.buffer]
    };
}

/**
 * Main thread: apply a computeForTransfer() reply to the phonon object, as
 * computeModes() + Object.assign(phonon, result) would. Returns the state.
 */
export function applyWorkerReply(phonon, reply) {
    let { index, na, data } = reply.replaced;
    for (let i = 0; i < index.length; i += 2) {
        phonon.vec[index[i]][index[i + 1]] = modeFromFlat(data, (i / 2) * na * 6, na);
    }
    if (phonon.addatomphase !== reply.addatomphase) phonon.addatomphase = reply.addatomphase;
    if (reply.result) Object.assign(phonon, reply.result);
    return reply.state;
}
