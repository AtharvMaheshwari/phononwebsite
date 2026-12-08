/*
 * Eigenvector-derived phonon properties: angular momentum J, helicity,
 * cycloidicity and pseudo-angular momentum (PAM).
 *
 * All conventions and formulas live in phonon_physics.js and are derived in
 * physics_behind_the_computation.md. This file only organises the loop over
 * the band path.
 */

import {
    getAtomMasses, detectVectorConvention, toEigenvector, fromEigenvector,
    angularMomentum, qReducedToCartesian, cartesianRotation, rotationAxisAngle,
    mat3Det, rotateReducedQ, buildSymmetryOperator, symmetryAtomMapping, diagonalizeInSubspace, orthonormalize,
    degenerateManifolds, pamFromEigenvalue, screwTranslation, symmetrySegments, inner,
    DEGENERACY_TOL_CM1, DEGENERACY_TOL_LOOSE_CM1
} from './phonon_physics.js';
import { computeSymmetry } from './symmetry.js';
import { packPhononForWorker, applyWorkerReply } from './phononpropertiestransfer.js';

// Eigenvalue modulus below 1 - LEAKAGE_TOL means the computed D(g) does not
// map the mode space onto itself: the result is reported as undefined.
const LEAKAGE_TOL = 0.05;

export class PhononPropertyCalculator {
    constructor(phonon) {
        this.phonon = phonon;
        this.warnings = [];
        // generator -> q-independent atom mapping of D(g) (see symmetryAtomMapping)
        this.mappingCache = new Map();
    }

    /** D(g) at q for a generator from generatorsAlongPath, reusing its atom mapping. */
    operatorFor(gen, q, atomPhase) {
        let mapping = this.mappingCache.get(gen);
        if (mapping === undefined) {
            mapping = symmetryAtomMapping(this.phonon, gen.R, gen.tau);
            this.mappingCache.set(gen, mapping);
        }
        return buildSymmetryOperator(this.phonon, gen.R, gen.tau, q, atomPhase, undefined, mapping);
    }

    /**
     * Pick the rotation used for PAM among a set of operations {R|tau}:
     * proper rotations only, highest order n first; among equal n prefer an
     * axis parallel to `preferAxis` (Cartesian unit vector), then the
     * operation with the smallest screw translation.
     * If `requireAxis` is set, only axes parallel to it are accepted.
     */
    pickGenerator(rotations, translations, preferAxis, requireAxis = false) {
        let lat = this.phonon.lat;
        let best = null;
        for (let i = 0; i < rotations.length; i++) {
            let R = rotations[i];
            if (Math.round(mat3Det(R)) !== 1) continue;
            let { axis, angle } = rotationAxisAngle(cartesianRotation(R, lat));
            if (angle < 1e-3) continue;
            let n = Math.round(2 * Math.PI / angle);
            if (Math.abs(2 * Math.PI / n - angle) > 1e-3) continue;
            let parallel = preferAxis ? Math.abs(Math.abs(axis[0] * preferAxis[0] + axis[1] * preferAxis[1] + axis[2] * preferAxis[2]) - 1) < 1e-3 : false;
            if (requireAxis && !parallel) continue;
            let tN = screwTranslation(R, translations[i], n);
            let screw = Math.hypot(tN[0] - Math.round(tN[0]), tN[1] - Math.round(tN[1]), tN[2] - Math.round(tN[2])) + 1e-9 * Math.hypot(...tN);
            let cand = { R, tau: translations[i], n, tN, axis, parallel, screw };
            if (!best ||
                n > best.n ||
                (n === best.n && parallel && !best.parallel) ||
                (n === best.n && parallel === best.parallel && screw < best.screw - 1e-9)) {
                best = cand;
            }
        }
        return best;
    }

    segmentDirection(start, end) {
        let phonon = this.phonon;
        let q0 = phonon.kpoints[start], q1 = phonon.kpoints[end - 1];
        let dq = qReducedToCartesian([q1[0] - q0[0], q1[1] - q0[1], q1[2] - q0[2]], phonon.lat);
        let norm = Math.hypot(dq[0], dq[1], dq[2]);
        return norm < 1e-8 ? null : dq.map(x => x / norm);
    }

    /**
     * Little group of a single q (reduced): all crystal operations with
     * R^{-T} q = q + G.
     */
    littleGroupAt(q) {
        let ops = this.phonon.crystal_symmetries;
        if (!ops) return null;
        let rotations = [], translations = [];
        for (let i = 0; i < ops.rotations.length; i++) {
            let qr = rotateReducedQ(ops.rotations[i], q);
            let d = [qr[0] - q[0], qr[1] - q[1], qr[2] - q[2]];
            if (d.every(x => Math.abs(x - Math.round(x)) < 1e-4)) {
                rotations.push(ops.rotations[i]);
                translations.push(ops.translations[i]);
            }
        }
        return { rotations, translations };
    }

    /**
     * Candidate rotations for PAM at every q-point (first one that works is used):
     *  - inside a segment: the highest-order rotation/screw of the line's
     *    little group, whose axis is necessarily parallel to the line;
     *  - at a high-symmetry point (segment ends listed in highsym_indices):
     *    the highest-order rotation of that point's (larger) little group.
     */
    generatorsAlongPath() {
        let phonon = this.phonon;
        let nq = phonon.kpoints.length;
        let generatorAt = Array.from({ length: nq }, () => []);
        let segments = phonon.symmetry_segments || symmetrySegments(phonon);
        let groups = phonon.segment_point_groups || [];
        let directionAt = new Array(nq).fill(null);
        for (let s = 0; s < segments.length; s++) {
            let [start, end] = segments[s];
            let dir = this.segmentDirection(start, end);
            let group = groups[s];
            let gen = null;
            if (group && group.rotations && dir) {
                gen = this.pickGenerator(group.rotations, group.translations, dir, true);
            }
            for (let iq = start; iq < end && iq < nq; iq++) { generatorAt[iq] = gen ? [gen] : []; directionAt[iq] = dir; }
        }
        let special = new Set(Array.isArray(phonon.highsym_indices) ? phonon.highsym_indices : []);
        for (let iq of special) {
            if (!(iq >= 0 && iq < nq)) continue;
            let lg = this.littleGroupAt(phonon.kpoints[iq]);
            if (!lg) continue;
            let gen = this.pickGenerator(lg.rotations, lg.translations, directionAt[iq], false);
            // the point's own rotation first; the line's rotation as fallback
            // (needed at Gamma when the data contain the direction-dependent
            // LO-TO splitting, which only has the symmetry of the line)
            if (gen) generatorAt[iq] = [gen, ...generatorAt[iq].filter(g => g.n !== gen.n || g.R !== gen.R)];
        }
        return generatorAt;
    }

    /**
     * Which phase convention do the eigenvectors follow? The correct one makes
     * D(g) map every degenerate manifold onto itself; the wrong one does not
     * (whenever atoms are mapped onto images in other cells). Tested on a few
     * q-points; falls back to phonon.addatomphase if the test is inconclusive.
     */
    detectAtomPhaseConvention(E, generatorAt, diagonalizedAt = null) {
        let phonon = this.phonon;
        let flagged = !!phonon.addatomphase;
        let score = { true: 0, false: 0 };
        let tested = 0;
        for (let iq = 0; iq < generatorAt.length && tested < 8; iq++) {
            let gen = generatorAt[iq][generatorAt[iq].length - 1];
            let q = phonon.kpoints[iq];
            if (!gen || !E[iq] || Math.hypot(q[0], q[1], q[2]) < 1e-6) continue;
            if (iq % 3 !== 0 && !(phonon.highsym_indices || []).includes(iq)) continue;
            tested++;
            let gi = generatorAt[iq].length - 1;
            for (let c of [true, false]) {
                let op = this.operatorFor(gen, q, c);
                if (!op) continue;
                for (let manifold of degenerateManifolds(phonon.eigenvalues[iq], DEGENERACY_TOL_CM1)) {
                    let basis = orthonormalize(manifold.map(b => E[iq][b]));
                    if (basis.length !== manifold.length) continue;
                    let r = diagonalizeInSubspace(basis, op);
                    score[c] += r.leakage;
                    // remembered so that computeAll need not redo it for the chosen convention
                    if (diagonalizedAt) diagonalizedAt.set(`${iq}|${c}|${gi}:${manifold.join(',')}`, r);
                }
            }
        }
        if (tested === 0) return flagged;
        let detected = score.true < score.false;
        // override the flag only when the evidence is unambiguous
        if (detected === flagged || !(score[flagged] > 0.05 && score[detected] < 0.1 * score[flagged])) return flagged;
        if (detected !== flagged) {
            this.warnings.push(`Eigenvector phase convention: data flagged addatomphase=${flagged} but symmetry test prefers ${detected} (leakage ${score[flagged].toFixed(3)} vs ${score[detected].toFixed(3)}); using ${detected}.`);
        }
        return detected;
    }

    /**
     * The part of the analysis the animation depends on, run eagerly when a
     * material is loaded: detect the vector and atomic-phase conventions and,
     * inside degenerate manifolds on segments with a rotation axis, replace
     * phonon.vec by the symmetry-adapted (circularly polarised) basis, so that
     * the animation, J and PAM all refer to the same modes. Frequencies and
     * band order are never changed. Side effects: phonon.vec and
     * phonon.addatomphase.
     *
     * Returns { result, state }: `result` holds vector_convention and
     * atom_phase_convention; `state` is what computeProperties() needs to
     * finish the job later (the adapted eigenvectors, which cannot be
     * recovered bit for bit from phonon.vec, and the D(g) eigenvalues that
     * give the PAM). Both are null when there are no eigenvectors.
     */
    computeModes() {
        let phonon = this.phonon;
        if (!phonon.vec || !phonon.vec.length || !phonon.eigenvalues) return { result: null, state: null };

        let nq = phonon.kpoints.length;
        let masses = getAtomMasses(phonon);
        let isDisplacement = detectVectorConvention(phonon, masses) === 'displacement';

        let generatorAt = this.generatorsAlongPath();
        let sampleE = generatorAt.map((g, iq) => g.length && phonon.vec[iq] && (iq % 3 === 0 || (phonon.highsym_indices || []).includes(iq))
            ? phonon.vec[iq].map(mode => toEigenvector(mode, masses, isDisplacement)) : null);
        let detected = new Map();
        let atomPhase = this.detectAtomPhaseConvention(sampleE, generatorAt, detected);
        // the animation must use the same convention as the symmetry analysis
        phonon.addatomphase = atomPhase;

        // q-index -> (band -> adapted eigenvector), for the replaced modes only
        let adaptedE = new Map();
        // q-index -> rotation used and D(g) eigenvalue of every band, or null
        let pamAt = new Array(nq).fill(null);

        // adapted eigenvectors of the previous q-point: band index -> flat vector
        let previous = null;
        let leakageWarned = false;
        for (let iq = 0; iq < nq; iq++) {
            if (!phonon.vec[iq]) { previous = null; continue; }
            let q = phonon.kpoints[iq];
            if (!generatorAt[iq].length) {
                // no symmetry analysis here: the eigenvectors are only needed
                // if the next q-point asks for them for band matching
                let modes = phonon.vec[iq];
                let lazy = [];
                previous = (b) => b < modes.length ? (lazy[b] || (lazy[b] = toEigenvector(modes[b], masses, isDisplacement))) : undefined;
                continue;
            }
            // sampleE[iq] (if any) was computed from the same, still unmodified, phonon.vec[iq]
            let E = sampleE[iq] || phonon.vec[iq].map(mode => toEigenvector(mode, masses, isDisplacement));
            sampleE[iq] = null;
            let chosen = null;
            // D(g) and the per-manifold diagonalisation depend only on (generator,
            // band set) at this q, so the loose-tolerance retry reuses them, as
            // do the ones already done by detectAtomPhaseConvention
            let ops = new Map(), diagonalized = new Map();
            let prefix = `${iq}|${atomPhase}|`;
            for (let [key, r] of detected) {
                if (key.startsWith(prefix)) { diagonalized.set(key.slice(prefix.length), r); detected.delete(key); }
            }
            let tryTolerance = (tol) => {
                let manifolds = degenerateManifolds(phonon.eigenvalues[iq], tol);
                let fallback = null;
                for (let gi = 0; gi < generatorAt[iq].length; gi++) {
                    let gen = generatorAt[iq][gi];
                    let op = ops.get(gi);
                    if (op === undefined) { op = this.operatorFor(gen, q, atomPhase); ops.set(gi, op); }
                    if (!op) continue;
                    let results = [];
                    let worst = 0;
                    for (let manifold of manifolds) {
                        let key = gi + ':' + manifold.join(',');
                        let r = diagonalized.get(key);
                        if (r === undefined) {
                            let basis = orthonormalize(manifold.map(b => E[b]));
                            r = basis.length !== manifold.length ? null : diagonalizeInSubspace(basis, op);
                            diagonalized.set(key, r);
                        }
                        if (!r) { worst = 1; break; }
                        if (r.vectors.length !== manifold.length) { worst = 1; break; }
                        worst = Math.max(worst, r.leakage);
                        if (worst > LEAKAGE_TOL) break;
                        results.push({ manifold, ...r });
                    }
                    if (worst <= LEAKAGE_TOL) return { gen, results };
                    if (!fallback || worst < fallback.worst) fallback = { gen, worst, failed: true };
                }
                return fallback;
            };
            if (generatorAt[iq].length) {
                chosen = tryTolerance(DEGENERACY_TOL_CM1);
                if (chosen && chosen.failed) chosen = tryTolerance(DEGENERACY_TOL_LOOSE_CM1);
            }
            if (chosen && chosen.failed) {
                if (!leakageWarned) {
                    this.warnings.push(`PAM: no rotation maps the modes onto themselves at q-index ${iq} (max leakage ${chosen.worst.toFixed(3)}); PAM left undefined at such points.`);
                    leakageWarned = true;
                }
                chosen = null;
            }
            if (chosen) {
                let gen = chosen.gen;
                let bands = [], lambdas = [];
                let adapted = null;
                for (let { manifold, vectors, eigenvalues } of chosen.results) {
                    // keep band identity continuous: match adapted vectors to the
                    // previous q-point's vectors of the same band indices
                    let assignment = manifold.map((_, k) => k);
                    if (manifold.length > 1 && previous) {
                        let used = new Array(vectors.length).fill(false);
                        assignment = manifold.map(b => {
                            let bestK = -1, bestO = -1;
                            let prev = previous(b);
                            for (let k = 0; k < vectors.length; k++) {
                                if (used[k] || !prev) continue;
                                let o = inner(prev, vectors[k]);
                                let ov = Math.hypot(o[0], o[1]);
                                if (ov > bestO) { bestO = ov; bestK = k; }
                            }
                            if (bestK < 0) bestK = used.indexOf(false);
                            used[bestK] = true;
                            return bestK;
                        });
                    }
                    manifold.forEach((b, idx) => {
                        let k = assignment[idx];
                        bands.push(b);
                        lambdas.push(eigenvalues[k]);
                        if (manifold.length > 1) {
                            E[b] = vectors[k];
                            if (!adapted) { adapted = new Map(); adaptedE.set(iq, adapted); }
                            adapted.set(b, vectors[k]);
                            phonon.vec[iq][b] = fromEigenvector(vectors[k], masses, isDisplacement);
                        }
                    });
                }
                pamAt[iq] = { n: gen.n, axis: gen.axis, tN: gen.tN, bands, lambdas };
            }
            previous = (b) => E[b];
        }

        for (let w of this.warnings) console.warn(w);

        return {
            result: {
                vector_convention: isDisplacement ? 'displacement' : 'eigenvector',
                atom_phase_convention: atomPhase
            },
            state: { masses, isDisplacement, adaptedE, pamAt }
        };
    }

    /**
     * The eigenvector-derived properties (J, helicity, cycloidicity, PAM),
     * computed on demand from phonon.vec after computeModes() and the `state`
     * it returned. Does not modify the phonon object.
     */
    computeProperties(state) {
        let phonon = this.phonon;
        if (!state || !phonon.vec || !phonon.vec.length || !phonon.eigenvalues) return {};

        let nq = phonon.kpoints.length;
        let nb = phonon.eigenvalues[0].length;
        let { masses, isDisplacement, adaptedE, pamAt } = state;

        let J = Array.from({ length: nq }, () => Array.from({ length: nb }, () => [0, 0, 0]));
        let pam = Array.from({ length: nq }, () => new Array(nb).fill(null));
        let pamRaw = Array.from({ length: nq }, () => new Array(nb).fill(null));
        let pamOrder = new Array(nq).fill(null);
        let pamAxis = new Array(nq).fill(null);

        let scratch = null;
        for (let iq = 0; iq < nq; iq++) {
            let modes = phonon.vec[iq];
            if (!modes) continue;
            // the replaced modes use the adapted eigenvectors themselves, the
            // others the eigenvectors of the (unchanged) modes
            let adapted = adaptedE.get(iq);
            for (let b = 0; b < nb; b++) {
                let e = adapted && adapted.get(b);
                if (!e) e = scratch = toEigenvector(modes[b], masses, isDisplacement, scratch);
                J[iq][b] = angularMomentum(e);
            }
            let p = pamAt[iq];
            if (p) {
                let q = phonon.kpoints[iq];
                pamOrder[iq] = p.n;
                pamAxis[iq] = p.axis;
                for (let i = 0; i < p.bands.length; i++) {
                    let r = pamFromEigenvalue(p.lambdas[i], q, p.tN, p.n);
                    pam[iq][p.bands[i]] = r.integer;
                    pamRaw[iq][p.bands[i]] = r.value;
                }
            }
        }

        // helicity and cycloidicity need the Cartesian direction of q
        let helicity = [], cx = [], cy = [], cz = [];
        for (let iq = 0; iq < nq; iq++) {
            let qc = qReducedToCartesian(phonon.kpoints[iq], phonon.lat);
            let n = Math.hypot(qc[0], qc[1], qc[2]);
            let u = n > 1e-8 ? qc.map(x => x / n) : [0, 0, 0];
            helicity.push(J[iq].map(j => j[0] * u[0] + j[1] * u[1] + j[2] * u[2]));
            let c = J[iq].map(j => [u[1] * j[2] - u[2] * j[1], u[2] * j[0] - u[0] * j[2], u[0] * j[1] - u[1] * j[0]]);
            cx.push(c.map(v => v[0])); cy.push(c.map(v => v[1])); cz.push(c.map(v => v[2]));
        }

        return {
            angular_momentum_x: J.map(r => r.map(j => j[0])),
            angular_momentum_y: J.map(r => r.map(j => j[1])),
            angular_momentum_z: J.map(r => r.map(j => j[2])),
            helicity,
            cycloidicity_x: cx,
            cycloidicity_y: cy,
            cycloidicity_z: cz,
            pam,
            pam_raw: pamRaw,
            pam_order: pamOrder,
            pam_axis: pamAxis
        };
    }

    /**
     * computeModes() followed by computeProperties(): everything in one go,
     * with the same side effects as computeModes().
     */
    computeAll() {
        let { result, state } = this.computeModes();
        if (!result) return {};
        return {
            vector_convention: result.vector_convention,
            ...this.computeProperties(state),
            atom_phase_convention: result.atom_phase_convention
        };
    }
}

// --------------------------------------------------------------------------
// running the computation in a Web Worker, eagerly (modes) and on demand
// (properties)
// --------------------------------------------------------------------------

/** The keys computeProperties() adds to the phonon object. */
export const EIGENVECTOR_PROPERTY_KEYS = [
    'angular_momentum_x', 'angular_momentum_y', 'angular_momentum_z', 'helicity',
    'cycloidicity_x', 'cycloidicity_y', 'cycloidicity_z',
    'pam', 'pam_raw', 'pam_order', 'pam_axis'
];

let propertyWorker = null;
let propertyWorkerFailed = false;
let propertyRequestId = 0;
const propertyRequests = new Map();

function failPropertyWorker() {
    propertyWorkerFailed = true;
    if (propertyWorker) propertyWorker.terminate();
    propertyWorker = null;
    for (let { reject } of propertyRequests.values()) reject(new Error('phonon property worker failed'));
    propertyRequests.clear();
}

function getPropertyWorker() {
    if (propertyWorkerFailed || typeof Worker === 'undefined' || typeof window === 'undefined') return null;
    if (propertyWorker) return propertyWorker;
    try {
        propertyWorker = new Worker(new URL('./phononpropertiesworker.js', import.meta.url), { type: 'module' });
        propertyWorker.onmessage = (event) => {
            let { id, reply, error } = event.data;
            let request = propertyRequests.get(id);
            if (!request) return;
            propertyRequests.delete(id);
            if (error) request.reject(new Error(error));
            else request.resolve(reply);
        };
        propertyWorker.onerror = () => failPropertyWorker();
    } catch (e) {
        failPropertyWorker();
    }
    return propertyWorker;
}

/** Post a 'modes' or 'properties' request with phonon.vec packed; null if no worker. */
function computeInWorker(type, phonon, state = null) {
    let worker = getPropertyWorker();
    if (!worker) return null;
    let packed = packPhononForWorker(phonon);
    if (!packed) return null;
    let id = ++propertyRequestId;
    return new Promise((resolve, reject) => {
        propertyRequests.set(id, { resolve, reject });
        try {
            worker.postMessage({ id, type, payload: packed.payload, state }, packed.transfer);
        } catch (e) {
            // e.g. a field that cannot be cloned
            propertyRequests.delete(id);
            reject(e);
        }
    });
}

async function inWorkerOrHere(type, phonon, state, here) {
    let pending = null;
    try {
        pending = computeInWorker(type, phonon, state);
    } catch (e) {
        pending = null;
    }
    if (pending) {
        try {
            return { reply: await pending };
        } catch (e) {
            console.warn('Phonon property worker unavailable; computing on the main thread:', e);
        }
    }
    return { local: here() };
}

// phonon object -> { modes, state, done, pending }: the outcome of the last
// computeAndApplyModes() on it, and of the on-demand properties for it
const sessions = new WeakMap();

/**
 * Run PhononPropertyCalculator.computeModes() and apply it to the phonon
 * object: the symmetry-adapted modes in phonon.vec, phonon.addatomphase,
 * vector_convention and atom_phase_convention. Properties computed for the
 * previous modes are removed (ensureEigenvectorProperties() recomputes them).
 * In a browser this runs in a Web Worker; the result is identical to the
 * synchronous computation, used where Worker is not available (Node, tests)
 * or if the worker fails. Errors propagate as from the synchronous computation.
 */
export function computeAndApplyModes(phonon) {
    let session = { state: null, done: false, pending: null, modes: null };
    sessions.set(phonon, session);
    for (let key of EIGENVECTOR_PROPERTY_KEYS) delete phonon[key];
    session.modes = (async () => {
        let { reply, local } = await inWorkerOrHere('modes', phonon, null,
            () => new PhononPropertyCalculator(phonon).computeModes());
        if (sessions.get(phonon) !== session) return;   // superseded meanwhile
        let state = reply ? applyWorkerReply(phonon, reply) : local.state;
        if (!reply && local.result) Object.assign(phonon, local.result);
        session.state = state;
    })();
    session.modes.catch(() => { if (sessions.get(phonon) === session) sessions.delete(phonon); });
    return session.modes;
}

/** True when the properties (EIGENVECTOR_PROPERTY_KEYS) of the current modes are on the phonon object. */
export function hasEigenvectorProperties(phonon) {
    let session = phonon && sessions.get(phonon);
    return !!(session && session.done);
}

/**
 * Compute J, helicity, cycloidicity and PAM for the current modes, if not done
 * yet, and attach them to the phonon object. Runs in the Web Worker when
 * available; concurrent calls share one computation and the result is cached
 * until computeAndApplyModes() runs again (new data). Resolves to true when
 * the properties are attached, false when they are not available (no
 * eigenvectors, failed analysis, or the data changed meanwhile). Never throws.
 */
export function ensureEigenvectorProperties(phonon) {
    let session = phonon && sessions.get(phonon);
    if (!session) return Promise.resolve(false);
    if (session.done) return Promise.resolve(true);
    if (!session.pending) {
        session.pending = (async () => {
            try {
                await session.modes;
                if (sessions.get(phonon) !== session || !session.state) return false;
                let state = session.state;
                let { reply, local } = await inWorkerOrHere('properties', phonon, state,
                    () => new PhononPropertyCalculator(phonon).computeProperties(state));
                if (sessions.get(phonon) !== session) return false;
                Object.assign(phonon, reply ? reply.result : local);
                session.done = true;
                session.state = null;
                return true;
            } catch (e) {
                console.error('Failed to compute eigenvector properties:', e);
                session.pending = null;
                return false;
            }
        })();
    }
    return session.pending;
}

/**
 * Entry point used by every loader: make sure the little groups of the path
 * are known, then run the eager part of the eigenvector analysis
 * (computeAndApplyModes: conventions and symmetry-adapted modes, which the
 * animation uses). The properties themselves are computed on demand by
 * ensureEigenvectorProperties(). Never throws; failures are logged and leave
 * the properties unavailable.
 */
export async function computeEigenvectorProperties(phonon, { ensureSymmetry = true } = {}) {
    try {
        // Always analysed in the browser: segment_point_groups stored in old JSON
        // files were cut differently and carry no full space group.
        if (ensureSymmetry && !phonon.symmetry_segments) {
            await computeSymmetry(phonon);
        }
    } catch (e) {
        console.error('Symmetry analysis failed; PAM will be unavailable:', e);
    }
    try {
        await computeAndApplyModes(phonon);
    } catch (e) {
        console.error('Failed to analyse the eigenvectors:', e);
    }
}
