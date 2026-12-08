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
     * Compute everything in one pass over the q-points.
     * Side effect: inside degenerate manifolds on segments with a rotation
     * axis, phonon.vec is replaced by the symmetry-adapted (circularly
     * polarised) basis, so that the animation, J and PAM all refer to the
     * same modes. Frequencies and band order are never changed.
     */
    computeAll() {
        let phonon = this.phonon;
        if (!phonon.vec || !phonon.vec.length || !phonon.eigenvalues) return {};

        let nq = phonon.kpoints.length;
        let nb = phonon.eigenvalues[0].length;
        let masses = getAtomMasses(phonon);
        let isDisplacement = detectVectorConvention(phonon, masses) === 'displacement';

        let J = Array.from({ length: nq }, () => Array.from({ length: nb }, () => [0, 0, 0]));
        let pam = Array.from({ length: nq }, () => new Array(nb).fill(null));
        let pamRaw = Array.from({ length: nq }, () => new Array(nb).fill(null));
        let pamOrder = new Array(nq).fill(null);
        let pamAxis = new Array(nq).fill(null);

        let generatorAt = this.generatorsAlongPath();
        let sampleE = generatorAt.map((g, iq) => g.length && phonon.vec[iq] && (iq % 3 === 0 || (phonon.highsym_indices || []).includes(iq))
            ? phonon.vec[iq].map(mode => toEigenvector(mode, masses, isDisplacement)) : null);
        let detected = new Map();
        let atomPhase = this.detectAtomPhaseConvention(sampleE, generatorAt, detected);
        // the animation must use the same convention as the symmetry analysis
        phonon.addatomphase = atomPhase;

        // adapted eigenvectors of the previous q-point: band index -> flat vector
        let previous = null;
        let leakageWarned = false;
        let scratch = null;
        for (let iq = 0; iq < nq; iq++) {
            if (!phonon.vec[iq]) { previous = null; continue; }
            let q = phonon.kpoints[iq];
            if (!generatorAt[iq].length) {
                // no symmetry analysis here: only J is needed now, and the
                // eigenvectors only if the next q-point asks for them
                let modes = phonon.vec[iq];
                for (let b = 0; b < nb; b++) {
                    scratch = toEigenvector(modes[b], masses, isDisplacement, scratch);
                    J[iq][b] = angularMomentum(scratch);
                }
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
                pamOrder[iq] = gen.n;
                pamAxis[iq] = gen.axis;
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
                        let p = pamFromEigenvalue(eigenvalues[k], q, gen.tN, gen.n);
                        pam[iq][b] = p.integer;
                        pamRaw[iq][b] = p.value;
                        if (manifold.length > 1) {
                            E[b] = vectors[k];
                            phonon.vec[iq][b] = fromEigenvector(vectors[k], masses, isDisplacement);
                        }
                    });
                }
            }

            for (let b = 0; b < nb; b++) J[iq][b] = angularMomentum(E[b]);
            previous = (b) => E[b];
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

        for (let w of this.warnings) console.warn(w);

        return {
            vector_convention: isDisplacement ? 'displacement' : 'eigenvector',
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
            pam_axis: pamAxis,
            atom_phase_convention: atomPhase
        };
    }
}

// --------------------------------------------------------------------------
// running computeAll() in a Web Worker
// --------------------------------------------------------------------------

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

function computeInWorker(phonon) {
    let worker = getPropertyWorker();
    if (!worker) return null;
    let packed = packPhononForWorker(phonon);
    if (!packed) return null;
    let id = ++propertyRequestId;
    return new Promise((resolve, reject) => {
        propertyRequests.set(id, { resolve, reject });
        try {
            worker.postMessage({ id, payload: packed.payload }, packed.transfer);
        } catch (e) {
            // e.g. a field that cannot be cloned
            propertyRequests.delete(id);
            reject(e);
        }
    });
}

/**
 * Run PhononPropertyCalculator.computeAll() and apply its result to the phonon
 * object (Object.assign, plus the modes and phase convention computeAll()
 * itself updates). In a browser this runs in a Web Worker so that the page
 * stays responsive, and the phonon object is updated when the worker replies;
 * the result is identical to the synchronous computation, which is used
 * where Worker is not available (Node, tests) or if the worker fails.
 * Errors propagate as from the synchronous computation.
 */
export async function computeAndApplyProperties(phonon) {
    let pending = null;
    try {
        pending = computeInWorker(phonon);
    } catch (e) {
        pending = null;
    }
    if (pending) {
        try {
            applyWorkerReply(phonon, await pending);
            return;
        } catch (e) {
            console.warn('Phonon property worker unavailable; computing on the main thread:', e);
        }
    }
    Object.assign(phonon, new PhononPropertyCalculator(phonon).computeAll());
}

/**
 * Entry point used by every loader: make sure the little groups of the path
 * are known, then compute all eigenvector-derived properties and attach them
 * to the phonon object. Never throws; failures are logged and leave the
 * properties unset.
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
        await computeAndApplyProperties(phonon);
    } catch (e) {
        console.error('Failed to compute eigenvector properties:', e);
    }
}
