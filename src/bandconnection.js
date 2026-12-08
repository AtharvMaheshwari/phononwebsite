/*
 * Band connection for runtime-solved phonon eigenproblems.
 *
 * The eigen-solver returns the modes of every q-point sorted by frequency.
 * To draw continuous branches the modes of neighbouring q-points have to be
 * matched ("connected"). This module does that by following each branch's
 * eigenvector:
 *
 *  - Every branch carries a reference vector r_b: its eigenvector at the
 *    previous q-point or, if that mode was degenerate, the projection of the
 *    branch's earlier reference vector onto the degenerate subspace. The
 *    projection does not depend on the (arbitrary) basis the solver picked
 *    inside the subspace, so branches keep their identity through exact
 *    degeneracies and crossings that fall on a q-point.
 *  - The modes of the new q-point are grouped into degenerate groups
 *    (|dw| <= DEGENERACY_TOL_CM1). Branch b is scored against group h with
 *    w(b,h) = sum_{j in h} |<r_b|e_j>|^2, which is basis independent.
 *  - A branch whose best group weight is >= CONFIDENT_OVERLAP (and clearly
 *    above the second best) is assigned directly. The remaining branches are
 *    assigned with the Hungarian algorithm, cost 1 - w(b,h) plus a small
 *    frequency-continuity penalty (deviation from the frequency linearly
 *    extrapolated from the previous two q-points). The penalty is capped at
 *    FREQUENCY_PENALTY_MAX, so it only breaks near-ties in the overlap.
 *  - Inside a degenerate group the branches are matched to the individual
 *    vectors by their per-vector overlaps (the frequencies are equal, so this
 *    only fixes which of the equivalent vectors each branch shows).
 *  - The connection starts afresh (frequency order) at every segment start of
 *    the path (line_breaks), as the Python code (phonon.py) does.
 *
 * Only the order of the modes is decided here; eigenvalues and eigenvectors
 * are never modified. order[b] is the index (in the solver's frequency-sorted
 * list) of the mode shown as branch b at that q-point.
 *
 * Speed: eigenvectors are kept as flat Float64Arrays (separate re/im, one
 * mode per contiguous row) and each branch is only compared with the modes
 * that are within WINDOW positions of it in frequency order; if those do not
 * carry at least WINDOW_MIN_WEIGHT of the branch's weight the full row is
 * computed. The module has no DOM dependency and is used both by
 * bandconnectionworker.js (browser, off the main thread) and synchronously
 * (Node, tests, fallback).
 */

import { solveHermitianEigenSystem } from './dynamicalmatrix.js';
import { DEGENERACY_TOL_CM1, DEGENERACY_TOL_LOOSE_CM1, degenerateManifolds } from './phonon_physics.js';

const now = () => (typeof performance !== 'undefined' ? performance.now() : Date.now());

export const CONFIDENT_OVERLAP = 0.9;
export const CONFIDENT_MARGIN = 0.5;
export const WINDOW = 6;
export const WINDOW_MIN_WEIGHT = 0.9;
export const FREQUENCY_PENALTY_MAX = 0.05;
export const FREQUENCY_PENALTY_SCALE_CM1 = 20;
// Refinement: a step is re-done through the midpoint of the q-interval when a
// branch is matched with weight < RESOLVED_OVERLAP while another group more
// than DEGENERACY_TOL_LOOSE_CM1 away in frequency holds >= RIVAL_OVERLAP of it.
export const RESOLVED_OVERLAP = 0.7;
export const RIVAL_OVERLAP = 0.2;
export const MAX_REFINE_DEPTH = 3;

/**
 * Pack eigenvectors given as vectors[mode][component] = [re, im] into
 * flat arrays: re[mode * dim + component], im[mode * dim + component].
 */
export function packComplexVectors(vectors) {
    let n = vectors.length;
    let dim = n ? vectors[0].length : 0;
    let re = new Float64Array(n * dim);
    let im = new Float64Array(n * dim);
    for (let m = 0; m < n; m++) {
        let v = vectors[m];
        let base = m * dim;
        for (let c = 0; c < dim; c++) {
            re[base + c] = v[c][0];
            im[base + c] = v[c][1];
        }
    }
    return { re, im, n, dim };
}

/** Inverse of packComplexVectors. */
export function unpackComplexVectors(packed) {
    let { re, im, n, dim } = packed;
    let vectors = new Array(n);
    for (let m = 0; m < n; m++) {
        let v = new Array(dim);
        let base = m * dim;
        for (let c = 0; c < dim; c++) {
            v[c] = [re[base + c], im[base + c]];
        }
        vectors[m] = v;
    }
    return vectors;
}

/** Segment start indices from line_breaks ([[start, end], ...]). */
export function getSegmentStarts(lineBreaks) {
    let starts = new Set([0]);
    if (Array.isArray(lineBreaks)) {
        for (let lb of lineBreaks) {
            if (Array.isArray(lb) && Number.isFinite(Number(lb[0]))) starts.add(Number(lb[0]));
        }
    }
    return starts;
}

/**
 * Hungarian algorithm (Kuhn-Munkres with potentials, O(n^3)).
 * cost: Float64Array, n x n row-major. Returns assignment[row] = column.
 */
export function hungarian(cost, n) {
    const INF = Infinity;
    let u = new Float64Array(n + 1);
    let v = new Float64Array(n + 1);
    let p = new Int32Array(n + 1);   // p[col] = row matched to col (1-based)
    let way = new Int32Array(n + 1);
    let minv = new Float64Array(n + 1);
    let used = new Uint8Array(n + 1);
    for (let i = 1; i <= n; i++) {
        p[0] = i;
        let j0 = 0;
        minv.fill(INF);
        used.fill(0);
        do {
            used[j0] = 1;
            let i0 = p[j0];
            let delta = INF;
            let j1 = 0;
            let rowBase = (i0 - 1) * n;
            for (let j = 1; j <= n; j++) {
                if (used[j]) continue;
                let cur = cost[rowBase + j - 1] - u[i0] - v[j];
                if (cur < minv[j]) { minv[j] = cur; way[j] = j0; }
                if (minv[j] < delta) { delta = minv[j]; j1 = j; }
            }
            for (let j = 0; j <= n; j++) {
                if (used[j]) { u[p[j]] += delta; v[j] -= delta; }
                else minv[j] -= delta;
            }
            j0 = j1;
        } while (p[j0] !== 0);
        do {
            let j1 = way[j0];
            p[j0] = p[j1];
            j0 = j1;
        } while (j0);
    }
    let assignment = new Int32Array(n);
    for (let j = 1; j <= n; j++) assignment[p[j] - 1] = j - 1;
    return assignment;
}

/**
 * Stateful band connector for one path. Call start() at a segment start and
 * push() for every following q-point of the same segment. Both return the
 * order for that q-point (order[branch] = solver mode index).
 *
 * options.atomPhase: optional { positions: [[x,y,z] reduced, ...] }. If
 * given, the overlaps are computed after multiplying the components of atom k
 * by exp(+2 pi i q . tau_k), i.e. in the convention without atomic phase.
 * Default: the vectors are compared as the solver returns them (phonopy's
 * convention, as phonopy's own band connection does).
 */
export class BandConnector {
    constructor(options = {}) {
        this.tol = options.degeneracyTolCm1 ?? DEGENERACY_TOL_CM1;
        this.window = options.window ?? WINDOW;
        this.atomPhase = options.atomPhase || null;
        this.maxRefineDepth = options.maxRefineDepth ?? MAX_REFINE_DEPTH;
        this.rivalGapCm1 = options.rivalGapCm1 ?? DEGENERACY_TOL_LOOSE_CM1;
        this.stats = {
            steps: 0, confident: 0, ambiguous: 0, fullRows: 0, hungarianSize: 0,
            unresolvedSteps: 0, refinedSteps: 0, extraSolves: 0, unresolvedAfterRefinement: 0,
            connectMs: 0,
        };
        this.ref = null;
        this.qPrev = null;
    }

    applyAtomPhase(packed, qpoint) {
        if (!this.atomPhase || !qpoint) return packed;
        let pos = this.atomPhase.positions;
        let { n, dim } = packed;
        let re = new Float64Array(packed.re);
        let im = new Float64Array(packed.im);
        for (let a = 0; a * 3 < dim; a++) {
            let ph = 2 * Math.PI * (qpoint[0] * pos[a][0] + qpoint[1] * pos[a][1] + qpoint[2] * pos[a][2]);
            let c = Math.cos(ph), s = Math.sin(ph);
            for (let m = 0; m < n; m++) {
                for (let x = 0; x < 3; x++) {
                    let k = m * dim + a * 3 + x;
                    let r = re[k], i = im[k];
                    re[k] = r * c - i * s;
                    im[k] = r * s + i * c;
                }
            }
        }
        return { re, im, n, dim };
    }

    /** Start a new segment: branches in frequency order. */
    start(freqs, packed, qpoint = null) {
        this.qPrev = qpoint;
        packed = this.applyAtomPhase(packed, qpoint);
        let n = packed.n;
        this.n = n;
        this.dim = packed.dim;
        this.ref = { re: new Float64Array(packed.re), im: new Float64Array(packed.im) };
        let order = new Int32Array(n);
        for (let b = 0; b < n; b++) order[b] = b;
        this.order = order;
        this.freqPrev = Float64Array.from(order, (j) => freqs[j]);
        this.freqPrev2 = null;
        return Array.from(order);
    }

    /** Connect the next q-point of the segment (no refinement). */
    push(freqs, packed, qpoint = null) {
        if (!this.ref || packed.n !== this.n) return this.start(freqs, packed, qpoint);
        let step = this.assign(freqs, packed, qpoint);
        if (step.unresolved) this.stats.unresolvedSteps++;
        this.commit(step);
        return Array.from(step.order);
    }

    /**
     * Connect the next q-point; if the match is unresolved (see
     * RESOLVED_OVERLAP) and solveAt(qpoint) -> {freqs, packed} is given,
     * first connect through the midpoint of the interval (recursively, up to
     * maxRefineDepth). The extra q-points only guide the connection; they are
     * not part of the output.
     */
    async pushRefined(freqs, packed, qpoint, solveAt, depth = 0) {
        if (!this.ref || packed.n !== this.n) return this.start(freqs, packed, qpoint);
        let step = this.assign(freqs, packed, qpoint);
        if (step.unresolved && depth === 0) this.stats.unresolvedSteps++;
        if (step.unresolved && solveAt && qpoint && this.qPrev && depth < this.maxRefineDepth) {
            let mid = [0, 1, 2].map((x) => 0.5 * (Number(this.qPrev[x]) + Number(qpoint[x])));
            let solved = null;
            try {
                solved = await solveAt(mid);
            } catch (e) {
                solved = null;
            }
            if (solved && solved.packed && solved.packed.n === this.n) {
                if (depth === 0) this.stats.refinedSteps++;
                this.stats.extraSolves++;
                this.stats.steps--; // the tentative step is redone
                await this.pushRefined(solved.freqs, solved.packed, mid, solveAt, depth + 1);
                return this.pushRefined(freqs, packed, qpoint, solveAt, depth + 1);
            }
        }
        if (step.unresolved && depth > 0) this.stats.unresolvedAfterRefinement++;
        this.commit(step);
        return Array.from(step.order);
    }

    commit(step) {
        this.ref = step.ref;
        this.order = step.order;
        this.freqPrev2 = this.freqPrev;
        this.freqPrev = step.freqBranch;
        this.qPrev = step.qpoint;
    }

    assign(freqs, packed, qpoint) {
        let t0 = now();
        let step = this.assignUntimed(freqs, packed, qpoint);
        this.stats.connectMs += now() - t0;
        return step;
    }

    assignUntimed(freqs, packed, qpoint) {
        packed = this.applyAtomPhase(packed, qpoint);
        let n = this.n, dim = this.dim;
        let { re, im } = packed;
        let refRe = this.ref.re, refIm = this.ref.im;
        this.stats.steps++;

        // degenerate groups of the new q-point (mode indices sorted by frequency)
        let groups = degenerateManifolds(Array.from(freqs), this.tol);
        let groupOf = new Int32Array(n);
        groups.forEach((g, gi) => { for (let j of g) groupOf[j] = gi; });
        let groupFreq = groups.map((g) => {
            let s = 0; for (let j of g) s += freqs[j]; return s / g.length;
        });

        // overlap |<r_b|e_j>|^2 (dense storage, windowed computation)
        let ov = new Float64Array(n * n);
        let dot = (b, j) => {
            let rb = b * dim, ej = j * dim;
            let sr = 0, si = 0;
            for (let c = 0; c < dim; c++) {
                let ar = refRe[rb + c], ai = refIm[rb + c];
                let br = re[ej + c], bi = im[ej + c];
                sr += ar * br + ai * bi;
                si += ar * bi - ai * br;
            }
            return sr * sr + si * si;
        };
        for (let b = 0; b < n; b++) {
            let i = this.order[b];
            let lo = Math.max(0, i - this.window), hi = Math.min(n - 1, i + this.window);
            // extend to whole degenerate groups (freqs sorted => groups contiguous)
            while (lo > 0 && groupOf[lo - 1] === groupOf[lo]) lo--;
            while (hi < n - 1 && groupOf[hi + 1] === groupOf[hi]) hi++;
            let sum = 0;
            for (let j = lo; j <= hi; j++) { let o = dot(b, j); ov[b * n + j] = o; sum += o; }
            if (sum < WINDOW_MIN_WEIGHT) {
                this.stats.fullRows++;
                for (let j = 0; j < lo; j++) ov[b * n + j] = dot(b, j);
                for (let j = hi + 1; j < n; j++) ov[b * n + j] = dot(b, j);
            }
        }

        // group weights w(b,h)
        let ng = groups.length;
        let w = new Float64Array(n * ng);
        for (let b = 0; b < n; b++) {
            for (let j = 0; j < n; j++) {
                let o = ov[b * n + j];
                if (o) w[b * ng + groupOf[j]] += o;
            }
        }

        // predicted frequencies (linear extrapolation within the segment)
        let pred = new Float64Array(n);
        for (let b = 0; b < n; b++) {
            pred[b] = this.freqPrev2 ? 2 * this.freqPrev[b] - this.freqPrev2[b] : this.freqPrev[b];
        }
        let penalty = (b, h) => FREQUENCY_PENALTY_MAX
            * Math.min(1, Math.abs(groupFreq[h] - pred[b]) / FREQUENCY_PENALTY_SCALE_CM1);

        // 1) confident branch -> group assignments
        let branchGroup = new Int32Array(n).fill(-1);
        let claims = groups.map(() => []);
        for (let b = 0; b < n; b++) {
            let best = -1, bestW = -1, secondW = 0;
            for (let h = 0; h < ng; h++) {
                let x = w[b * ng + h];
                if (x > bestW) { secondW = Math.max(secondW, bestW); bestW = x; best = h; }
                else if (x > secondW) secondW = x;
            }
            if (bestW >= CONFIDENT_OVERLAP && bestW - secondW >= CONFIDENT_MARGIN) claims[best].push(b);
        }
        let capacity = groups.map((g) => g.length);
        for (let h = 0; h < ng; h++) {
            if (claims[h].length && claims[h].length <= capacity[h]) {
                for (let b of claims[h]) branchGroup[b] = h;
                capacity[h] -= claims[h].length;
                this.stats.confident += claims[h].length;
            }
        }

        // 2) Hungarian for the remaining branches over the remaining slots
        let rest = [];
        for (let b = 0; b < n; b++) if (branchGroup[b] < 0) rest.push(b);
        if (rest.length) {
            let slots = [];
            for (let h = 0; h < ng; h++) for (let k = 0; k < capacity[h]; k++) slots.push(h);
            let m = rest.length;
            this.stats.ambiguous += m;
            this.stats.hungarianSize = Math.max(this.stats.hungarianSize, m);
            let cost = new Float64Array(m * m);
            for (let r = 0; r < m; r++) {
                let b = rest[r];
                for (let s = 0; s < m; s++) {
                    let h = slots[s];
                    cost[r * m + s] = 1 - w[b * ng + h] + penalty(b, h);
                }
            }
            let assignment = hungarian(cost, m);
            for (let r = 0; r < m; r++) branchGroup[rest[r]] = slots[assignment[r]];
        }

        // 3) inside each group: branches -> individual vectors
        let members = groups.map(() => []);
        for (let b = 0; b < n; b++) members[branchGroup[b]].push(b);
        let order = new Int32Array(n);
        for (let h = 0; h < ng; h++) {
            let g = groups[h], bs = members[h];
            if (g.length === 1) { order[bs[0]] = g[0]; continue; }
            let k = g.length;
            let cost = new Float64Array(k * k);
            for (let r = 0; r < k; r++) {
                for (let s = 0; s < k; s++) {
                    let o = ov[bs[r] * n + g[s]];
                    cost[r * k + s] = 1 - o + 1e-9 * Math.abs(r - s);
                }
            }
            let assignment = hungarian(cost, k);
            for (let r = 0; r < k; r++) order[bs[r]] = g[assignment[r]];
        }

        // 4) new reference vectors
        let newRe = new Float64Array(n * dim);
        let newIm = new Float64Array(n * dim);
        for (let b = 0; b < n; b++) {
            let j = order[b];
            let g = groups[groupOf[j]];
            let dst = b * dim;
            if (g.length > 1) {
                // projection of r_b onto the degenerate subspace
                let rb = b * dim;
                for (let jj of g) {
                    let ej = jj * dim;
                    let cr = 0, ci = 0; // <e_jj | r_b>
                    for (let c = 0; c < dim; c++) {
                        let er = re[ej + c], ei = im[ej + c];
                        let ar = refRe[rb + c], ai = refIm[rb + c];
                        cr += er * ar + ei * ai;
                        ci += er * ai - ei * ar;
                    }
                    for (let c = 0; c < dim; c++) {
                        let er = re[ej + c], ei = im[ej + c];
                        newRe[dst + c] += er * cr - ei * ci;
                        newIm[dst + c] += er * ci + ei * cr;
                    }
                }
                let norm2 = 0;
                for (let c = 0; c < dim; c++) norm2 += newRe[dst + c] ** 2 + newIm[dst + c] ** 2;
                if (norm2 > 1e-6) {
                    let s = 1 / Math.sqrt(norm2);
                    for (let c = 0; c < dim; c++) { newRe[dst + c] *= s; newIm[dst + c] *= s; }
                    continue;
                }
                newRe.fill(0, dst, dst + dim);
                newIm.fill(0, dst, dst + dim);
            }
            let src = j * dim;
            newRe.set(re.subarray(src, src + dim), dst);
            newIm.set(im.subarray(src, src + dim), dst);
        }
        // 5) is the match resolved? (only rivals that are visibly apart count)
        let unresolved = 0;
        for (let b = 0; b < n; b++) {
            let h = branchGroup[b];
            if (w[b * ng + h] >= RESOLVED_OVERLAP) continue;
            for (let h2 = 0; h2 < ng; h2++) {
                if (h2 !== h && w[b * ng + h2] >= RIVAL_OVERLAP
                    && Math.abs(groupFreq[h2] - groupFreq[h]) > this.rivalGapCm1) {
                    unresolved++;
                    break;
                }
            }
        }

        return {
            order,
            ref: { re: newRe, im: newIm },
            freqBranch: Float64Array.from(order, (j) => freqs[j]),
            qpoint,
            unresolved,
        };
    }
}

/**
 * Connect a whole path from precomputed data, without refinement.
 * eigenvalues[q] and packedVectors[q] in solver order; returns orders[q]
 * (order[branch] = solver mode index).
 */
export function connectBands(eigenvalues, packedVectors, lineBreaks, options = {}) {
    let starts = getSegmentStarts(lineBreaks);
    let connector = new BandConnector(options);
    let kpoints = options.kpoints || null;
    let orders = [];
    for (let q = 0; q < eigenvalues.length; q++) {
        let qp = kpoints ? kpoints[q] : null;
        orders.push(starts.has(q) || q === 0
            ? connector.start(eigenvalues[q], packedVectors[q], qp)
            : connector.push(eigenvalues[q], packedVectors[q], qp));
    }
    return { orders, stats: connector.stats };
}

/**
 * One connection step without history (compatibility helper used by
 * PhononJson.estimateRuntimeBandConnection): given the vectors of the
 * previous and the current q-point (arrays of [re, im] components) and the
 * previous order, returns the current order.
 */
export function estimateBandConnectionStep(prevVectors, vectors, prevOrder, prevFreqs = null, freqs = null) {
    let n = vectors.length;
    let zeros = new Array(n).fill(0);
    let connector = new BandConnector();
    connector.start(prevFreqs || zeros, packComplexVectors(prevVectors));
    let step = connector.push(freqs || zeros, packComplexVectors(vectors));
    // step[b] = current mode index for the branch that was solver mode b at prev
    return prevOrder.map((i) => step[i]);
}

/** Solve D(q) at an arbitrary q (no NAC direction) for refinement. */
export function makeRefinementSolver(payload) {
    if (!payload) return null;
    return async (qpoint) => {
        let es = await solveHermitianEigenSystem(payload, qpoint, null);
        return { freqs: es.eigenvaluesCm1, packed: packComplexVectors(es.eigenvectors) };
    };
}

/**
 * Solve and connect a path q-point by q-point (shared by the worker and the
 * main-thread fallback). solveIndex(q) -> { freqs, packed, ... };
 * onPoint(q, solved, order) is called as soon as q is connected.
 */
export async function connectPathAsync({ kpoints, lineBreaks, solveIndex, solveAt, options = {}, onPoint }) {
    let starts = getSegmentStarts(lineBreaks);
    let connector = new BandConnector(options);
    let refine = options.refine === false ? null : solveAt;
    for (let q = 0; q < kpoints.length; q++) {
        let solved = await solveIndex(q);
        let order = starts.has(q) || q === 0
            ? connector.start(solved.freqs, solved.packed, kpoints[q])
            : await connector.pushRefined(solved.freqs, solved.packed, kpoints[q], refine);
        await onPoint(q, solved, order);
    }
    return connector.stats;
}

/**
 * Solve and connect the whole path, connecting every q-point as soon as it
 * is solved. In a browser this runs in a Web Worker
 * (bandconnectionworker.js) so that the page stays responsive; elsewhere, or
 * if the worker fails, it runs here with `solve(qIndex)` and yields with
 * `yieldFn()` every few q-points.
 *
 * Returns { eigenvectors[q] (solver order, arrays of [re, im]),
 *           eigenvalues[q] (solver order), orders[q], stats }.
 */
export async function solveAndConnectRuntimeBands({
    payload, kpoints, qDirections, lineBreaks, solve, yieldFn, progressCallback, options = {},
}) {
    let total = kpoints.length;
    let viaWorker = null;
    try {
        viaWorker = await solveAndConnectInWorker({ payload, kpoints, qDirections, lineBreaks, progressCallback, options });
    } catch (error) {
        console.warn('Band-connection worker failed; computing on the main thread.', error);
        viaWorker = null;
    }
    if (viaWorker) return viaWorker;

    let eigenvectors = [], eigenvalues = [], orders = [];
    let stats = await connectPathAsync({
        kpoints,
        lineBreaks,
        options,
        solveAt: makeRefinementSolver(payload),
        solveIndex: async (q) => {
            let es = await solve(q);
            return { freqs: es.eigenvaluesCm1, packed: packComplexVectors(es.eigenvectors), es };
        },
        onPoint: async (q, solved, order) => {
            orders.push(order);
            eigenvectors.push(solved.es.eigenvectors);
            eigenvalues.push(solved.es.eigenvaluesCm1);
            if (progressCallback) progressCallback({ phase: 'compute', loaded: q + 1, total });
            if (yieldFn && ((q + 1) % 4 === 0 || q + 1 === total)) await yieldFn();
        },
    });
    return { eigenvectors, eigenvalues, orders, stats };
}

let bandWorker = null;
let bandWorkerFailed = false;

function getBandWorker() {
    if (bandWorkerFailed || typeof Worker === 'undefined' || typeof window === 'undefined') return null;
    if (bandWorker) return bandWorker;
    try {
        bandWorker = new Worker(new URL('./bandconnectionworker.js', import.meta.url), { type: 'module' });
    } catch (e) {
        bandWorkerFailed = true;
        bandWorker = null;
    }
    return bandWorker;
}

let bandRequestId = 0;

function solveAndConnectInWorker({ payload, kpoints, qDirections, lineBreaks, progressCallback, options }) {
    let worker = getBandWorker();
    if (!worker) return Promise.resolve(null);
    let id = ++bandRequestId;
    let total = kpoints.length;
    // The cached ASR-corrected force constants are recomputed in the worker.
    let { _cached_asr_force_constants_compact, ...payloadToSend } = payload;
    return new Promise((resolve, reject) => {
        let eigenvectors = new Array(total), eigenvalues = new Array(total), orders = new Array(total);
        let received = 0;
        let finish = (fn) => {
            worker.removeEventListener('message', onMessage);
            worker.removeEventListener('error', onError);
            fn();
        };
        let onError = (event) => {
            bandWorkerFailed = true;
            try { worker.terminate(); } catch (e) { /* ignore */ }
            bandWorker = null;
            finish(() => reject(new Error(event && event.message || 'band-connection worker error')));
        };
        let onMessage = (event) => {
            let msg = event.data;
            if (!msg || msg.id !== id) return;
            if (msg.error) { finish(() => reject(new Error(msg.error))); return; }
            if (msg.done) {
                if (received !== total) { finish(() => reject(new Error('band-connection worker: missing q-points'))); return; }
                finish(() => resolve({ eigenvectors, eigenvalues, orders, stats: msg.stats }));
                return;
            }
            let q = msg.qIndex;
            eigenvectors[q] = unpackComplexVectors({ re: msg.re, im: msg.im, n: msg.n, dim: msg.dim });
            eigenvalues[q] = Array.from(msg.freqs);
            orders[q] = Array.from(msg.order);
            received++;
            if (progressCallback) progressCallback({ phase: 'compute', loaded: received, total });
        };
        worker.addEventListener('message', onMessage);
        worker.addEventListener('error', onError);
        try {
            worker.postMessage({ id, payload: payloadToSend, kpoints, qDirections, lineBreaks, options });
        } catch (e) {
            finish(() => reject(e));
        }
    });
}
