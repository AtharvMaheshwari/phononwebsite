//from phonopy
var atomic_mass = [null,1.00794,4.002602,6.941,9.012182,10.811,12.0107,14.0067,15.9994,
18.9984032,20.1797, 22.98976928,24.305,26.9815386,28.0855,30.973762,32.065,35.453,39.948,
39.0983,40.078,44.955912,47.867,50.9415,51.9961,54.938045,55.845,58.933195,58.6934,63.546,
65.38,69.723,72.64,74.9216,78.96,79.904,83.798,85.4678,87.62,88.90585,91.224,92.90638,95.96,
null,101.07,102.9055,106.42,107.8682,112.411,114.818,118.71,121.76,127.6,126.90447,131.293,
132.9054519,137.327,138.90547,140.116,140.90765,144.242,null,150.36,151.964,157.25,
158.92535,162.5,164.93032,167.259,168.93421,173.054,174.9668,178.49,180.94788,183.84,
186.207,190.23,192.217,195.084,196.966569,200.59,204.3833,207.2,208.9804,null,null,null,
null,null,null,232.03806,231.03588,238.02891,null,null,null,null,null,null,null,null,
null,null,null,null,null,null,null,null,null,null,null,null,null,null,null,null,null,null];

/*
 * Shared phonon-physics kernel.
 *
 * Every physical quantity that depends on phonon eigenvectors (angular
 * momentum, helicity, cycloidicity, pseudo-angular momentum, symmetry
 * adaptation of degenerate modes) is computed from the functions in this
 * file, so that there is exactly one definition of each convention.
 * The derivations are written out in physics_behind_the_computation.md.
 *
 * Conventions (see the document, section "Conventions"):
 *  - Lattice vectors are the ROWS of `lat` (Angstrom). Reduced reciprocal
 *    vectors are given without the 2*pi factor, so q_cart . r_cart =
 *    2*pi * q_red . r_red.
 *  - Displacement of atom kappa in cell L for a mode (q, nu):
 *        u(kappa, L, t) = (1/sqrt(m_kappa)) Re[ e_kappa exp(i(q.L + c q.r_kappa - w t)) ]
 *    with c = 1 when the eigenvectors carry the atomic-position phase
 *    convention (phonon.addatomphase === true) and c = 0 otherwise.
 *  - A space-group operation g = {R|tau} acts ACTIVELY on displacement
 *    fields: (g u)(R r + tau) = R u(r).  D(g) is its matrix on the
 *    mass-weighted eigenvectors e at the wavevector q (requires Rq = q + G).
 *  - Pseudo-angular momentum m of a mode under an n-fold rotation (or
 *    screw) g whose axis is parallel to q:
 *        D(g) e = exp(-i 2 pi q.t_n / n) exp(-i 2 pi m / n) e,
 *    t_n = sum_{k=0}^{n-1} R^k tau (the screw translation after n steps).
 *    PAM_SIGN below fixes the minus sign of exp(-i 2 pi m / n); with it a
 *    single atom moving counter-clockwise about +z has J_z = +1 and m = +1.
 */

const PAM_SIGN = -1;

// Two frequencies closer than this (cm^-1) are treated as degenerate.
// Two frequencies closer than this (cm^-1) are treated as degenerate.
// Interpolated or plane-wave data split exact degeneracies by up to a few
// tenths of cm^-1 (0.2 cm^-1 at K in the graphene example), so a q-point is
// first analysed with the tight tolerance and, only if a symmetry operator
// then fails to map a group onto itself, again with the loose one. Merging two
// accidentally close bands is harmless because D(g) separates them again.
const DEGENERACY_TOL_CM1 = 0.05;
const DEGENERACY_TOL_LOOSE_CM1 = 1.0;

// --------------------------------------------------------------------------
// small dense 3x3 helpers (row-major arrays)
// --------------------------------------------------------------------------

function mat3Mul(A, B) {
    let C = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    for (let i = 0; i < 3; i++)
        for (let j = 0; j < 3; j++)
            C[i][j] = A[i][0] * B[0][j] + A[i][1] * B[1][j] + A[i][2] * B[2][j];
    return C;
}

function mat3Transpose(A) {
    return [[A[0][0], A[1][0], A[2][0]], [A[0][1], A[1][1], A[2][1]], [A[0][2], A[1][2], A[2][2]]];
}

function mat3Det(m) {
    return m[0][0] * (m[1][1] * m[2][2] - m[2][1] * m[1][2]) -
           m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) +
           m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
}

function mat3Inv(m) {
    let det = mat3Det(m);
    if (Math.abs(det) < 1e-14) return null;
    return [
        [(m[1][1] * m[2][2] - m[2][1] * m[1][2]) / det, (m[0][2] * m[2][1] - m[0][1] * m[2][2]) / det, (m[0][1] * m[1][2] - m[0][2] * m[1][1]) / det],
        [(m[1][2] * m[2][0] - m[1][0] * m[2][2]) / det, (m[0][0] * m[2][2] - m[0][2] * m[2][0]) / det, (m[1][0] * m[0][2] - m[0][0] * m[1][2]) / det],
        [(m[1][0] * m[2][1] - m[2][0] * m[1][1]) / det, (m[2][0] * m[0][1] - m[0][0] * m[2][1]) / det, (m[0][0] * m[1][1] - m[1][0] * m[0][1]) / det]
    ];
}

function mat3Vec(M, v) {
    return [
        M[0][0] * v[0] + M[0][1] * v[1] + M[0][2] * v[2],
        M[1][0] * v[0] + M[1][1] * v[1] + M[1][2] * v[2],
        M[2][0] * v[0] + M[2][1] * v[1] + M[2][2] * v[2]
    ];
}

function dot3(a, b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

// --------------------------------------------------------------------------
// lattice / coordinate conversions
// --------------------------------------------------------------------------

/** Reciprocal lattice (rows b_i, no 2*pi): b_i . a_j = delta_ij. */
function reciprocalLattice(lat) {
    let a1 = lat[0], a2 = lat[1], a3 = lat[2];
    let cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    let b1 = cross(a2, a3), b2 = cross(a3, a1), b3 = cross(a1, a2);
    let v = dot3(a1, b1);
    return [b1.map(x => x / v), b2.map(x => x / v), b3.map(x => x / v)];
}

/** Reduced reciprocal coordinates -> Cartesian (1/Angstrom, no 2*pi). */
function qReducedToCartesian(qRed, lat) {
    let b = reciprocalLattice(lat);
    return [0, 1, 2].map(x => qRed[0] * b[0][x] + qRed[1] * b[1][x] + qRed[2] * b[2][x]);
}

/** Rotation in reduced (direct-lattice) coordinates -> Cartesian: A R A^-1 with A = lat^T. */
function cartesianRotation(Rfrac, lat) {
    let A = mat3Transpose(lat);
    let Ainv = mat3Inv(A);
    return mat3Mul(A, mat3Mul(Rfrac, Ainv));
}

/** Action of a direct-space rotation on reduced reciprocal coordinates: q -> R^{-T} q. */
function rotateReducedQ(Rfrac, qRed) {
    let Rinv = mat3Inv(Rfrac);
    return mat3Vec(mat3Transpose(Rinv), qRed);
}

/** Axis (unit, Cartesian), angle in [0, pi], and determinant of a Cartesian rotation. */
function rotationAxisAngle(Rcart) {
    let det = mat3Det(Rcart) < 0 ? -1 : 1;
    let M = det < 0 ? Rcart.map(row => row.map(x => -x)) : Rcart;
    let cosA = Math.max(-1, Math.min(1, (M[0][0] + M[1][1] + M[2][2] - 1) / 2));
    let angle = Math.acos(cosA);
    let axis;
    if (angle < 1e-6) {
        axis = [0, 0, 1];
        angle = 0;
    } else if (Math.PI - angle < 1e-6) {
        // M + I = 2 n n^T for a 180 degree rotation: take its largest column
        let best = null, bestNorm = 0;
        for (let c = 0; c < 3; c++) {
            let col = [M[0][c] + (c === 0 ? 1 : 0), M[1][c] + (c === 1 ? 1 : 0), M[2][c] + (c === 2 ? 1 : 0)];
            let n = Math.hypot(col[0], col[1], col[2]);
            if (n > bestNorm) { bestNorm = n; best = col; }
        }
        axis = best.map(x => x / bestNorm);
        angle = Math.PI;
    } else {
        axis = [M[2][1] - M[1][2], M[0][2] - M[2][0], M[1][0] - M[0][1]];
        let n = Math.hypot(axis[0], axis[1], axis[2]);
        axis = axis.map(x => x / n);
    }
    return { axis, angle, det };
}

// --------------------------------------------------------------------------
// eigenvector conventions: displacement-like vs mass-weighted eigenvectors
// --------------------------------------------------------------------------

/** Mass (amu) of every atom of the primitive cell. */
function getAtomMasses(phonon) {
    let n = phonon.natoms;
    if (Array.isArray(phonon.masses) && phonon.masses.length === n &&
        phonon.masses.every(m => Number.isFinite(Number(m)) && Number(m) > 0)) {
        return phonon.masses.map(Number);
    }
    let numbers = phonon.atom_numbers || phonon.atomic_numbers || [];
    return Array.from({ length: n }, (_, i) => {
        let m = atomic_mass[numbers[i]];
        return Number.isFinite(m) && m > 0 ? m : 1.0;
    });
}

/**
 * Decide whether phonon.vec holds displacement patterns (u ~ e / sqrt(m))
 * or true orthonormal eigenvectors e. Eigenvectors of one q-point are
 * mutually orthogonal in the plain metric; displacements are orthogonal in
 * the mass metric sum_k m_k u_k^* u'_k. We measure both on a few q-points
 * and pick the metric in which the set is more orthogonal.
 * Returns 'eigenvector' when both are equivalent (one species).
 */
function detectVectorConvention(phonon, masses) {
    let vec = phonon.vec;
    let distinct = new Set(masses.map(m => m.toFixed(6)));
    if (!vec || distinct.size <= 1) return 'eigenvector';

    let qSamples = [];
    for (let iq = 0; iq < vec.length && qSamples.length < 4; iq += Math.max(1, Math.floor(vec.length / 4))) {
        if (vec[iq] && vec[iq].length) qSamples.push(iq);
    }
    let offPlain = 0, offMass = 0;
    for (let iq of qSamples) {
        let modes = vec[iq];
        let nb = Math.min(modes.length, 12);
        for (let a = 0; a < nb; a++) {
            for (let b = a + 1; b < nb; b++) {
                let pr = 0, pi = 0, mr = 0, mi = 0, na = 0, nb2 = 0, nma = 0, nmb = 0;
                for (let k = 0; k < modes[a].length; k++) {
                    for (let x = 0; x < 3; x++) {
                        let [ar, ai] = modes[a][k][x];
                        let [br, bi] = modes[b][k][x];
                        let re = ar * br + ai * bi, im = ar * bi - ai * br;
                        pr += re; pi += im;
                        mr += masses[k] * re; mi += masses[k] * im;
                        na += ar * ar + ai * ai; nb2 += br * br + bi * bi;
                        nma += masses[k] * (ar * ar + ai * ai); nmb += masses[k] * (br * br + bi * bi);
                    }
                }
                offPlain += Math.hypot(pr, pi) / Math.sqrt(na * nb2 || 1);
                offMass += Math.hypot(mr, mi) / Math.sqrt(nma * nmb || 1);
            }
        }
    }
    return offMass < offPlain ? 'displacement' : 'eigenvector';
}

/**
 * One mode of phonon.vec ([natoms][3][re,im]) -> normalized mass-weighted
 * eigenvector, flat Float64Array [re0, im0, re1, im1, ...] of length 6*natoms.
 */
function toEigenvector(modeVec, masses, isDisplacement, target = null) {
    let n = modeVec.length;
    // `target` (optional): a Float64Array of length 6*natoms to fill instead of allocating
    let out = target && target.length === 6 * n ? target : new Float64Array(6 * n);
    let norm = 0;
    for (let k = 0; k < n; k++) {
        let s = isDisplacement ? Math.sqrt(masses[k]) : 1;
        let atom = modeVec[k];
        for (let x = 0; x < 3; x++) {
            let c = atom[x];
            let re = c[0] * s, im = c[1] * s;
            out[6 * k + 2 * x] = re;
            out[6 * k + 2 * x + 1] = im;
            norm += re * re + im * im;
        }
    }
    norm = Math.sqrt(norm);
    if (norm > 0) for (let i = 0; i < out.length; i++) out[i] /= norm;
    return out;
}

/** Inverse of toEigenvector, returning the [natoms][3][re,im] layout normalized to 1. */
function fromEigenvector(flat, masses, isDisplacement) {
    let n = flat.length / 6;
    let modeVec = [];
    let norm = 0;
    for (let k = 0; k < n; k++) {
        let s = isDisplacement ? 1 / Math.sqrt(masses[k]) : 1;
        let atom = [];
        for (let x = 0; x < 3; x++) {
            let re = flat[6 * k + 2 * x] * s, im = flat[6 * k + 2 * x + 1] * s;
            atom.push([re, im]);
            norm += re * re + im * im;
        }
        modeVec.push(atom);
    }
    norm = Math.sqrt(norm);
    if (norm > 0) modeVec.forEach(atom => atom.forEach(c => { c[0] /= norm; c[1] /= norm; }));
    return modeVec;
}

// --------------------------------------------------------------------------
// complex vector helpers on flat interleaved arrays
// --------------------------------------------------------------------------

/** <a|b> = sum conj(a_i) b_i */
function inner(a, b) {
    let re = 0, im = 0;
    for (let i = 0; i < a.length; i += 2) {
        re += a[i] * b[i] + a[i + 1] * b[i + 1];
        im += a[i] * b[i + 1] - a[i + 1] * b[i];
    }
    return [re, im];
}

function axpy(y, cRe, cIm, x) {
    // y += c * x
    for (let i = 0; i < y.length; i += 2) {
        y[i] += cRe * x[i] - cIm * x[i + 1];
        y[i + 1] += cRe * x[i + 1] + cIm * x[i];
    }
}

function normalizeInPlace(v) {
    let n = 0;
    for (let i = 0; i < v.length; i++) n += v[i] * v[i];
    n = Math.sqrt(n);
    if (n > 0) for (let i = 0; i < v.length; i++) v[i] /= n;
    return n;
}

/** Modified Gram-Schmidt; drops vectors whose residual norm is below minNorm. */
function orthonormalize(vectors, minNorm = 1e-6) {
    let out = [];
    for (let v of vectors) {
        let w = Float64Array.from(v);
        for (let u of out) {
            let [re, im] = inner(u, w);
            axpy(w, -re, -im, u);
        }
        if (normalizeInPlace(w) > minNorm) out.push(w);
    }
    return out;
}

// --------------------------------------------------------------------------
// angular momentum
// --------------------------------------------------------------------------

/**
 * Phonon angular momentum (units of hbar) of a normalized mass-weighted
 * eigenvector: J_z = sum_k 2 Im(e_kx^* e_ky) (and cyclic). Equivalent to
 * the |<R|e>|^2 - |<L|e>|^2 projection of Zhang and Niu (PRL 112, 085503).
 */
function angularMomentum(e) {
    let jx = 0, jy = 0, jz = 0;
    for (let i = 0; i < e.length; i += 6) {
        let xr = e[i], xi = e[i + 1], yr = e[i + 2], yi = e[i + 3], zr = e[i + 4], zi = e[i + 5];
        jx += 2 * (yr * zi - yi * zr);
        jy += 2 * (zr * xi - zi * xr);
        jz += 2 * (xr * yi - xi * yr);
    }
    return [jx, jy, jz];
}

// --------------------------------------------------------------------------
// representation of space-group operations on eigenvectors
// --------------------------------------------------------------------------

/**
 * Build the operator D(g) for g = {R|tau} at the reduced wavevector q.
 * D is a permutation of atoms times a 3x3 rotation times one phase per atom,
 * stored sparsely:  (D e)_{perm[i]} = phase[i] * Rcart * e_i.
 *
 * Phase (derived in the document, section "Representation matrix"):
 *   c = 0:  phase_i = exp(-2 pi i (q+G) . T_i),  T_i = R r_i + tau - r_perm(i)  (lattice vector)
 *   c = 1:  phase_i = exp( 2 pi i [G . r_perm(i) - (q+G) . tau])
 * with q + G = R^{-T} q (reduced coordinates).
 *
 * Returns null if R does not leave q invariant (mod G) or if an atom has no image.
 *
 * `mapping` (optional) is the result of symmetryAtomMapping(phonon, Rfrac, tau, tol)
 * for the same operation; it does not depend on q, so callers that build the
 * operator at many q-points can compute it once and pass it in.
 */
function buildSymmetryOperator(phonon, Rfrac, tau, qRed, atomPhaseConvention, tol = 1e-3, mapping = undefined) {
    let pos = phonon.atom_pos_red;
    let lat = phonon.lat;
    let n = pos.length;
    let qRot = rotateReducedQ(Rfrac, qRed);
    let Gf = [qRot[0] - qRed[0], qRot[1] - qRed[1], qRot[2] - qRed[2]];
    let G = Gf.map(Math.round);
    if (Math.abs(Gf[0] - G[0]) > 1e-4 || Math.abs(Gf[1] - G[1]) > 1e-4 || Math.abs(Gf[2] - G[2]) > 1e-4) {
        return null;
    }
    let qPlusG = [qRed[0] + G[0], qRed[1] + G[1], qRed[2] + G[2]];
    if (mapping === undefined) mapping = symmetryAtomMapping(phonon, Rfrac, tau, tol);
    if (!mapping) return null;
    let { perm, T } = mapping;

    let phaseRe = new Float64Array(n);
    let phaseIm = new Float64Array(n);
    for (let i = 0; i < n; i++) {
        let angle;
        if (atomPhaseConvention) {
            angle = 2 * Math.PI * (dot3(G, pos[perm[i]]) - dot3(qPlusG, tau));
        } else {
            angle = -2 * Math.PI * dot3(qPlusG, T[i]);
        }
        phaseRe[i] = Math.cos(angle);
        phaseIm[i] = Math.sin(angle);
    }
    return {
        perm, phaseRe, phaseIm,
        Rcart: mapping.Rcart || cartesianRotation(Rfrac, lat),
        Rfrac, tau, G, q: qRed
    };
}

/**
 * The q-independent part of D(g) for g = {R|tau}: the atom permutation perm
 * (R r_i + tau = r_perm(i) + T_i) with the lattice vectors T_i, and R in
 * Cartesian coordinates. Returns null if an atom has no image.
 */
function symmetryAtomMapping(phonon, Rfrac, tau, tol = 1e-3) {
    let pos = phonon.atom_pos_red;
    let lat = phonon.lat;
    let n = pos.length;
    let types = phonon.atom_numbers || phonon.atomic_numbers || null;

    let perm = new Int32Array(n);
    let T = new Array(n);
    for (let i = 0; i < n; i++) {
        let rp = mat3Vec(Rfrac, pos[i]);
        rp = [rp[0] + tau[0], rp[1] + tau[1], rp[2] + tau[2]];
        let best = -1, bestDist = Infinity, bestT = null;
        for (let j = 0; j < n; j++) {
            if (types && types[j] !== types[i]) continue;
            let d0 = rp[0] - pos[j][0], d1 = rp[1] - pos[j][1], d2 = rp[2] - pos[j][2];
            let T0 = Math.round(d0), T1 = Math.round(d1), T2 = Math.round(d2);
            let f0 = d0 - T0, f1 = d1 - T1, f2 = d2 - T2;
            let dist = Math.hypot(
                f0 * lat[0][0] + f1 * lat[1][0] + f2 * lat[2][0],
                f0 * lat[0][1] + f1 * lat[1][1] + f2 * lat[2][1],
                f0 * lat[0][2] + f1 * lat[1][2] + f2 * lat[2][2]);
            if (dist < bestDist) { bestDist = dist; best = j; bestT = [T0, T1, T2]; }
        }
        if (best < 0 || bestDist > tol * 10 + 1e-2) return null;
        perm[i] = best;
        T[i] = bestT;
    }
    return { perm, T, Rcart: cartesianRotation(Rfrac, lat) };
}

/** (D e) for a flat eigenvector e. */
function applySymmetryOperator(op, e) {
    let out = new Float64Array(e.length);
    let R = op.Rcart;
    let R00 = R[0][0], R01 = R[0][1], R02 = R[0][2];
    let R10 = R[1][0], R11 = R[1][1], R12 = R[1][2];
    let R20 = R[2][0], R21 = R[2][1], R22 = R[2][2];
    let perm = op.perm, phaseRe = op.phaseRe, phaseIm = op.phaseIm;
    for (let i = 0; i < perm.length; i++) {
        let o = 6 * perm[i], s = 6 * i;
        let pr = phaseRe[i], pi = phaseIm[i];
        let xr = e[s], xi = e[s + 1], yr = e[s + 2], yi = e[s + 3], zr = e[s + 4], zi = e[s + 5];
        // same summation order as sum_b R[a][b] e_b starting from 0
        let re, im;
        re = 0; re += R00 * xr; re += R01 * yr; re += R02 * zr;
        im = 0; im += R00 * xi; im += R01 * yi; im += R02 * zi;
        out[o] = pr * re - pi * im;
        out[o + 1] = pr * im + pi * re;
        re = 0; re += R10 * xr; re += R11 * yr; re += R12 * zr;
        im = 0; im += R10 * xi; im += R11 * yi; im += R12 * zi;
        out[o + 2] = pr * re - pi * im;
        out[o + 3] = pr * im + pi * re;
        re = 0; re += R20 * xr; re += R21 * yr; re += R22 * zr;
        im = 0; im += R20 * xi; im += R21 * yi; im += R22 * zi;
        out[o + 4] = pr * re - pi * im;
        out[o + 5] = pr * im + pi * re;
    }
    return out;
}

// --------------------------------------------------------------------------
// diagonalisation of a (small) unitary operator restricted to a subspace
// --------------------------------------------------------------------------

function jacobiSymmetric(A) {
    let n = A.length;
    A = A.map(r => r.slice());
    let V = Array.from({ length: n }, (_, i) => Array.from({ length: n }, (_, j) => (i === j ? 1 : 0)));
    for (let sweep = 0; sweep < 100; sweep++) {
        let off = 0;
        for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) off += A[p][q] * A[p][q];
        if (off < 1e-24) break;
        for (let p = 0; p < n; p++) {
            for (let q = p + 1; q < n; q++) {
                if (Math.abs(A[p][q]) < 1e-300) continue;
                let theta = (A[q][q] - A[p][p]) / (2 * A[p][q]);
                let t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
                let c = 1 / Math.sqrt(t * t + 1), s = t * c;
                for (let k = 0; k < n; k++) {
                    let akp = A[k][p], akq = A[k][q];
                    A[k][p] = c * akp - s * akq;
                    A[k][q] = s * akp + c * akq;
                }
                for (let k = 0; k < n; k++) {
                    let apk = A[p][k], aqk = A[q][k];
                    A[p][k] = c * apk - s * aqk;
                    A[q][k] = s * apk + c * aqk;
                }
                for (let k = 0; k < n; k++) {
                    let vkp = V[k][p], vkq = V[k][q];
                    V[k][p] = c * vkp - s * vkq;
                    V[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    return { values: A.map((r, i) => r[i]), vectors: V };
}

/**
 * Given an orthonormal basis (flat vectors) of an invariant subspace of the
 * unitary operator `op`, return a new orthonormal basis made of eigenvectors
 * of op, with their eigenvalues lambda (complex [re, im]).
 *
 * The m x m matrix M_ab = <b_a|D b_b> is unitary. We diagonalise the
 * Hermitian matrix H = (M + M^dag)/2 + c (M - M^dag)/(2i), which has the same
 * eigenvectors and maps an eigenphase phi of M to cos(phi) + c sin(phi), using
 * a real 2m x 2m embedding (each eigenvalue appears twice; complex
 * Gram-Schmidt removes the copies).
 * cos(phi) + c sin(phi) is not one-to-one: two phases symmetric about
 * atan(c) give the same value, and along a screw axis the phases drift with q,
 * so for some q they do. Several values of c are therefore tried and the
 * result with the smallest leakage is kept.
 */
const HERMITIAN_MIX = [0.6180339887498949, 0.2679491924311227, 1.4142135623730951];

function diagonalizeInSubspace(basis, op) {
    let m = basis.length;
    let images = basis.map(b => applySymmetryOperator(op, b));
    let M = basis.map(a => images.map(Db => inner(a, Db)));
    if (m === 1) {
        return { vectors: [Float64Array.from(basis[0])], eigenvalues: [M[0][0]], leakage: 1 - Math.hypot(M[0][0][0], M[0][0][1]) };
    }
    let best = null;
    for (let c of HERMITIAN_MIX) {
        let r = diagonalizeWithMix(basis, op, M, c);
        if (!best || r.leakage < best.leakage) best = r;
        if (best.leakage < 1e-8) break;
    }
    return best;
}

function diagonalizeWithMix(basis, op, M, c) {
    let m = basis.length;
    // H_ab = (M_ab + conj(M_ba))/2 + c (M_ab - conj(M_ba))/(2i)
    let Hr = [], Hi = [];
    for (let a = 0; a < m; a++) {
        Hr.push([]); Hi.push([]);
        for (let b = 0; b < m; b++) {
            let [mr, mi] = M[a][b];
            let [nr, ni] = [M[b][a][0], -M[b][a][1]]; // conj(M_ba)
            let sr = (mr + nr) / 2, si = (mi + ni) / 2;
            let dr = mr - nr, di = mi - ni;
            // (d)/(2i) = -i d / 2 = (di/2) - i (dr/2)
            Hr[a].push(sr + c * di / 2);
            Hi[a].push(si - c * dr / 2);
        }
    }
    let S = Array.from({ length: 2 * m }, () => new Array(2 * m).fill(0));
    for (let a = 0; a < m; a++) {
        for (let b = 0; b < m; b++) {
            S[a][b] = Hr[a][b]; S[a + m][b + m] = Hr[a][b];
            S[a][b + m] = -Hi[a][b]; S[a + m][b] = Hi[a][b];
        }
    }
    let { values, vectors } = jacobiSymmetric(S);
    let order = values.map((v, i) => i).sort((x, y) => values[x] - values[y]);
    let coeffs = order.map(k => {
        let v = new Float64Array(2 * m);
        for (let a = 0; a < m; a++) { v[2 * a] = vectors[a][k]; v[2 * a + 1] = vectors[a + m][k]; }
        return v;
    });
    let ortho = orthonormalize(coeffs, 1e-4).slice(0, m);
    let leakage = 0;
    let result = ortho.map(cv => {
        let v = new Float64Array(basis[0].length);
        for (let a = 0; a < m; a++) axpy(v, cv[2 * a], cv[2 * a + 1], basis[a]);
        normalizeInPlace(v);
        let lam = inner(v, applySymmetryOperator(op, v));
        leakage = Math.max(leakage, 1 - Math.hypot(lam[0], lam[1]));
        return { v, lam };
    });
    if (result.length < m) leakage = 1;
    return { vectors: result.map(r => r.v), eigenvalues: result.map(r => r.lam), leakage };
}

/** Group band indices into degenerate manifolds at one q-point. */
function degenerateManifolds(freqs, tol = DEGENERACY_TOL_CM1) {
    let order = freqs.map((f, i) => i).sort((a, b) => freqs[a] - freqs[b]);
    let groups = [];
    let current = [];
    for (let idx of order) {
        if (current.length && Math.abs(freqs[idx] - freqs[current[current.length - 1]]) > tol) {
            groups.push(current);
            current = [];
        }
        current.push(idx);
    }
    if (current.length) groups.push(current);
    return groups.map(g => g.sort((a, b) => a - b));
}

/**
 * Pseudo-angular momentum from the eigenvalue lambda of D(g) for an n-fold
 * rotation/screw g with screw translation t_n = sum_k R^k tau (reduced):
 *   lambda = exp(-2 pi i q.t_n / n) exp(PAM_SIGN * 2 pi i m / n).
 * Returns {value, integer} where value is the raw (unrounded) m in [0, n).
 */
function pamFromEigenvalue(lam, qRed, tN, n) {
    let comp = 2 * Math.PI * dot3(qRed, tN) / n;
    let re = lam[0] * Math.cos(comp) - lam[1] * Math.sin(comp);
    let im = lam[0] * Math.sin(comp) + lam[1] * Math.cos(comp);
    let phase = Math.atan2(im, re);
    let m = PAM_SIGN * n * phase / (2 * Math.PI);
    m = ((m % n) + n) % n;
    if (n - m < 1e-6) m = 0;
    let rounded = Math.round(m) % n;
    let integer = Math.abs(m - Math.round(m)) < 0.05 ? rounded : null;
    return { value: m, integer };
}

/** Screw translation t_n = sum_{k=0}^{n-1} R^k tau (reduced coordinates). */
function screwTranslation(Rfrac, tau, n) {
    let t = [0, 0, 0];
    let v = tau.slice();
    for (let k = 0; k < n; k++) {
        t = [t[0] + v[0], t[1] + v[1], t[2] + v[2]];
        v = mat3Vec(Rfrac, v);
    }
    return t;
}

/**
 * Split the band path into straight segments for symmetry analysis:
 * a new segment starts at every line break and at every high-symmetry point.
 * Returns [[start, end), ...] with end exclusive.
 */
function symmetrySegments(phonon) {
    let nq = phonon.kpoints.length;
    let cuts = new Set([0, nq]);
    for (let lb of (phonon.line_breaks || [])) { cuts.add(lb[0]); cuts.add(lb[1]); }
    let hs = Array.isArray(phonon.highsym_indices) ? phonon.highsym_indices.slice() : [];
    if (!hs.length && phonon.highsym_qpts && phonon.qindex) {
        for (let dist in phonon.highsym_qpts) {
            let idx = phonon.qindex[dist];
            if (Number.isInteger(idx)) hs.push(idx);
        }
    }
    for (let idx of hs) {
        // a high-symmetry point ends one segment and starts the next
        if (idx > 0 && idx < nq - 1) cuts.add(idx + 1);
    }
    let sorted = [...cuts].filter(x => x >= 0 && x <= nq).sort((a, b) => a - b);
    let segments = [];
    for (let i = 0; i + 1 < sorted.length; i++) {
        let s = sorted[i], e = sorted[i + 1];
        if (e - s >= 2) {
            segments.push([s, e]);
        } else if (e - s === 1 && segments.length) {
            // isolated point (e.g. a duplicated high-symmetry point): attach to previous
            segments[segments.length - 1][1] = e;
        }
    }
    return segments;
}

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
function unpackPhonon(payload) {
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
function computeForTransfer(phonon, compute) {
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

/*
 * Eigenvector-derived phonon properties: angular momentum J, helicity,
 * cycloidicity and pseudo-angular momentum (PAM).
 *
 * All conventions and formulas live in phonon_physics.js and are derived in
 * physics_behind_the_computation.md. This file only organises the loop over
 * the band path.
 */

// Eigenvalue modulus below 1 - LEAKAGE_TOL means the computed D(g) does not
// map the mode space onto itself: the result is reported as undefined.
const LEAKAGE_TOL = 0.05;

class PhononPropertyCalculator {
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

/*
 * Web Worker running PhononPropertyCalculator.computeModes() (eagerly, when a
 * material is loaded) and computeProperties() (on demand) off the main
 * thread. Built as its own bundle (build/phononpropertiesworker.js, see
 * rollup.config.mjs) and driven by computeAndApplyModes() and
 * ensureEigenvectorProperties() in phonon_properties.js; the data layout is in
 * phononpropertiestransfer.js.
 */

self.onmessage = (event) => {
    const { id, type, payload, state } = event.data;
    try {
        const phonon = unpackPhonon(payload);
        if (type === 'properties') {
            const result = new PhononPropertyCalculator(phonon).computeProperties(state);
            self.postMessage({ id, reply: { result } });
        } else {
            const { reply, transfer } = computeForTransfer(phonon, (ph) => new PhononPropertyCalculator(ph).computeModes());
            self.postMessage({ id, reply }, transfer);
        }
    } catch (error) {
        self.postMessage({ id, error: String(error && error.stack || error) });
    }
};
//# sourceMappingURL=phononpropertiesworker.js.map
