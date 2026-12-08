/*
 * Pure helpers for naming crystallographic point operations (no THREE.js, so
 * they can be unit-tested in Node). Used by SymmetryVisualizer.
 *
 * Conventions
 *   Rotations  C_n^±: rotation by ±2π/n about the printed axis; + is
 *              counter-clockwise when looking down the axis towards the origin.
 *   Rotoreflections S_n^± = σ_h · C_n^± (Schoenflies convention, as in ITA
 *              tables of point-group operations and Bilbao): first rotate by
 *              ±2π/n about the printed axis, then reflect through the plane
 *              perpendicular to it. S_1 = σ and S_2 = i are named σ and i.
 *              In Hermann-Mauguin terms S_6^± = (−3)^∓, S_4^± = (−4)^∓ and
 *              S_3^± = (−6)^∓ (−n = i · C_n).
 */
import * as mat from './mat.js';

/**
 * Axis and angle of the proper part of a Cartesian 3×3 orthogonal matrix.
 * For an improper matrix (det = −1) the proper part is −R.
 * Returns { axis: [x, y, z] (unit), angle: radians in [0, π], isImproper }
 * with −R (or R) = rotation by +angle about +axis.
 */
export function axisAngleOf(R_cart) {
    let isImproper = mat.matrix_determinant(R_cart) < 0;
    let M = isImproper ? mat.matrix_scale(R_cart, -1) : R_cart;

    let cosAngle = (M[0][0] + M[1][1] + M[2][2] - 1.0) / 2.0;
    cosAngle = Math.max(-1, Math.min(1, cosAngle));
    let angle = Math.acos(cosAngle);

    let axis;
    if (Math.abs(angle) < 1e-8) {
        // identity: no rotation, arbitrary axis
        axis = [0, 0, 1];
        angle = 0;
    } else if (Math.abs(angle - Math.PI) < 1e-8) {
        // 180°: the axis is any non-zero row of M + 1 (rank 1)
        let Mpi = [
            [M[0][0] + 1, M[0][1], M[0][2]],
            [M[1][0], M[1][1] + 1, M[1][2]],
            [M[2][0], M[2][1], M[2][2] + 1]
        ];
        let best = 0, bestNorm = 0;
        for (let i = 0; i < 3; i++) {
            let n = Mpi[i][0] * Mpi[i][0] + Mpi[i][1] * Mpi[i][1] + Mpi[i][2] * Mpi[i][2];
            if (n > bestNorm) { bestNorm = n; best = i; }
        }
        let v = Mpi[best];
        let vn = Math.hypot(v[0], v[1], v[2]);
        axis = [v[0] / vn, v[1] / vn, v[2] / vn];
    } else {
        // general case: axis from the antisymmetric part
        let ax = M[2][1] - M[1][2];
        let ay = M[0][2] - M[2][0];
        let az = M[1][0] - M[0][1];
        let an = Math.hypot(ax, ay, az);
        axis = an < 1e-12 ? [0, 0, 1] : [ax / an, ay / an, az / an];
    }
    return { axis, angle, isImproper };
}

/**
 * Schoenflies decomposition of a rotoreflection.
 * Given the axis a and angle θ of −R (from axisAngleOf), R = −C(a, θ)
 * = σ_h · C(a, θ − π) = σ_h · C(−a, π − θ). Returns the second form, whose
 * rotation angle π − θ = 2π/n is positive:
 *   { axis: −a, angle: π − θ }   so that   R = σ_h(axis) · C(axis, angle).
 * Only meaningful for S_3, S_4, S_6 (θ = 60°, 90°, 120°).
 */
export function rotoreflectionPart(axis, angle) {
    return { axis: [-axis[0], -axis[1], -axis[2]], angle: Math.PI - angle };
}

/** x as a short fraction ('1/2', '-1/3', '0'), or a decimal. */
export function formatFraction(x) {
    if (Math.abs(x) < 1e-6) return '0';
    for (let d = 1; d <= 12; d++) {
        let nmr = Math.round(x * d);
        if (Math.abs(x * d - nmr) < 1e-4) return d === 1 ? `${nmr}` : `${nmr}/${d}`;
    }
    return x.toFixed(3);
}

/**
 * Print a Cartesian axis direction as lattice indices [u v w] (or four-index
 * [U V T W] for hexagonal lattices), with the sign standardised so that the
 * first non-zero index is positive. `lat` holds the lattice vectors as rows;
 * without it the Cartesian direction is printed as is.
 * Returns { text, flipped }: flipped is true if the printed axis is −ax.
 */
export function formatAxis(ax, lat) {
    let flipped = false;
    if (lat) {
        let A = mat.matrix_transpose(lat);
        let A_inv = mat.matrix_inverse(A);
        if (A_inv) {
            let u = A_inv[0][0] * ax[0] + A_inv[0][1] * ax[1] + A_inv[0][2] * ax[2];
            let v = A_inv[1][0] * ax[0] + A_inv[1][1] * ax[1] + A_inv[1][2] * ax[2];
            let w = A_inv[2][0] * ax[0] + A_inv[2][1] * ax[1] + A_inv[2][2] * ax[2];
            let u_orig = u, v_orig = v, w_orig = w;

            let maxVal = Math.max(Math.abs(u), Math.abs(v), Math.abs(w));
            if (maxVal > 1e-6) { u /= maxVal; v /= maxVal; w /= maxVal; }

            let bestMult = 1;
            for (let m = 1; m <= 12; m++) {
                let diff = Math.abs(u * m - Math.round(u * m)) + Math.abs(v * m - Math.round(v * m)) + Math.abs(w * m - Math.round(w * m));
                if (diff < 1e-4) { bestMult = m; break; }
            }
            let iu = Math.round(u * bestMult);
            let iv = Math.round(v * bestMult);
            let iw = Math.round(w * bestMult);

            // Hexagonal: a = b, gamma = 120° or 60°, and c perpendicular to a
            // and b (without the last condition an fcc primitive cell would qualify)
            let a = Math.hypot(...lat[0]);
            let b = Math.hypot(...lat[1]);
            let dot = lat[0][0] * lat[1][0] + lat[0][1] * lat[1][1] + lat[0][2] * lat[1][2];
            let gamma = Math.acos(dot / (a * b)) * 180 / Math.PI;
            let c3 = lat[2];
            let cPerp = Math.abs(lat[0][0] * c3[0] + lat[0][1] * c3[1] + lat[0][2] * c3[2]) < 1e-3 * a * Math.hypot(...c3) &&
                        Math.abs(lat[1][0] * c3[0] + lat[1][1] * c3[1] + lat[1][2] * c3[2]) < 1e-3 * b * Math.hypot(...c3);
            let isHex = cPerp && Math.abs(a - b) < 1e-3 && (Math.abs(gamma - 120) < 1e-3 || Math.abs(gamma - 60) < 1e-3);

            if (isHex) {
                let U = (2 * u_orig - v_orig) / 3;
                let V = (2 * v_orig - u_orig) / 3;
                let T = -(U + V);
                let W = w_orig;
                let maxValHex = Math.max(Math.abs(U), Math.abs(V), Math.abs(T), Math.abs(W));
                if (maxValHex > 1e-6) { U /= maxValHex; V /= maxValHex; T /= maxValHex; W /= maxValHex; }
                let bestMultHex = 1;
                for (let m = 1; m <= 12; m++) {
                    let diff = Math.abs(U * m - Math.round(U * m)) + Math.abs(V * m - Math.round(V * m)) + Math.abs(T * m - Math.round(T * m)) + Math.abs(W * m - Math.round(W * m));
                    if (diff < 1e-4) { bestMultHex = m; break; }
                }
                let iU = Math.round(U * bestMultHex);
                let iV = Math.round(V * bestMultHex);
                let iT = Math.round(T * bestMultHex);
                let iW = Math.round(W * bestMultHex);
                if (iU < 0 || (iU === 0 && iV < 0) || (iU === 0 && iV === 0 && iT < 0) || (iU === 0 && iV === 0 && iT === 0 && iW < 0)) {
                    iU = -iU; iV = -iV; iT = -iT; iW = -iW;
                    flipped = true;
                }
                return { text: `[${iU} ${iV} ${iT} ${iW}]`, flipped };
            }

            // standardise the sign: first non-zero index positive
            if (iu < 0 || (iu === 0 && iv < 0) || (iu === 0 && iv === 0 && iw < 0)) {
                iu = -iu; iv = -iv; iw = -iw;
                flipped = true;
            }
            return { text: `[${iu} ${iv} ${iw}]`, flipped };
        }
    }
    // fallback: Cartesian direction, printed as is
    let [x, y, z] = ax.map(c => (Math.abs(c) < 1e-4 ? 0 : c));
    return { text: `[${x.toFixed(2)}, ${y.toFixed(2)}, ${z.toFixed(2)}]`, flipped };
}

/**
 * Human-readable label of the operation {R | t}.
 *   R_frac  integer rotation matrix in lattice coordinates
 *   t_frac  intrinsic (screw/glide) translation, fractional
 *   axis    Cartesian [x, y, z]: the rotation axis, the mirror normal, or for
 *           S_n the axis of the decomposition R = σ_h · C(axis, +2π/n)
 *           (see rotoreflectionPart)
 *   lat     lattice vectors as rows (for printing the axis), or null
 * The ⁺/⁻ sense and the angle refer to the printed (sign-standardised) axis.
 */
export function classifyOperationLabel(R_frac, t_frac, axis, lat) {
    let detR = Math.round(
        R_frac[0][0] * (R_frac[1][1] * R_frac[2][2] - R_frac[2][1] * R_frac[1][2]) -
        R_frac[0][1] * (R_frac[1][0] * R_frac[2][2] - R_frac[1][2] * R_frac[2][0]) +
        R_frac[0][2] * (R_frac[1][0] * R_frac[2][1] - R_frac[1][1] * R_frac[2][0])
    );
    let tr = Math.round(R_frac[0][0] + R_frac[1][1] + R_frac[2][2]);

    // Only the intrinsic (origin-independent) translation is shown: a screw
    // part for rotations, a glide part for mirrors.
    let hasTranslation = t_frac.some(x => Math.abs(x) > 1e-6);
    let tVec = `(${t_frac.map(formatFraction).join(', ')})`;
    let tLabel = hasTranslation ? (detR === 1 ? ' screw ' : ' glide ') + tVec : '';

    let printed = axis ? formatAxis(axis, lat) : null;
    let axLabel = printed ? ` ∥ ${printed.text}` : '';
    let perpLabel = printed ? ` ⟂ ${printed.text}` : '';
    let flipped = printed ? printed.flipped : false;
    // rotation sense (counter-clockwise = +) about the axis as printed
    let sense = flipped ? '⁻' : '⁺';
    let deg = (d) => `${flipped ? -d : d}°`;

    if (detR === 1) {
        if (tr === 3)  return hasTranslation ? 'Translation ' + tVec : 'E (Identity)';
        if (tr === -1) return 'C₂ (180°)' + axLabel + tLabel;
        if (tr === 0)  return `C₃${sense} (${deg(120)})` + axLabel + tLabel;
        if (tr === 1)  return `C₄${sense} (${deg(90)})` + axLabel + tLabel;
        if (tr === 2)  return `C₆${sense} (${deg(60)})` + axLabel + tLabel;
    } else if (detR === -1) {
        if (tr === -3) return 'i (Inversion)';
        if (tr === 1)  return 'σ (Mirror)' + perpLabel + tLabel;
        // S_n = σ_h · C_n: the angle is that of the rotation part
        if (tr === -2) return `S₃${sense} (${deg(120)})` + axLabel;
        if (tr === -1) return `S₄${sense} (${deg(90)})` + axLabel;
        if (tr === 0)  return `S₆${sense} (${deg(60)})` + axLabel;
    }
    return 'Unknown operation';
}

/** True for the rotoreflections S_3, S_4, S_6 (det = −1, not i or σ). */
export function isRotoreflection(R_frac) {
    let detR = Math.round(mat.matrix_determinant(R_frac));
    let tr = Math.round(R_frac[0][0] + R_frac[1][1] + R_frac[2][2]);
    return detR === -1 && tr >= -2 && tr <= 0;
}
