function extractAxisAngle(M) {
    let det = M[0][0]*(M[1][1]*M[2][2]-M[2][1]*M[1][2]) - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0]) + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]);
    let isImproper = det < 0;

    if (isImproper) {
        M = [
            [-M[0][0], -M[0][1], -M[0][2]],
            [-M[1][0], -M[1][1], -M[1][2]],
            [-M[2][0], -M[2][1], -M[2][2]]
        ];
    }

    let tr = M[0][0] + M[1][1] + M[2][2];
    let cosAngle = (tr - 1) / 2.0;
    if (cosAngle > 1.0) cosAngle = 1.0;
    if (cosAngle < -1.0) cosAngle = -1.0;

    let angle = Math.acos(cosAngle);
    let axis;
    if (Math.abs(angle) < 1e-8) {
        axis = {x:0, y:0, z:1};
    } else if (Math.abs(angle - Math.PI) < 1e-8) {
        let Mpi = [
            [M[0][0] + 1, M[0][1], M[0][2]],
            [M[1][0], M[1][1] + 1, M[1][2]],
            [M[2][0], M[2][1], M[2][2] + 1]
        ];
        let best = 0;
        let bestNorm = 0;
        for (let i = 0; i < 3; i++) {
            let n = Mpi[i][0]*Mpi[i][0] + Mpi[i][1]*Mpi[i][1] + Mpi[i][2]*Mpi[i][2];
            if (n > bestNorm) { bestNorm = n; best = i; }
        }
        let v = Mpi[best];
        let vn = Math.sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
        axis = {x: v[0]/vn, y: v[1]/vn, z: v[2]/vn};
    } else {
        let ax = M[2][1] - M[1][2];
        let ay = M[0][2] - M[2][0];
        let az = M[1][0] - M[0][1];
        let an = Math.sqrt(ax*ax + ay*ay + az*az);
        if (an < 1e-12) {
            axis = {x:0, y:0, z:1};
        } else {
            axis = {x: ax/an, y: ay/an, z: az/an};
        }
    }
    return { axis, angle, isImproper };
}

let fs = require('fs');
let data = JSON.parse(fs.readFileSync('data/localdb/graphene/data.json'));
let lat = data.lattice;

function matrix_transpose(m) {
    return [[m[0][0], m[1][0], m[2][0]], [m[0][1], m[1][1], m[2][1]], [m[0][2], m[1][2], m[2][2]]];
}
function matrix_inverse(M) {
    let det = M[0][0]*(M[1][1]*M[2][2]-M[2][1]*M[1][2]) - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0]) + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]);
    if (Math.abs(det) < 1e-6) return null;
    return [
        [(M[1][1]*M[2][2]-M[2][1]*M[1][2])/det, (M[0][2]*M[2][1]-M[0][1]*M[2][2])/det, (M[0][1]*M[1][2]-M[0][2]*M[1][1])/det],
        [(M[1][2]*M[2][0]-M[1][0]*M[2][2])/det, (M[0][0]*M[2][2]-M[0][2]*M[2][0])/det, (M[1][0]*M[0][2]-M[0][0]*M[1][2])/det],
        [(M[1][0]*M[2][1]-M[2][0]*M[1][1])/det, (M[2][0]*M[0][1]-M[0][0]*M[2][1])/det, (M[0][0]*M[1][1]-M[1][0]*M[0][1])/det]
    ];
}
function matrix_multiply(A, B) {
    let result = [[0,0,0], [0,0,0], [0,0,0]];
    for(let i=0; i<3; i++) {
        for(let j=0; j<3; j++) {
            for(let k=0; k<3; k++) {
                result[i][j] += A[i][k] * B[k][j];
            }
        }
    }
    return result;
}

let A = matrix_transpose(lat);
let A_inv = matrix_inverse(A);

let rots = JSON.parse(fs.readFileSync('rots.json'));
for (let R_frac of rots) {
    let R_cart = matrix_multiply(A, matrix_multiply(R_frac, A_inv));
    let { axis, angle, isImproper } = extractAxisAngle(R_cart);
    
    // fractional axis:
    let u = A_inv[0][0]*axis.x + A_inv[0][1]*axis.y + A_inv[0][2]*axis.z;
    let v = A_inv[1][0]*axis.x + A_inv[1][1]*axis.y + A_inv[1][2]*axis.z;
    let w = A_inv[2][0]*axis.x + A_inv[2][1]*axis.y + A_inv[2][2]*axis.z;
    
    let maxVal = Math.max(Math.abs(u), Math.abs(v), Math.abs(w));
    if (maxVal > 1e-6) { u /= maxVal; v /= maxVal; w /= maxVal; }
    
    let bestMult = 1;
    for (let m = 1; m <= 12; m++) {
        let diff = Math.abs(u*m - Math.round(u*m)) + Math.abs(v*m - Math.round(v*m)) + Math.abs(w*m - Math.round(w*m));
        if (diff < 1e-4) { bestMult = m; break; }
    }
    let iu = Math.round(u * bestMult); let iv = Math.round(v * bestMult); let iw = Math.round(w * bestMult);
    if (iu < 0 || (iu === 0 && iv < 0) || (iu === 0 && iv === 0 && iw < 0)) { iu = -iu; iv = -iv; iw = -iw; }
    
    let tr = R_frac[0][0]+R_frac[1][1]+R_frac[2][2];
    let det = R_frac[0][0]*(R_frac[1][1]*R_frac[2][2]-R_frac[2][1]*R_frac[1][2]) - R_frac[0][1]*(R_frac[1][0]*R_frac[2][2]-R_frac[1][2]*R_frac[2][0]) + R_frac[0][2]*(R_frac[1][0]*R_frac[2][1]-R_frac[1][1]*R_frac[2][0]);
    console.log(`tr=${tr} det=${det} -> [${iu} ${iv} ${iw}]`);
}
