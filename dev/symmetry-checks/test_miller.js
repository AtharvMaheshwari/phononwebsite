const fs = require('fs');

let data = JSON.parse(fs.readFileSync('data/localdb/graphene/data.json'));
let phonon = { lat: data.lattice };

function matrix_transpose(m) {
    return [[m[0][0], m[1][0], m[2][0]], [m[0][1], m[1][1], m[2][1]], [m[0][2], m[1][2], m[2][2]]];
}
function matrix_inverse(M) {
    let det = M[0][0]*(M[1][1]*M[2][2]-M[2][1]*M[1][2]) - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0]) + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]);
    if (Math.abs(det) < 1e-6) return null;
    let inv = [
        [(M[1][1]*M[2][2]-M[2][1]*M[1][2])/det, (M[0][2]*M[2][1]-M[0][1]*M[2][2])/det, (M[0][1]*M[1][2]-M[0][2]*M[1][1])/det],
        [(M[1][2]*M[2][0]-M[1][0]*M[2][2])/det, (M[0][0]*M[2][2]-M[0][2]*M[2][0])/det, (M[1][0]*M[0][2]-M[0][0]*M[1][2])/det],
        [(M[1][0]*M[2][1]-M[2][0]*M[1][1])/det, (M[2][0]*M[0][1]-M[0][0]*M[2][1])/det, (M[0][0]*M[1][1]-M[1][0]*M[0][1])/det]
    ];
    return inv;
}

let A = matrix_transpose(phonon.lat);
let A_inv = matrix_inverse(A);

function formatAxis(ax) {
    let u = A_inv[0][0]*ax.x + A_inv[0][1]*ax.y + A_inv[0][2]*ax.z;
    let v = A_inv[1][0]*ax.x + A_inv[1][1]*ax.y + A_inv[1][2]*ax.z;
    let w = A_inv[2][0]*ax.x + A_inv[2][1]*ax.y + A_inv[2][2]*ax.z;
    
    let maxVal = Math.max(Math.abs(u), Math.abs(v), Math.abs(w));
    if (maxVal > 1e-6) {
        u /= maxVal;
        v /= maxVal;
        w /= maxVal;
    }
    
    let bestMult = 1;
    for (let m = 1; m <= 12; m++) {
        let diff = Math.abs(u*m - Math.round(u*m)) + Math.abs(v*m - Math.round(v*m)) + Math.abs(w*m - Math.round(w*m));
        if (diff < 1e-4) {
            bestMult = m;
            break;
        }
    }
    
    let iu = Math.round(u * bestMult);
    let iv = Math.round(v * bestMult);
    let iw = Math.round(w * bestMult);
    
    if (iu < 0 || (iu === 0 && iv < 0) || (iu === 0 && iv === 0 && iw < 0)) {
        iu = -iu; iv = -iv; iw = -iw;
    }
    
    return `[${iu} ${iv} ${iw}]`;
}

// Generate the 3 C2 axes for Graphene
// In fractional, they are [1 0 0], [0 1 0], [1 1 0]
// Wait, no. The C2 axes are along the diagonals and the edges.
let test_axes = [
    {x: 1, y: 0, z: 0},
    {x: 0, y: 1, z: 0},
    {x: 0, y: 0, z: 1}
];
for (let ax of test_axes) {
    console.log(`Cartesian ${ax.x}, ${ax.y}, ${ax.z} -> Miller ${formatAxis(ax)}`);
}

