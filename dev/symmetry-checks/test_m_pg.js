const fs = require('fs');

function identifyPointGroupSymbol(rotations) {
    let counts = { E:0, C2:0, C3:0, C4:0, C6:0, i:0, m:0, S3:0, S4:0, S6:0 };
    for (let R of rotations) {
        let det = Math.round(R[0][0]*(R[1][1]*R[2][2]-R[2][1]*R[1][2]) - R[0][1]*(R[1][0]*R[2][2]-R[1][2]*R[2][0]) + R[0][2]*(R[1][0]*R[2][1]-R[1][1]*R[2][0]));
        let tr = Math.round(R[0][0] + R[1][1] + R[2][2]);
        
        if (det === 1) {
            if (tr === 3) counts.E++;
            else if (tr === -1) counts.C2++;
            else if (tr === 0) counts.C3++;
            else if (tr === 1) counts.C4++;
            else if (tr === 2) counts.C6++;
        } else if (det === -1) {
            if (tr === -3) counts.i++;
            else if (tr === 1) counts.m++;
            else if (tr === -2) counts.S3++;
            else if (tr === -1) counts.S4++;
            else if (tr === 0) counts.S6++;
        }
    }
    
    const sig = `${counts.E},${counts.C2},${counts.C3},${counts.C4},${counts.C6},${counts.i},${counts.m},${counts.S3},${counts.S4},${counts.S6}`;
    
    const groups = {
        "1,0,0,0,0,0,0,0,0,0": "C1",
        "1,0,0,0,0,1,0,0,0,0": "Ci",
        "1,0,0,0,0,0,1,0,0,0": "Cs",
        "1,1,0,0,0,0,0,0,0,0": "C2",
        "1,0,2,0,0,0,0,0,0,0": "C3",
        "1,1,0,2,0,0,0,0,0,0": "C4",
        "1,1,0,0,0,0,0,0,2,0": "S4",
        "1,1,2,0,2,0,0,0,0,0": "C6",
        "1,0,2,0,0,0,1,2,0,0": "C3h",
        "1,0,2,0,0,1,0,0,0,2": "S6",
        "1,1,0,0,0,1,1,0,0,0": "C2h",
        "1,3,0,0,0,0,0,0,0,0": "D2",
        "1,1,0,0,0,0,2,0,0,0": "C2v",
        "1,1,0,2,0,1,1,0,2,0": "C4h",
        "1,5,0,2,0,0,0,0,0,0": "D4",
        "1,1,0,2,0,0,4,0,0,0": "C4v",
        "1,3,0,0,0,0,2,0,2,0": "D2d",
        "1,3,0,0,0,1,3,0,0,0": "D2h",
        "1,1,2,0,2,1,1,2,0,2": "C6h",
        "1,7,2,0,2,0,0,0,0,0": "D6",
        "1,1,2,0,2,0,6,0,0,0": "C6v",
        "1,3,2,0,0,0,4,2,0,0": "D3h",
        "1,3,2,0,0,1,3,0,0,2": "D3d",
        "1,3,2,0,0,0,0,0,0,0": "D3",
        "1,0,2,0,0,0,3,0,0,0": "C3v",
        "1,3,8,0,0,0,0,0,0,0": "T",
        "1,3,8,0,0,1,3,0,0,8": "Th",
        "1,9,8,6,0,0,0,0,0,0": "O",
        "1,3,8,0,0,0,6,0,6,0": "Td",
        "1,5,0,2,0,1,5,0,2,0": "D4h",
        "1,7,2,0,2,1,7,2,0,2": "D6h",
        "1,9,8,6,0,1,9,0,6,8": "Oh"
    };
    return groups[sig] || "C1";
}

let rots = JSON.parse(fs.readFileSync('rots.json'));
let symprec = 1e-4;

function mat_inv(M) {
    let det = M[0][0]*(M[1][1]*M[2][2]-M[2][1]*M[1][2]) - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0]) + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]);
    if (Math.abs(det) < 1e-6) return null;
    let inv = [
        [(M[1][1]*M[2][2]-M[2][1]*M[1][2])/det, (M[0][2]*M[2][1]-M[0][1]*M[2][2])/det, (M[0][1]*M[1][2]-M[0][2]*M[1][1])/det],
        [(M[1][2]*M[2][0]-M[1][0]*M[2][2])/det, (M[0][0]*M[2][2]-M[0][2]*M[2][0])/det, (M[1][0]*M[0][2]-M[0][0]*M[1][2])/det],
        [(M[1][0]*M[2][1]-M[2][0]*M[1][1])/det, (M[2][0]*M[0][1]-M[0][0]*M[2][1])/det, (M[0][0]*M[1][1]-M[1][0]*M[0][1])/det]
    ];
    return inv;
}
function mat_trans(M) {
    return [
        [M[0][0], M[1][0], M[2][0]],
        [M[0][1], M[1][1], M[2][1]],
        [M[0][2], M[1][2], M[2][2]]
    ];
}

let q_list = [
    [0.0, 0.0, 0.0], // Gamma
    [0.5, 0.0, 0.0], // M
    [0.33333, 0.33333, 0.0] // K
];

for (let q of q_list) {
    let lg_rot = [];
    for (let R of rots) {
        let R_inv = mat_inv(R);
        let R_q = mat_trans(R_inv);
        let q_rot = [
            R_q[0][0]*q[0] + R_q[0][1]*q[1] + R_q[0][2]*q[2],
            R_q[1][0]*q[0] + R_q[1][1]*q[1] + R_q[1][2]*q[2],
            R_q[2][0]*q[0] + R_q[2][1]*q[1] + R_q[2][2]*q[2]
        ];
        let diff = [ q_rot[0]-q[0], q_rot[1]-q[1], q_rot[2]-q[2] ];
        let is_int = (Math.abs(diff[0] - Math.round(diff[0])) < symprec) &&
                     (Math.abs(diff[1] - Math.round(diff[1])) < symprec) &&
                     (Math.abs(diff[2] - Math.round(diff[2])) < symprec);
        if (is_int) lg_rot.push(R);
    }
    console.log("q=", q, "PG=", identifyPointGroupSymbol(lg_rot), "ops=", lg_rot.length);
}
