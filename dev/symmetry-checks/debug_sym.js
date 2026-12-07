// mock DOM for highcharts
global.window = {
    addEventListener: () => {}
};
global.document = {
    createElement: () => ({
        style: {},
        getContext: () => ({}),
        appendChild: () => {}
    }),
    head: { appendChild: () => {} }
};

const fs = require('fs');
const spglibFactory = require('./build/spglib.js');

async function test() {
    let spglib = await spglibFactory();
    
    let data = JSON.parse(fs.readFileSync('data/localdb/graphene/data.json'));
    let lat = data.lattice;
    let pos = data.atom_pos_red;
    let types = data.atom_numbers;
    let num_atom = pos.length;
    let symprec = 1e-4;
    
    let lat_ptr = spglib._malloc(9 * 8);
    let pos_ptr = spglib._malloc(3 * num_atom * 8);
    let typ_ptr = spglib._malloc(num_atom * 4);
    let rot_ptr = spglib._malloc(192 * 9 * 4);
    let trans_ptr = spglib._malloc(192 * 3 * 8);
    
    let flat_lat = new Float64Array(9);
    for (let i=0; i<3; i++) {
        for (let j=0; j<3; j++) { flat_lat[i*3 + j] = lat[i][j]; }
    }
    
    let flat_pos = new Float64Array(num_atom * 3);
    for (let i=0; i<num_atom; i++) {
        for (let j=0; j<3; j++) { flat_pos[i*3 + j] = pos[i][j]; }
    }
    
    let flat_types = new Int32Array(num_atom);
    for (let i=0; i<num_atom; i++) { flat_types[i] = types[i]; }
    
    spglib.HEAPF64.set(flat_lat, lat_ptr / 8);
    spglib.HEAPF64.set(flat_pos, pos_ptr / 8);
    spglib.HEAP32.set(flat_types, typ_ptr / 4);
    
    let num_sym = spglib.ccall(
        'get_symmetry', 'number',
        ['number', 'number', 'number', 'number', 'number', 'number', 'number'],
        [lat_ptr, pos_ptr, typ_ptr, num_atom, symprec, rot_ptr, trans_ptr]
    );
    console.log("Num ops found by JS spglib:", num_sym);
    
    let rotations = [];
    let rot_out = new Int32Array(spglib.HEAP32.buffer, rot_ptr, num_sym * 9);
    for (let i=0; i<num_sym; i++) {
        let R = [
            [rot_out[i*9 + 0], rot_out[i*9 + 1], rot_out[i*9 + 2]],
            [rot_out[i*9 + 3], rot_out[i*9 + 4], rot_out[i*9 + 5]],
            [rot_out[i*9 + 6], rot_out[i*9 + 7], rot_out[i*9 + 8]]
        ];
        rotations.push(R);
    }
    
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
            "1,7,2,0,2,1,7,2,0,2": "D6h",
            "1,3,0,0,0,1,3,0,0,0": "D2h",
            "1,3,2,0,0,0,4,2,0,0": "D3h"
        };
        return groups[sig] || `C1 (sig: ${sig})`;
    }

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
        return [[M[0][0], M[1][0], M[2][0]], [M[0][1], M[1][1], M[2][1]], [M[0][2], M[1][2], M[2][2]]];
    }
    
    let q_list = [ [0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [0.33333, 0.33333, 0.0] ];
    for (let q of q_list) {
        let lg_rot = [];
        for (let R of rotations) {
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
}
test();
