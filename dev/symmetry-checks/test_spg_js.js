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
        for (let j=0; j<3; j++) {
            flat_lat[i*3 + j] = lat[i][j];
        }
    }
    
    let flat_pos = new Float64Array(num_atom * 3);
    for (let i=0; i<num_atom; i++) {
        for (let j=0; j<3; j++) {
            flat_pos[i*3 + j] = pos[i][j];
        }
    }
    
    let flat_types = new Int32Array(num_atom);
    for (let i=0; i<num_atom; i++) {
        flat_types[i] = types[i];
    }
    
    spglib.HEAPF64.set(flat_lat, lat_ptr / 8);
    spglib.HEAPF64.set(flat_pos, pos_ptr / 8);
    spglib.HEAP32.set(flat_types, typ_ptr / 4);
    
    let num_sym = spglib.ccall(
        'get_symmetry',
        'number',
        ['number', 'number', 'number', 'number', 'number', 'number', 'number'],
        [lat_ptr, pos_ptr, typ_ptr, num_atom, symprec, rot_ptr, trans_ptr]
    );
    
    console.log("Num ops found by JS spglib:", num_sym);
}

test();
