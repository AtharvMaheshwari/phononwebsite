const fs = require('fs');
const jsyaml = require('js-yaml');

// Minimal mock for PhononYaml
class PhononYaml {
    constructor() {}
    static getYaml(tags, object, noerror=false) {
        let ntags = tags.length;
        for (let i = 0; i < ntags; i++) {
            let tag = tags[i];
            if (tag in object) return object[tag];
        }
        if (noerror) return;
        throw new Error(tags + " not found in the file.");
    }
    
    // Just mock getFromYaml minimal
    getFromYaml(phononyaml) {
        let check_high_sym_qpoint = function(phonon_qpoint, highsym_qpts) {
            let label = phonon_qpoint['label'];
            let dist  = phonon_qpoint['distance'];
            if (label) { highsym_qpts[dist] = label; }
            else       { highsym_qpts[dist] = '';    }
        }
        
        let phonon = PhononYaml.getYaml(['phonon'], phononyaml);
        this.highsym_qpts = {};
        this.qindex = {};
        this.kpoints = [];
        this.distances = [];
        
        for (let i=0; i<phonon.length; i++) {
            let q = phonon[i];
            let dist = q['distance'];
            this.qindex[dist] = this.kpoints.length;
            this.kpoints.push(q['q-position']);
            this.distances.push(dist);
            check_high_sym_qpoint(q, this.highsym_qpts);
        }
        
        console.log("kpoints length:", this.kpoints.length);
        console.log("highsym_qpts keys:", Object.keys(this.highsym_qpts));
    }
}

let string = fs.readFileSync('data/localdb/graphene/band.yaml', 'utf8');
let py = new PhononYaml();
let obj = jsyaml.load(string);
py.getFromYaml(obj);
console.log(py.highsym_qpts);

