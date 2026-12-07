import json
import numpy as np
import sys
import os
import gzip
import urllib.request
sys.path.insert(0, 'python/')

def convert_mp_to_phonon(mp_id, folder_name):
    # download
    url = f"https://materialsproject-parsed.s3.amazonaws.com/ph-bandstructures/dfpt/{mp_id}.json.gz"
    req = urllib.request.Request(url)
    with urllib.request.urlopen(req) as response:
        with gzip.GzipFile(fileobj=response) as uncompressed:
            data = json.loads(uncompressed.read().decode('utf-8'))
    
    structure = data["structure"]
    lattice = np.array(structure["lattice"]["matrix"])
    sites = structure["sites"]
    
    natoms = len(sites)
    atom_types = [site["species"][0]["element"] for site in sites]
    from phononweb.units import atomic_numbers
    atom_numbers_list = [atomic_numbers[at] for at in atom_types]
    
    atom_pos_red = np.array([site["abc"] for site in sites])
    atom_pos_car = np.array([site["xyz"] for site in sites])
    
    qpoints = data["qpoints"]
    labels_dict = data.get("labels_dict", {})
    
    frequencies = np.array(data["frequencies"]) * 33.35641
    frequencies = frequencies.T
    eigenvalues = frequencies.tolist()
    
    raw_eiv = data["eigendisplacements"]
    nph = len(raw_eiv)
    nq = len(raw_eiv[0])
    
    vectors = np.zeros((nq, nph, natoms, 3, 2), dtype=float)
    for b in range(nph):
        for q in range(nq):
            for a in range(natoms):
                for d in range(3):
                    c = complex(raw_eiv[b][q][a][d])
                    vectors[q, b, a, d, 0] = c.real
                    vectors[q, b, a, d, 1] = c.imag
                    
    from phononweb.phonon import Phonon
    p = Phonon()
    p.cell = lattice
    p.qpoints = np.array(qpoints)
    p.nqpoints = nq
    p.get_distances_qpts()
    
    # Simple assignment of highsym_qpts based on labels_dict and exact qpoint match
    highsym_qpts = []
    for i, q in enumerate(qpoints):
        # find if q matches any value in labels_dict
        matched_label = ""
        for label, q_val in labels_dict.items():
            if np.allclose(q, q_val, atol=1e-5):
                matched_label = label
                break
        
        # In materials project, band path is continuous, but labels might repeat.
        # We just need to mark high symmetry points.
        if matched_label:
            # phononwebsite format: [distance_index, label_string]
            # Actually, looking at PhononJson.js line 751:
            # data["highsym_qpts"][i][0] is the index of the q-point
            # data["highsym_qpts"][i][1] is the label
            highsym_qpts.append([i, matched_label])
            
    # Add start and end points manually if not matched?
    # Usually MP files have them at start and end of segments
    if not any(item[0] == 0 for item in highsym_qpts):
        highsym_qpts.insert(0, [0, ""])
    if not any(item[0] == nq - 1 for item in highsym_qpts):
        highsym_qpts.append([nq - 1, ""])
    
    out_data = {
        "name": data.get("name", "Unknown"),
        "natoms": natoms,
        "lattice": lattice.tolist(),
        "atom_pos_red": atom_pos_red.tolist(),
        "atom_pos_car": atom_pos_car.tolist(),
        "atom_types": atom_types,
        "atom_numbers": atom_numbers_list,
        "atomic_numbers": list(set(atom_numbers_list)),
        "qpoints": qpoints,
        "distances": p.distances,
        "highsym_qpts": highsym_qpts,
        "eigenvalues": eigenvalues,
        "vectors": vectors.tolist()
    }
    
    os.makedirs(f"data/localdb2/{folder_name}", exist_ok=True)
    out_path = f"data/localdb2/{folder_name}/data.json"
    with open(out_path, "w") as f:
        json.dump(out_data, f)
    print(f"Converted {mp_id} to {out_path}")

if __name__ == "__main__":
    convert_mp_to_phonon("mp-149", "silicon")
    convert_mp_to_phonon("mp-66", "diamond")
    convert_mp_to_phonon("mp-2534", "gaas")
