import json
import spglib
import numpy as np

def identify_pg(rotations):
    counts = { "E":0, "C2":0, "C3":0, "C4":0, "C6":0, "i":0, "m":0, "S3":0, "S4":0, "S6":0 }
    for R in rotations:
        det = int(np.round(np.linalg.det(R)))
        tr = int(np.round(np.trace(R)))
        if det == 1:
            if tr == 3: counts["E"] += 1
            elif tr == -1: counts["C2"] += 1
            elif tr == 0: counts["C3"] += 1
            elif tr == 1: counts["C4"] += 1
            elif tr == 2: counts["C6"] += 1
        elif det == -1:
            if tr == -3: counts["i"] += 1
            elif tr == 1: counts["m"] += 1
            elif tr == -2: counts["S3"] += 1
            elif tr == -1: counts["S4"] += 1
            elif tr == 0: counts["S6"] += 1
            
    sig = f"{counts['E']},{counts['C2']},{counts['C3']},{counts['C4']},{counts['C6']},{counts['i']},{counts['m']},{counts['S3']},{counts['S4']},{counts['S6']}"
    return counts, sig

# Try to find graphene in localdb
import os
for folder in ["data/localdb", "data/localdb2"]:
    if os.path.exists(folder):
        for f in os.listdir(folder):
            if "graphene" in f.lower() or "c.json" in f.lower() or "C_" in f:
                with open(os.path.join(folder, f)) as jf:
                    data = json.load(jf)
                    lat = data['lattice']
                    pos = data['atom_pos_red']
                    nums = data['atom_numbers']
                    cell = (lat, pos, nums)
                    
                    sg = spglib.get_spacegroup(cell, symprec=1e-3)
                    sym = spglib.get_symmetry(cell, symprec=1e-3)
                    rots = sym['rotations']
                    
                    print(f"File: {f}")
                    print(f"Spacegroup: {sg}")
                    print(f"Number of operations: {len(rots)}")
                    counts, sig = identify_pg(rots)
                    print(f"Counts: {counts}")
                    print(f"Signature: {sig}\n")
