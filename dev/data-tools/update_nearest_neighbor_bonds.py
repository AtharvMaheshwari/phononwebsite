import json
import glob
import numpy as np
from itertools import product

for path in glob.glob("data/jsonfiles_event_LudgerWirtz/*.json"):
    if path.endswith("models.json"): continue
    if "hexagonal.json" in path: continue # User already changed it, let's keep it

    with open(path, "r") as f:
        data = json.load(f)
    
    if "lattice" not in data or "atom_pos_car" not in data:
        continue
        
    lattice = np.array(data["lattice"])
    pos_car = np.array(data["atom_pos_car"])
    
    types = data.get("atom_types", [])
    numbers = data.get("atom_numbers", [])
    if not numbers:
        elements = {'H': 1, 'C': 6, 'O': 8}
        numbers = [elements.get(t, 6) for t in types]
    
    # We want to find the nearest neighbor distance for each pair of atomic numbers
    unique_nums = list(set(numbers))
    
    bond_rules = []
    
    for num_a in unique_nums:
        for num_b in unique_nums:
            if num_a > num_b: continue # only need (a, b) once
            
            # Find all atoms of type A and B
            idx_a = [i for i, n in enumerate(numbers) if n == num_a]
            idx_b = [i for i, n in enumerate(numbers) if n == num_b]
            
            min_dist = 1e9
            
            # Compute distances considering periodic boundaries
            # We search a 3x3x3 grid around the central cell
            shifts = list(product([-1, 0, 1], repeat=3))
            
            for i in idx_a:
                for j in idx_b:
                    p1 = pos_car[i]
                    p2_base = pos_car[j]
                    
                    for shift in shifts:
                        if i == j and shift == (0,0,0): continue
                        p2 = p2_base + shift[0]*lattice[0] + shift[1]*lattice[1] + shift[2]*lattice[2]
                        d = np.linalg.norm(p1 - p2)
                        if d < min_dist and d > 1e-4:
                            min_dist = d
                            
            if min_dist < 1e8:
                bond_rules.append({
                    "atomA": num_a,
                    "atomB": num_b,
                    "cutoff": min_dist * 1.05 # Add 5% tolerance
                })
                
    data["bond_rules"] = bond_rules
    
    with open(path, "w") as f:
        json.dump(data, f)
    print(f"Updated bonds for {path}")
