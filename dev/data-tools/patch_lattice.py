import json
import os
import glob
import numpy as np

folder = "data/jsonfiles_event_LudgerWirtz"
for path in glob.glob(f"{folder}/*.json"):
    if path.endswith("models.json"):
        continue
    with open(path, "r") as f:
        data = json.load(f)
    
    # Scale lattice and cartesian positions by 0.5
    scale = 0.5
    if "lattice" in data:
        data["lattice"] = [[x * scale for x in row] for row in data["lattice"]]
    if "atom_pos_car" in data:
        data["atom_pos_car"] = [[x * scale for x in row] for row in data["atom_pos_car"]]
        
    with open(path, "w") as f:
        json.dump(data, f)
    print(f"Patched {path}")
