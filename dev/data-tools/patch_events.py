import json
import glob

# Mapping of element symbols to atomic numbers for standard fallback
elements = {
    'H': 1, 'C': 6, 'O': 8
}

for path in glob.glob("data/jsonfiles_event_LudgerWirtz/*.json"):
    if path.endswith("models.json"): continue
    
    with open(path, "r") as f:
        data = json.load(f)
    
    # Scale back by 2.0
    scale = 2.0
    if "lattice" in data:
        data["lattice"] = [[x * scale for x in row] for row in data["lattice"]]
    if "atom_pos_car" in data:
        data["atom_pos_car"] = [[x * scale for x in row] for row in data["atom_pos_car"]]
    
    # Figure out the atom numbers present in this material
    types = data.get("atom_types", [])
    numbers = data.get("atom_numbers", [])
    if not numbers:
        numbers = [elements.get(t, 6) for t in types]
    
    # Create bond rules for all pairs with a large cutoff
    unique_nums = list(set(numbers))
    rules = []
    for i in range(len(unique_nums)):
        for j in range(i, len(unique_nums)):
            rules.append({
                "atomA": unique_nums[i],
                "atomB": unique_nums[j],
                "cutoff": 5.0
            })
    
    data["bond_rules"] = rules
    
    with open(path, "w") as f:
        json.dump(data, f)
    
    print(f"Reverted and added bond_rules to {path}")
