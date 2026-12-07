import json, spglib, numpy as np

def get_little_group_ops(cell, q, symprec=1e-5):
    symmetry = spglib.get_symmetry(cell, symprec=symprec)
    rotations = symmetry['rotations']
    q = np.array(q, dtype=float)
    lg_rotations = []
    
    for R in rotations:
        R_inv = np.linalg.inv(R)
        R_q = R_inv.T
        q_rot = np.dot(R_q, q)
        diff = q_rot - q
        if np.all(np.isclose(diff, np.round(diff), atol=symprec)):
            lg_rotations.append(R)
    return lg_rotations

with open('data/localdb/graphene/data.json') as jf:
    data = json.load(jf)
    cell = (data['lattice'], data['atom_pos_red'], data['atom_numbers'])
    
    q_list = [ [0,0,0], [0.5,0,0], [1/3, 1/3, 0] ]
    for q in q_list:
        rots = get_little_group_ops(cell, q)
        print(f"q={q}")
        print("num ops:", len(rots))
        symbol, pg_number, transformation = spglib.get_pointgroup(np.array(rots, dtype=int))
        print("spglib symbol:", symbol)
        print()
