import json, numpy as np
from phononweb.pam import build_representation_matrices, get_little_group_operations
with open('data/localdb2/al4li4o8/data.json', 'r') as f: data = json.load(f)
p = type('obj', (object,), {'cell': data['lattice'], 'pos': data['atom_pos_red'], 'atom_numbers': data['atom_numbers'], 'qpoints': data['qpoints'], 'highsym_qpts': data['highsym_qpts']})
sym_cell = (np.array(p.cell), np.array(p.pos), np.array(p.atom_numbers))
q_mid = (np.array(p.qpoints[84]) + np.array(p.qpoints[104])) / 2.0
lg_ops = get_little_group_operations(sym_cell, q_mid)

# Find C2
rot = None
for r, t in zip(lg_ops['rotations'], lg_ops['translations']):
    if np.abs(np.trace(r) + 1.0) < 1e-3: # C2 trace is -1
        rot = r
        tau = t
        break

eigs_84 = np.array(data['vectors'][84])
eigs_84 = eigs_84[:, :, 0] + 1j * eigs_84[:, :, 1]
basis_84 = eigs_84[[12, 13]]
D_84 = build_representation_matrices(p.cell, p.qpoints[84], rot, tau)
M_84 = np.dot(basis_84.conj(), np.dot(D_84, basis_84.T))
print("k=84 D evals:", np.linalg.eigvals(M_84))

eigs_85 = np.array(data['vectors'][85])
eigs_85 = eigs_85[:, :, 0] + 1j * eigs_85[:, :, 1]
basis_85 = eigs_85[[12, 13]]
D_85 = build_representation_matrices(p.cell, p.qpoints[85], rot, tau)
M_85 = np.dot(basis_85.conj(), np.dot(D_85, basis_85.T))
print("k=85 D evals:", np.linalg.eigvals(M_85))
