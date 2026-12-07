"""
Known-answer tests for the reference physics implementation (phononweb.pam,
phononweb.chirality). The same numbers are asserted for the browser code in
test/physics.test.mjs, so the two independent implementations are checked
against each other.
"""

import gzip
import json
import os

import numpy as np
import pytest

from phononweb.pam import (
    angular_momentum, pam_at_qpoint, pam_from_eigenvalue, symmetry_operator,
    to_eigenvectors, cartesian_rotation,
)
from phononweb.chirality import chiral_properties

spglib = pytest.importorskip("spglib")

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))


def load(path):
    full = os.path.join(ROOT, path)
    opener = gzip.open if full.endswith(".gz") else open
    with opener(full, "rt") as f:
        return json.load(f)


def vectors_at(data, iq):
    v = np.array(data["vectors"][iq], dtype=float)       # (nb, natoms, 3, 2)
    return v[..., 0] + 1j * v[..., 1]


def proper_rotation_about(lat, rotations, translations, axis_cart, order):
    """First operation of the given order whose axis is parallel to axis_cart."""
    axis_cart = np.asarray(axis_cart, float) / np.linalg.norm(axis_cart)
    for R, t in zip(rotations, translations):
        if round(np.linalg.det(R)) != 1:
            continue
        Rc = cartesian_rotation(R, lat)
        angle = np.arccos(np.clip((np.trace(Rc) - 1) / 2, -1, 1))
        if angle < 1e-3 or abs(2 * np.pi / order - angle) > 1e-3:
            continue
        axis = np.array([Rc[2, 1] - Rc[1, 2], Rc[0, 2] - Rc[2, 0], Rc[1, 0] - Rc[0, 1]])
        if abs(abs(axis @ axis_cart) / np.linalg.norm(axis) - 1) < 1e-3 and (axis @ axis_cart) > 0:
            return np.array(R), np.array(t)
    raise AssertionError("rotation not found")


def test_single_atom_circular_motion():
    # e = (x + i y)/sqrt(2): counter-clockwise about +z for exp(-i w t)
    e = np.array([1, 1j, 0]) / np.sqrt(2)
    assert np.allclose(angular_momentum(e), [0, 0, 1])
    assert np.allclose(angular_momentum(np.conj(e)), [0, 0, -1])
    # a C4 rotation multiplies it by exp(-i pi/2): PAM m = +1 (same sign as J_z)
    lat = np.eye(3)
    R = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    D = symmetry_operator(lat, [[0, 0, 0]], [1], R, [0, 0, 0], [0, 0, 0], False)
    lam = np.conj(e) @ D @ e
    assert np.isclose(lam, np.exp(-1j * np.pi / 2))
    assert np.isclose(pam_from_eigenvalue(lam, [0, 0, 0], [0, 0, 0], 4), 1)


def test_helicity_uses_cartesian_q():
    # hexagonal cell: reduced q = (1/2, 0, 0) is NOT along Cartesian x
    lat = np.array([[1, 0, 0], [-0.5, np.sqrt(3) / 2, 0], [0, 0, 5]])
    e = np.array([1, 1j, 0]) / np.sqrt(2)          # J along +z
    J, hel, cyc = chiral_properties(e, [0.5, 0, 0], lat)
    assert np.isclose(hel, 0)
    q_hat = np.array([0.5, 0, 0]) @ np.linalg.inv(lat).T
    q_hat /= np.linalg.norm(q_hat)
    assert np.allclose(cyc, np.cross(q_hat, J))
    assert not np.allclose(q_hat, [1, 0, 0])       # the old code assumed this


@pytest.fixture(scope="module")
def graphene():
    data = load("data/localdb/graphene/data.json")
    lat = np.array(data["lattice"], float)
    pos = np.array(data["atom_pos_red"], float)
    numbers = data["atom_numbers"]
    sym = spglib.get_symmetry((lat, pos, numbers), symprec=1e-4)
    rotations, translations = sym["rotations"], sym["translations"]
    return data, lat, pos, numbers, rotations, translations


def test_graphene_pam_at_K(graphene):
    data, lat, pos, numbers, rots, trans = graphene
    iq = 30
    q = np.array(data["qpoints"][iq])
    assert np.allclose(q, [1 / 3, 1 / 3, 0], atol=1e-6)
    R, t = proper_rotation_about(lat, rots, trans, [0, 0, 1], 3)
    pam, J, leakage = pam_at_qpoint(lat, pos, numbers, [12.011] * 2, vectors_at(data, iq),
                                    data["eigenvalues"][iq], q, R, t, 3,
                                    atom_phase=False, displacement=False)
    assert leakage < 1e-6
    assert np.allclose(pam, np.round(pam), atol=1e-3)   # K is stored with ~1e-6 precision
    assert sorted(np.round(pam).astype(int) % 3) == [0, 0, 1, 1, 2, 2]
    # the in-plane degenerate pair at 1236.7 cm^-1 is circular: J_z = -1 for m = 1, +1 for m = 2
    pair = [b for b, f in enumerate(data["eigenvalues"][iq]) if abs(f - 1236.7) < 1]
    got = {int(round(pam[b])) % 3: round(J[b][2], 6) for b in pair}
    assert got == {1: -1.0, 2: 1.0}


def test_graphene_pam_at_gamma(graphene):
    data, lat, pos, numbers, rots, trans = graphene
    R, t = proper_rotation_about(lat, rots, trans, [0, 0, 1], 6)
    pam, J, leakage = pam_at_qpoint(lat, pos, numbers, [12.011] * 2, vectors_at(data, 0),
                                    data["eigenvalues"][0], [0, 0, 0], R, t, 6,
                                    atom_phase=False, displacement=False)
    assert leakage < 1e-6
    assert sorted(np.round(pam).astype(int) % 6) == [0, 1, 2, 3, 4, 5]
    # acoustic in-plane pair: m = +1 <-> J_z = +1 and m = 5 = -1 <-> J_z = -1
    for b in range(3):
        m = int(round(pam[b])) % 6
        if m in (1, 5):
            assert np.isclose(J[b][2], 1 if m == 1 else -1)


def test_phonopy_data_use_atomic_phase_convention():
    # phonondb data store phonopy eigenvectors, which include exp(i q.r):
    # only that convention makes the symmetry operator map modes onto themselves
    from phononweb.runtime_dynamical_matrix import build_dynamical_matrix_from_payload
    data = load("data/phonondb2017/mp-149.json.gz")
    iq = 10
    # this file stores force constants; diagonalize the dynamical matrix here
    dm = np.asarray(build_dynamical_matrix_from_payload(data["dynamical_matrix"], data["qpoints"][iq]))
    w2, vecs = np.linalg.eigh(dm)
    natoms = data["natoms"]
    vectors = vecs.T.reshape(3 * natoms, natoms, 3)
    freqs = np.sign(w2) * np.sqrt(np.abs(w2))
    freqs = 500 * freqs / np.abs(freqs).max()      # scale only matters for the degeneracy tolerance
    lat = np.array(data["lattice"], float)
    pos = np.array(data["atom_pos_red"], float)
    numbers = data["atom_numbers"]
    sym = spglib.get_symmetry((lat, pos, numbers), symprec=1e-4)
    rots, trans = sym["rotations"], sym["translations"]
    q = np.array(data["qpoints"][iq])
    qc = q @ np.linalg.inv(lat).T
    R, t = proper_rotation_about(lat, rots, trans, qc, 4)
    leak = {}
    for c in (True, False):
        _, _, leak[c] = pam_at_qpoint(lat, pos, numbers, data["masses"], vectors,
                                      freqs, q, R, t, 4,
                                      atom_phase=c, displacement=False)
    assert leak[True] < 1e-6 < leak[False]
