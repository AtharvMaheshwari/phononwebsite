"""
Reference implementation of the phonon angular momentum, helicity and
cycloidicity computed in the browser (src/phonon_properties.js).
Used by the tests only; see pam.py for the conventions.
"""

import numpy as np

from phononweb.pam import angular_momentum, to_eigenvectors  # noqa: F401


def reciprocal_lattice(lat):
    """Rows b_i with b_i . a_j = delta_ij (no 2*pi)."""
    return np.linalg.inv(np.asarray(lat, float)).T


def q_direction(q_red, lat):
    """Cartesian unit vector along q (zero vector at Gamma)."""
    qc = np.asarray(q_red, float) @ reciprocal_lattice(lat)
    norm = np.linalg.norm(qc)
    return qc / norm if norm > 1e-8 else np.zeros(3)


def chiral_properties(e, q_red, lat):
    """
    For one normalized mass-weighted eigenvector e (3*natoms,):
    returns J, helicity J.q_hat and cycloidicity q_hat x J.
    """
    J = angular_momentum(e)
    u = q_direction(q_red, lat)
    return J, float(J @ u), np.cross(u, J)
