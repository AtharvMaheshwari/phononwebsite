"""
Reference implementation of the pseudo-angular momentum (PAM) calculation.

The website computes PAM in the browser (src/phonon_physics.js and
src/phonon_properties.js). This module re-implements the same physics with
plain dense numpy linear algebra, independently of the JavaScript, so that
the tests can cross-check the two. It is not used to write the JSON files.

Conventions (derived in physics_behind_the_computation.md):

* lattice vectors are the rows of ``lat``; reduced reciprocal coordinates
  carry no 2*pi, so q_cart . r_cart = 2*pi q_red . r_red;
* displacement of atom k in cell L for a mode (q, nu):
  u = Re[ e_k / sqrt(m_k) * exp(i (q.L + c q.r_k - w t)) ], with c = 1 if the
  eigenvectors include the atomic-position phase (phonopy convention) and
  c = 0 otherwise (Quantum ESPRESSO convention);
* g = {R|tau} acts actively: (g u)(R r + tau) = R u(r);
* PAM m of a mode under an n-fold rotation or screw g with axis along q:
  D(g) e = exp(-2 pi i q.t_n / n) exp(-2 pi i m / n) e, t_n = sum_k R^k tau.
"""

import numpy as np

PAM_SIGN = -1
DEGENERACY_TOL_CM1 = 0.05
DEGENERACY_TOL_LOOSE_CM1 = 1.0


def rotate_reduced_q(R, q):
    """Action of the direct-space rotation R (reduced coordinates) on a reduced q."""
    return np.linalg.inv(np.asarray(R, float)).T @ np.asarray(q, float)


def cartesian_rotation(R, lat):
    A = np.asarray(lat, float).T
    return A @ np.asarray(R, float) @ np.linalg.inv(A)


def symmetry_operator(lat, pos, numbers, R, tau, q, atom_phase):
    """
    Dense 3N x 3N matrix D(g) acting on mass-weighted eigenvectors at q.
    Returns None if R q != q + G.
    """
    lat = np.asarray(lat, float)
    pos = np.asarray(pos, float)
    R = np.asarray(R, float)
    tau = np.asarray(tau, float)
    q = np.asarray(q, float)
    q_rot = rotate_reduced_q(R, q)
    G = np.round(q_rot - q)
    if np.abs(q_rot - q - G).max() > 1e-4:
        return None
    q_plus_G = q + G
    Rc = cartesian_rotation(R, lat)
    n = len(pos)
    D = np.zeros((3 * n, 3 * n), dtype=complex)
    for i in range(n):
        rp = R @ pos[i] + tau
        best, best_dist, best_T = None, np.inf, None
        for j in range(n):
            if numbers[j] != numbers[i]:
                continue
            d = rp - pos[j]
            T = np.round(d)
            dist = np.linalg.norm((d - T) @ lat)
            if dist < best_dist:
                best, best_dist, best_T = j, dist, T
        if best is None or best_dist > 1e-2:
            return None
        if atom_phase:
            phase = np.exp(2j * np.pi * (G @ pos[best] - q_plus_G @ tau))
        else:
            phase = np.exp(-2j * np.pi * (q_plus_G @ best_T))
        D[3 * best:3 * best + 3, 3 * i:3 * i + 3] = phase * Rc
    return D


def to_eigenvectors(vectors, masses, displacement):
    """
    vectors: (nbands, natoms, 3) complex. Returns normalized mass-weighted
    eigenvectors as (nbands, 3*natoms).
    """
    v = np.asarray(vectors, dtype=complex)
    if displacement:
        v = v * np.sqrt(np.asarray(masses, float))[None, :, None]
    v = v.reshape(v.shape[0], -1)
    return v / np.linalg.norm(v, axis=1)[:, None]


def angular_momentum(e):
    """J (units of hbar) of a normalized eigenvector e of shape (3*natoms,)."""
    e = np.asarray(e).reshape(-1, 3)
    x, y, z = e[:, 0], e[:, 1], e[:, 2]
    return np.array([
        2 * np.imag(np.conj(y) * z).sum(),
        2 * np.imag(np.conj(z) * x).sum(),
        2 * np.imag(np.conj(x) * y).sum(),
    ])


def screw_translation(R, tau, n):
    t = np.zeros(3)
    v = np.asarray(tau, float)
    for _ in range(n):
        t = t + v
        v = np.asarray(R, float) @ v
    return t


def pam_from_eigenvalue(lam, q, t_n, n):
    """Raw PAM value in [0, n) from the eigenvalue lambda of D(g)."""
    lam = lam * np.exp(2j * np.pi * np.dot(q, t_n) / n)
    m = PAM_SIGN * n * np.angle(lam) / (2 * np.pi)
    m = m % n
    if n - m < 1e-6:
        m = 0.0
    return m


def degenerate_manifolds(freqs, tol):
    order = np.argsort(freqs)
    groups, current = [], []
    for idx in order:
        if current and abs(freqs[idx] - freqs[current[-1]]) > tol:
            groups.append(sorted(current))
            current = []
        current.append(idx)
    if current:
        groups.append(sorted(current))
    return groups


def symmetry_adapted_eigenvalues(E, freqs, D, tol=DEGENERACY_TOL_CM1):
    """
    Diagonalize D inside every degenerate manifold of the eigenvectors E
    (nbands, 3N). Returns (eigenvalues per band, adapted vectors, max leakage),
    where leakage = 1 - |lambda| measures how far D is from mapping each
    manifold onto itself.
    """
    nb = E.shape[0]
    lams = np.zeros(nb, dtype=complex)
    adapted = E.copy()
    leakage = 0.0
    for group in degenerate_manifolds(freqs, tol):
        B = E[group].T                      # 3N x m
        B, _ = np.linalg.qr(B)
        M = B.conj().T @ D @ B              # m x m, unitary if the manifold is invariant
        w, V = np.linalg.eig(M)
        V, _ = np.linalg.qr(V)
        vecs = (B @ V).T
        for k, band in enumerate(group):
            lam = vecs[k].conj() @ D @ vecs[k]
            lams[band] = lam
            adapted[band] = vecs[k]
            leakage = max(leakage, 1 - abs(lam))
    return lams, adapted, leakage


def pam_at_qpoint(lat, pos, numbers, masses, vectors, freqs, q, R, tau, n,
                  atom_phase, displacement):
    """
    PAM of every band at one q-point for the rotation/screw {R|tau} of order n.
    Tries the tight degeneracy tolerance first, then the loose one.
    Returns (pam values, angular momenta of the adapted modes, leakage).
    """
    D = symmetry_operator(lat, pos, numbers, R, tau, q, atom_phase)
    if D is None:
        raise ValueError("operation is not in the little group of q")
    E = to_eigenvectors(vectors, masses, displacement)
    for tol in (DEGENERACY_TOL_CM1, DEGENERACY_TOL_LOOSE_CM1):
        lams, adapted, leakage = symmetry_adapted_eigenvalues(E, np.asarray(freqs), D, tol)
        if leakage < 0.05:
            break
    t_n = screw_translation(R, tau, n)
    pam = np.array([pam_from_eigenvalue(l, q, t_n, n) for l in lams])
    J = np.array([angular_momentum(e) for e in adapted])
    return pam, J, leakage
