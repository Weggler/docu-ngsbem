"""Metal sheets on the surface of a homogeneous dielectric body, in the formulation of the dissertation of
A. Herschlein (https://d-nb.info/1005487006/34): the composite system of PMCHWT equations on the dielectric part and electric field integral equations on
both sides of the metal part of the surface. Used by metal_on_dielectric_sphere.ipynb.

Conventions as in antenna_common.py / dielectric_common.py (exp(-i omega t), outward normal n, J = n x H,
magnetic unknown m = M / eta0, RT_0 = HDivSurface(order=0) on the closed surface S of the body, Im(eps_r) > 0 for losses).
S = S_D (dielectric-air interface) + S_M (zero-thickness PEC sheets on the surface). Every RT_0 dof belongs to an
edge of the closed surface mesh and is classified by the two faces it joins:
    Dm : both faces dielectric          D  = Dm + rim edges (one dielectric and one metal face)
    Mi : both faces metal
Unknowns:
    J_ext = n x H_a on S (exterior side),  J_int = n x H_i on S (interior side),  m = M / eta0,  M = -n x E.
    On S_D tangential H is continuous: J_ext = J_int = J_D (shared dofs D); on S_M they are independent (dofs Mi,
    one set each). The rim dofs are shared, so the sheet current J_ext - J_int has no
    flux across a metal rim (charge conservation) while J_ext and J_int stay div-conforming on the closed surface.
    M = 0 on S_M (tangential E vanishes on both sides) -> m only on the dofs Dm (zero flux across rims).
Fields (dielectric_common): exterior E_a = E_inc + E(J_ext, M; k0, eta0), interior E_i = E(-J_int, -M; k1, eta1),
E = eta T J - K M, H = K J + T M / eta. Galerkin rows (dense blocks of the full-surface operators T, K; T, K the
principal-value operators of dielectric_common), plane-wave excitation:
    E continuity on S_D, tested with D:   T0 J_ext + T1 J_int / s - (K0 + K1) m = -<E_inc, v> / eta0
    exterior EFIE on S_M, Mi:             T0 J_ext - K0 m                    = -<E_inc, v> / eta0
    interior EFIE on S_M, Mi:             T1 J_int / s - K1 m                = 0
    H continuity on S_D, tested with Dm:  K0 J_ext + K1 J_int + (T0 + s T1) m = -<eta0 H_inc, v> / eta0
with s = sqrt(eps_r). The jump terms (1/2) n x M of K cancel in the S_D rows and vanish in the S_M rows (M = 0).
Far field of the exterior currents: dielectric_common.far_field_jm(J_ext, m).
The bookkeeping uses one unknown per edge and is therefore restricted to the lowest order space.
"""

from time import perf_counter

import ngsolve as ngs
import numpy as np
import scipy.linalg

from antenna_common import BONUS_INTORDER
from dielectric_common import layer_operators, pmchwt_load


def classify_dofs(fes, metal):
    """Index arrays (dict D, Mi, Dm, rim) of the RT_0 dofs of fes (closed surface, every edge shared by two faces);
    metal: names of the metal faces."""
    mesh = fes.mesh
    names = mesh.GetBoundaries()
    is_metal = np.array([names[i] in metal for i in range(len(names))])
    count = np.zeros(fes.ndof, dtype=int)
    metal_count = np.zeros(fes.ndof, dtype=int)
    for el in mesh.Elements(ngs.BND):
        for dof in fes.GetDofNrs(el):
            count[dof] += 1
            metal_count[dof] += int(is_metal[el.index])
    if np.any(count != 2):
        raise ValueError("classify_dofs needs a closed manifold surface (every edge in exactly two elements)")
    idx = {"Mi": np.flatnonzero(metal_count == 2), "Dm": np.flatnonzero(metal_count == 0),
           "rim": np.flatnonzero(metal_count == 1)}
    idx["D"] = np.flatnonzero(metal_count < 2)
    return idx


def composite_matrix(ops0, ops1, eps_r, idx):
    """Dense block matrix of the composite system (module docstring) for the unknowns [J_D (D), J_ext (Mi),
    J_int (Mi), m (Dm)] from the full-surface operators ops0 = (T0, K0) (free space) and ops1 = (T1, K1)."""
    (T0, K0), (T1, K1) = ops0, ops1
    s = np.sqrt(complex(eps_r))
    D, Mi, Dm = idx["D"], idx["Mi"], idx["Dm"]
    nD, nM, nm = len(D), len(Mi), len(Dm)
    cols = np.cumsum([0, nD, nM, nM, nm])
    A = np.zeros((cols[-1], cols[-1]), dtype=complex)
    b = lambda i, j: (slice(cols[i], cols[i + 1]), slice(cols[j], cols[j + 1]))
    ix = np.ix_
    # E continuity on S_D
    A[b(0, 0)] = T0[ix(D, D)] + T1[ix(D, D)] / s
    A[b(0, 1)] = T0[ix(D, Mi)]
    A[b(0, 2)] = T1[ix(D, Mi)] / s
    A[b(0, 3)] = -(K0[ix(D, Dm)] + K1[ix(D, Dm)])
    # exterior EFIE on S_M
    A[b(1, 0)] = T0[ix(Mi, D)]
    A[b(1, 1)] = T0[ix(Mi, Mi)]
    A[b(1, 3)] = -K0[ix(Mi, Dm)]
    # interior EFIE on S_M
    A[b(2, 0)] = T1[ix(Mi, D)] / s
    A[b(2, 2)] = T1[ix(Mi, Mi)] / s
    A[b(2, 3)] = -K1[ix(Mi, Dm)]
    # H continuity on S_D
    A[b(3, 0)] = K0[ix(Dm, D)] + K1[ix(Dm, D)]
    A[b(3, 1)] = K0[ix(Dm, Mi)]
    A[b(3, 2)] = K1[ix(Dm, Mi)]
    A[b(3, 3)] = T0[ix(Dm, Dm)] + s * T1[ix(Dm, Dm)]
    return A


def plane_wave_source(k_hat, e_vec):
    """Source description for solve_composite: plane wave E_inc = e_vec exp(i k0 k_hat.r) (antenna_common.plane_wave)."""
    return {"kind": "plane_wave", "k_hat": np.asarray(k_hat, float), "e_vec": np.asarray(e_vec, complex)}


def composite_rhs(fes, kappa0, source, idx, ops0, ops1, eps_r):
    """Right-hand side of the composite system (module docstring) for a plane wave (plane_wave_source) or for any other
    source: a dict with the entry "rhs", a function (fes, kappa0, idx, ops0, ops1, eps_r) -> right-hand side vector in
    the order [D, Mi (exterior), Mi (interior), Dm], and optionally "m", prescribed magnetic dofs added to the solution."""
    D, Mi, Dm = idx["D"], idx["Mi"], idx["Dm"]
    if source["kind"] == "plane_wave":
        n = fes.ndof
        full = pmchwt_load(fes, kappa0, source["k_hat"], source["e_vec"])   # -(1/eta0) [<E_inc, v>; <eta0 H_inc, w>]
        e, h = full[:n], full[n:]
        return np.concatenate([e[D], e[Mi], np.zeros(len(Mi)), h[Dm]])
    return source["rhs"](fes, kappa0, idx, ops0, ops1, eps_r)


def split_solution(fes, idx, x, m_known=None):
    """GridFunctions (J_ext, J_int, m) on the full surface from a solution vector of the composite system
    (m_known: prescribed magnetic dofs of a feed face, added to m)."""
    D, Mi, Dm = idx["D"], idx["Mi"], idx["Dm"]
    nD, nM = len(D), len(Mi)
    j_ext, j_int, m = (ngs.GridFunction(fes) for _ in range(3))
    for gf, part in ((j_ext, x[nD:nD + nM]), (j_int, x[nD + nM:nD + 2 * nM])):
        vec = np.zeros(fes.ndof, dtype=complex)
        vec[D] = x[:nD]
        vec[Mi] = part
        gf.vec.FV().NumPy()[:] = vec
    vec = np.zeros(fes.ndof, dtype=complex) if m_known is None else np.array(m_known, dtype=complex)
    vec[Dm] = x[nD + 2 * nM:]
    m.vec.FV().NumPy()[:] = vec
    return j_ext, j_int, m


def sheet_current(j_ext, j_int):
    """Physical surface current J_ext - J_int on the metal sheets (on S_D it is zero up to rounding)."""
    gf = ngs.GridFunction(j_ext.space)
    gf.vec.data = j_ext.vec - j_int.vec
    return gf


def solve_composite(fes, kappa0, eps_r, metal, sources, ops0=None, bonus_intorder=BONUS_INTORDER, ops1=None):
    """Assemble and solve the composite system for a list of sources (plane_wave_source or dicts as described in composite_rhs).
    Returns (solutions, info): solutions = list of (J_ext, J_int, m) GridFunctions (m = M / eta0, including the
    prescribed M of a feed face); info with idx, timings, sizes, relative residuals and the free-space operators
    (info["ops0"]) for reuse with another eps_r, and the interior ones (info["ops1"]).
    The operators depend on the mesh geometry, kappa0 and eps_r only, not on which faces are metal: pass ops0 and ops1
    of an earlier call to solve another metallisation of the same surface mesh without assembling again."""
    info = {}
    idx = classify_dofs(fes, metal)
    info["idx"] = idx
    start = perf_counter()
    if ops0 is None:
        ops0 = layer_operators(fes, kappa0, bonus_intorder)
    if ops1 is not None:
        pass
    elif complex(eps_r) == 1:
        ops1 = ops0            # interior medium = free space (validation case)
    else:
        ops1 = layer_operators(fes, kappa0 * np.sqrt(complex(eps_r)), bonus_intorder)
    info["t_assemble"] = perf_counter() - start
    A = composite_matrix(ops0, ops1, eps_r, idx)
    info["n_unknowns"] = A.shape[0]
    rhs = np.stack([composite_rhs(fes, kappa0, src, idx, ops0, ops1, eps_r) for src in sources], axis=1)
    start = perf_counter()
    lu = scipy.linalg.lu_factor(A, check_finite=False)
    x = scipy.linalg.lu_solve(lu, rhs, check_finite=False)
    del lu
    info["t_solve"] = perf_counter() - start
    info["relative_residuals"] = list(np.linalg.norm(A @ x - rhs, axis=0) / np.linalg.norm(rhs, axis=0))
    info["ops0"] = ops0
    info["ops1"] = ops1
    return [split_solution(fes, idx, x[:, k], src.get("m")) for k, src in enumerate(sources)], info
