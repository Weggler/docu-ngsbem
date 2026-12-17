"""Building blocks for homogeneous penetrable (dielectric, lossy) bodies with NGSolve BEM: PMCHWT surface
integral equations for the equivalent electric and magnetic surface currents.

Conventions (as in antenna_common.py, read that module's docstring first):
  * Time dependence exp(-i omega t), kernel G_k(r) = exp(i k r)/(4 pi r). A lossy medium has Im(eps_r) > 0;
    with exp(+j omega t) the same medium is written eps_r = eps' - j eps'', so 4 - 1j there is 4 + 1j here (as
    mie_reference.py expects).
    mu_r = 1 throughout. Interior medium: k1 = k0 sqrt(eps_r) (principal root, Im >= 0), eta1 = eta0 / sqrt(eps_r).
  * Closed surface; n below is the normal pointing OUT of the body into free space. The PMCHWT matrices, the
    right-hand side and the far field never use the mesh normal, so they do not depend on the orientation of the
    surface elements; only representation_residuals (n x H, n x E of a test field) needs outward mesh normals
    (see outward_normal_check).
  * Equivalent currents on the surface (exterior side, both continuous across it): J = n x H, M = E x n = -n x E.
    Both live in HDivSurface(order=0) (RT_0 on triangles, rooftops on quadrilaterals); the magnetic current is
    stored scaled, m = M / eta0 [A/m].
  * Galerkin operators with RT_0 trial functions u and test functions v. The signs follow from the representation
    formula below and are checked by the Stratton-Chu identities in __main__:
        <T_k u, v> = i (k V1_k - V2_k / k),   V1, V2 = antenna_common.efie_forms (HelmholtzSL),
        <K_k u, v> = int int v(x) . (grad_x G_k(x - y) x u(y)) dS_y dS_x          (ngsolve.bem.MaxwellDL).
    In a homogeneous medium (k, eta) the fields of the surface currents are
        E = eta T_k J - K_k M,   H = K_k J + T_k M / eta,
    T_k J = i k int G J + (i/k) grad int G div' J, K_k X = curl int G X (principal value on the surface).
    Validated in isolation by the Stratton-Chu identities (see __main__): for a field radiating outwards (dipole
    inside the surface) (1/2) E_tan = (eta T J - K M)_tan and (1/2) H_tan = (K J + T M / eta)_tan; for a field
    regular inside (dipole outside) the right-hand sides change sign.
  * PMCHWT: tangential E and H are
    continuous, the exterior field is E_inc + E(J, M; k0, eta0), the interior one E(-J, -M; k1, eta1); the jump
    terms of K cancel:
        [(eta0 T0 + eta1 T1) J - (K0 + K1) M]_tan = -E_inc,tan
        [(K0 + K1) J + (T0 / eta0 + T1 / eta1) M]_tan = -H_inc,tan
    Divided by eta0 and with m = M / eta0 this is the block system solved here (eta1 / eta0 = 1 / sqrt(eps_r)):
        [ T0 + T1 / sqrt(eps_r)    -(K0 + K1)              ] [J]     1  [ <E_inc, v>        ]
        [ K0 + K1                   T0 + sqrt(eps_r) T1    ] [m] = - -- [ <eta0 H_inc, w>   ]
                                                                    eta0
    with eta0 H_inc = k_hat x E_inc for the plane wave E_inc = e_vec exp(i k0 k_hat.r).
  * Far field E_s(r r_hat) = F exp(i k0 r)/r of (J, M) in free space:
        F = i k0 eta0 / (4 pi) [ (I - r_hat r_hat) int J exp(-i k0 r_hat.r') dS' - r_hat x int m exp(-i k0 r_hat.r') dS' ],
    i.e. with F^X = antenna_common.far_field(X) (the "electric" far field of a current X):
        F_theta = F^J_theta + F^m_phi,   F_phi = F^J_phi - F^m_theta.
    RCS sigma_c = 4 pi |F_c|^2 / E0^2 as in antenna_common.rcs.
"""

from math import pi
from time import perf_counter

import ngsolve as ngs
import numpy as np
import scipy.linalg
from netgen.meshing import Element2D, FaceDescriptor, MeshingStep, MeshPoint
from netgen.meshing import Mesh as NetgenMesh
from netgen.meshing import Pnt as MeshPnt
from netgen.occ import OCCGeometry, Pnt, Sphere
from ngsolve.bem import MaxwellDL

from antenna_common import BONUS_INTORDER, _to_dense, efie_forms, eta0, far_field, plane_wave_load


def sphere_mesh(radius, maxh, curve_order=1):
    """Surface mesh of the sphere of the given radius centred at the origin (netgen OCC, outward normals);
    curve_order > 1 curves the triangles (Curve(curve_order)), 1 keeps flat facets."""
    geo = OCCGeometry(Sphere(Pnt(0, 0, 0), radius), dim=3)
    mesh = ngs.Mesh(geo.GenerateMesh(maxh=maxh, perfstepsend=MeshingStep.MESHSURFACE))
    if curve_order > 1:
        mesh.Curve(curve_order)
    return mesh


def cubed_sphere_mesh(radius, n, metal=()):
    """Cubed-sphere surface mesh of 6 n^2 curved quadrilaterals (QUAD8, second order; 216 = 6 * 6^2,
    600 = 6 * 10^2 elements, edge about sqrt(4 pi / N) R).

    metal: cube faces whose elements get the boundary name "metal" instead of "sphere", given as strings out of
    "+x", "-x", "+y", "-y", "+z", "-z" (for metal sheets on the surface of the body, see composite_common).

    The cube [-1, 1]^3 is divided into n x n squares per face; netgen's SecondOrder() adds the mid-edge nodes, and
    every node (corners and mid-edge nodes) is mapped equiangularly: on the face with axis a the two in-face cube
    coordinates xi become tan(pi xi / 4), the face coordinate stays +-1, and the point is scaled to the radius.
    Outward normals (corner order counter-clockwise seen from outside)."""
    ngmesh = NetgenMesh(dim=3)
    face = ngmesh.Add(FaceDescriptor(surfnr=1, domin=1, domout=0, bc=1))
    metal_face = ngmesh.Add(FaceDescriptor(surfnr=2, domin=1, domout=0, bc=2))
    ngmesh.SetBCName(0, "sphere")
    ngmesh.SetBCName(1, "metal")
    xi = np.linspace(-1.0, 1.0, n + 1)
    ids = {}

    def point_id(p):
        key = tuple(np.round(p, 12))
        if key not in ids:
            ids[key] = ngmesh.Add(MeshPoint(MeshPnt(*map(float, p))))
        return ids[key]

    for a in range(3):
        b, c = (a + 1) % 3, (a + 2) % 3
        for side in (1.0, -1.0):
            for i in range(n):
                for j in range(n):
                    corners = []
                    for ii, jj in ((i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)):
                        p = np.zeros(3)
                        p[a], p[b], p[c] = side, xi[ii], xi[jj]
                        corners.append(point_id(p))
                    name = ("+" if side > 0 else "-") + "xyz"[a]
                    ngmesh.Add(Element2D(metal_face if name in metal else face, corners if side > 0 else corners[::-1]))
    ngmesh.SecondOrder()
    for point in ngmesh.Points():
        q = np.array(point.p)
        a = int(np.argmax(np.abs(q)))
        t = np.tan(np.pi / 4 * q)
        t[a] = np.sign(q[a])
        t *= radius / np.linalg.norm(t)
        point[0], point[1], point[2] = float(t[0]), float(t[1]), float(t[2])
    return ngs.Mesh(ngmesh)


def outward_normal_check(mesh):
    """int n . (x - c) dS / int dS with c the centroid of the surface; positive for an outward normal (the
    mean distance of the surface from c for a sphere). Only representation_residuals needs a positive value; the
    PMCHWT system, its right-hand side and the far field do not depend on the element orientation."""
    area = ngs.Integrate(ngs.CF(1.0), mesh, ngs.BND)
    centre = [ngs.Integrate(coord, mesh, ngs.BND) / area for coord in (ngs.x, ngs.y, ngs.z)]
    rel = ngs.CF((ngs.x - centre[0], ngs.y - centre[1], ngs.z - centre[2]))
    return ngs.Integrate(ngs.specialcf.normal(3) * rel, mesh, ngs.BND) / area


def maxwell_dl_matrix(fes, kappa, bonus_intorder=BONUS_INTORDER):
    """Dense Galerkin matrix of <K_kappa u, v> (ngsolve.bem.MaxwellDL, kernel grad_x G x u(y), any complex kappa)."""
    u, v = fes.TnT()
    dS = ngs.ds(bonus_intorder=bonus_intorder)
    with ngs.TaskManager():
        form = MaxwellDL(u.Trace() * dS, kappa, use_fmm=False) * v.Trace() * dS
        form.mat
    return _to_dense(form.mat)


def layer_operators(fes, kappa, bonus_intorder=BONUS_INTORDER):
    """Dense Galerkin matrices (T, K) of the medium with wavenumber kappa (complex for losses) on RT_0:
    T = i (kappa V1 - V2 / kappa) = <T_kappa u, v>, K = <K_kappa u, v> (see the module docstring)."""
    V1, V2 = efie_forms(fes, kappa, use_fmm=False, bonus_intorder=bonus_intorder)
    T = _to_dense(V1.mat)
    T *= 1j * kappa
    T -= (1j / kappa) * _to_dense(V2.mat)
    del V1, V2
    return T, maxwell_dl_matrix(fes, kappa, bonus_intorder)


def pmchwt_matrix(ops0, ops1, eps_r):
    """Scaled PMCHWT block matrix for the unknowns (J, m = M / eta0) from the exterior (free space) operators
    ops0 = (T0, K0) and the interior ones ops1 = (T1, K1) of a body with relative permittivity eps_r (mu_r = 1)."""
    (T0, K0), (T1, K1) = ops0, ops1
    s = np.sqrt(complex(eps_r))
    n = T0.shape[0]
    A = np.empty((2 * n, 2 * n), dtype=complex)
    A[:n, :n] = T0 + T1 / s
    A[:n, n:] = -(K0 + K1)
    A[n:, :n] = K0 + K1
    A[n:, n:] = T0 + s * T1
    return A


def pmchwt_load(fes, kappa0, k_hat, e_vec, eta=eta0):
    """Right-hand side -(1/eta0) [<E_inc, v>; <eta0 H_inc, w>] for the plane wave E_inc = e_vec exp(i k0 k_hat.r)
    (k_hat, e_vec from antenna_common.plane_wave)."""
    h_vec = np.cross(np.asarray(k_hat, dtype=float), np.asarray(e_vec, dtype=complex))     # eta0 H_inc / phase
    e_load = np.asarray(plane_wave_load(fes, kappa0, k_hat, e_vec).FV().NumPy())
    h_load = np.asarray(plane_wave_load(fes, kappa0, k_hat, h_vec).FV().NumPy())
    return -np.concatenate([e_load, h_load]) / eta


def solve_pmchwt(fes, kappa0, eps_r, waves, ops0=None, bonus_intorder=BONUS_INTORDER):
    """Scattering of plane waves by the homogeneous body bounded by the closed surface of fes (RT_0, all dofs free).

    eps_r: relative permittivity (Im >= 0 for losses), mu_r = 1. waves: list of (k_hat, e_vec) pairs (one dense LU
    for all). ops0: the free-space operators layer_operators(fes, kappa0) to reuse them for several materials.
    Returns (currents, info): currents = list of (J, m) GridFunction pairs (m = M / eta0) in the order of waves; info
    with times, ndof and the relative residuals of the dense solve. The returned info["ops0"] can be passed on.
    """
    info = {"ndof": 2 * fes.ndof}
    start = perf_counter()
    if ops0 is None:
        ops0 = layer_operators(fes, kappa0, bonus_intorder)
    kappa1 = kappa0 * np.sqrt(complex(eps_r))
    ops1 = layer_operators(fes, kappa1, bonus_intorder)
    A = pmchwt_matrix(ops0, ops1, eps_r)
    del ops1
    info["t_assemble"] = perf_counter() - start
    rhs = np.stack([pmchwt_load(fes, kappa0, k_hat, e_vec) for k_hat, e_vec in waves], axis=1)
    start = perf_counter()
    lu = scipy.linalg.lu_factor(A, check_finite=False)
    x = scipy.linalg.lu_solve(lu, rhs, check_finite=False)
    del lu
    info["t_solve"] = perf_counter() - start
    info["relative_residuals"] = list(np.linalg.norm(A @ x - rhs, axis=0) / np.linalg.norm(rhs, axis=0))
    info["ops0"] = ops0
    n = fes.ndof
    currents = []
    for col in range(x.shape[1]):
        J, m = ngs.GridFunction(fes), ngs.GridFunction(fes)
        J.vec.FV().NumPy()[:] = x[:n, col]
        m.vec.FV().NumPy()[:] = x[n:, col]
        currents.append((J, m))
    return currents, info


def far_field_jm(J, m, kappa0, theta, phi):
    """Far-field components (F_theta, F_phi) [V] of the electric current J and the scaled magnetic current
    m = M / eta0 radiating in free space (module docstring); arrays of shape broadcast(theta, phi)."""
    fj_theta, fj_phi = far_field(J, kappa0, theta, phi)
    fm_theta, fm_phi = far_field(m, kappa0, theta, phi)
    return fj_theta + fm_phi, fj_phi - fm_theta


def rcs_jm(J, m, kappa0, theta, phi, E0=1.0):
    """Bistatic RCS components (sigma_theta, sigma_phi) [m^2] = 4 pi |F_c|^2 / E0^2 of the currents (J, m)."""
    f_theta, f_phi = far_field_jm(J, m, kappa0, theta, phi)
    return 4 * pi * np.abs(f_theta) ** 2 / E0**2, 4 * pi * np.abs(f_phi) ** 2 / E0**2


def dipole_fields(kappa, eta, position, moment):
    """(E, H) CoefficientFunctions of a Hertzian electric dipole with current moment `moment` [A m] at `position`
    in a homogeneous medium (kappa, eta), exp(-i omega t):
        H = grad G x p,   E = i eta kappa G [(1 + i/kr - 1/(kr)^2) p + (-1 - 3i/kr + 3/(kr)^2) (r_hat.p) r_hat]."""
    d = ngs.CF((ngs.x - position[0], ngs.y - position[1], ngs.z - position[2]))
    r = ngs.sqrt(d * d)
    r_hat = d / r
    G = ngs.exp(1j * kappa * r) / (4 * pi * r)
    p = ngs.CF(tuple(complex(c) for c in moment))
    H = (ngs.CF(1j * kappa) - 1 / r) * G * ngs.Cross(r_hat, p)
    kr = kappa * r
    c1 = ngs.CF(1.0) + ngs.CF(1j) / kr - 1 / kr**2
    c2 = ngs.CF(-1.0) - ngs.CF(3j) / kr + 3 / kr**2
    E = (1j * eta * kappa) * G * (c1 * p + c2 * (r_hat * p) * r_hat)
    return E, H


def representation_residuals(fes, kappa, eta, ops, position, moment, inside):
    """Relative residuals of the tested Stratton-Chu identities for the field of a dipole (dipole_fields):
        s (1/2) <E, v> = eta <T J, v> - <K M, v>,   s (1/2) <H, w> = <K J, w> + <T M, w> / eta,
    s = +1 for a dipole inside the surface (inside=True), -1 outside; J = n x H, M = -n x E are L2-projected onto
    fes. Returns dict with the residuals and, for comparison, the residuals with the sign of K flipped."""
    T, K = ops
    E, H = dipole_fields(kappa, eta, position, moment)
    n = ngs.specialcf.normal(3)
    u, v = fes.TnT()
    dS = ngs.ds(bonus_intorder=4)
    with ngs.TaskManager():
        mass = ngs.BilinearForm(u.Trace() * v.Trace() * ngs.ds).Assemble()
    minv = mass.mat.Inverse(inverse="sparsecholesky")

    def tested(cf):
        with ngs.TaskManager():
            return np.array(ngs.LinearForm(cf * v.Trace() * dS).Assemble().vec.FV().NumPy())

    def projected(cf):
        gf = ngs.GridFunction(fes)
        rhs = gf.vec.CreateVector()
        rhs.FV().NumPy()[:] = tested(cf)
        gf.vec.data = minv * rhs
        return np.array(gf.vec.FV().NumPy())

    J, M = projected(ngs.Cross(n, H)), projected(-ngs.Cross(n, E))
    s = 1.0 if inside else -1.0
    e_t, h_t = s * 0.5 * tested(E), s * 0.5 * tested(H)
    rel = lambda r, ref: float(np.linalg.norm(r) / np.linalg.norm(ref))
    return {"E": rel(eta * T @ J - K @ M - e_t, e_t), "H": rel(K @ J + T @ M / eta - h_t, h_t),
            "E_K_flipped": rel(eta * T @ J + K @ M - e_t, e_t), "H_K_flipped": rel(-K @ J + T @ M / eta - h_t, h_t)}


if __name__ == "__main__":
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    import mie_reference
    from antenna_common import db, plane_wave, rcs, solve_efie, wavenumber

    radius, frequency = 1.0, 100e6           # as in dielectric_sphere.ipynb
    kappa0 = wavenumber(frequency)
    theta_i, phi_i = np.radians(60.0), np.radians(60.0)
    waves = [plane_wave(theta_i, phi_i, "theta"), plane_wave(theta_i, phi_i, "phi")]
    alpha = np.radians(np.linspace(0.0, 180.0, 91))
    cut_theta = np.concatenate([np.full_like(alpha, pi / 2), alpha])     # Theta = 90 deg cut, then Phi = 0 cut
    cut_phi = np.concatenate([alpha, np.zeros_like(alpha)])
    failures = []

    def report(name, ok, text):
        print(f"{'ok  ' if ok else 'FAIL'} {name}: {text}")
        if not ok:
            failures.append(name)

    def rcs_db(currents, solver):
        """dBsm of all four RCS (vv, hv, hh, vh) on both cuts, stacked."""
        out = []
        for current, comps in zip(currents, ((0, 1), (1, 0))):     # incident theta: vv, hv; incident phi: hh, vh
            sigma = solver(current)
            out += [db(sigma[c]) for c in comps]
        return np.array(out)

    def mie_db(eps_r):
        out = []
        for (k_hat, e_vec), comps in zip(waves, ((0, 1), (1, 0))):
            sigma = mie_reference.rcs(kappa0, radius, k_hat, e_vec, cut_theta, cut_phi, eps_r)
            out += [db(sigma[c]) for c in comps]
        return np.array(out)

    def deviation(computed, reference, floor):
        sel = reference > floor
        return float(np.max(np.abs(computed - reference)[sel]))

    # 1) operators in isolation: Stratton-Chu identities for dipole fields, real and complex (lossy) wavenumber,
    #    refinement h = 0.4 -> 0.2 must reduce the residual; flipping the sign of K must give an O(1) residual
    for maxh in (0.4, 0.2):
        mesh = sphere_mesh(radius, maxh, curve_order=2)
        fes = ngs.HDivSurface(mesh, order=0, complex=True)
        if maxh == 0.4:
            normal = outward_normal_check(mesh)
            report("outward normal", normal > 0.9, f"mean n.(x - c) = {normal:.4f}")
        for eps_r in (1.0, 4 + 1j):
            kappa = kappa0 * np.sqrt(complex(eps_r))
            eta = eta0 / np.sqrt(complex(eps_r))
            ops = layer_operators(fes, kappa)
            for inside, position in ((True, (0.1, 0.2, -0.15)), (False, (1.8, -0.6, 1.1))):
                res = representation_residuals(fes, kappa, eta, ops, position, (0.3, -0.5, 0.8), inside)
                ok = max(res["E"], res["H"]) < (0.2 if maxh == 0.4 else 0.1) and min(
                    res["E_K_flipped"], res["H_K_flipped"]) > 0.5
                report(f"Stratton-Chu, maxh {maxh}, {fes.ndof} RT_0 dofs, kappa = {kappa:.3f}, dipole "
                       f"{'inside' if inside else 'outside'}", ok,
                       f"rel. residual E {res['E']:.2e}, H {res['H']:.2e} (K sign flipped: "
                       f"{res['E_K_flipped']:.2f}, {res['H_K_flipped']:.2f})")
            del ops

    # 2) PMCHWT vs Mie, coarse curved mesh, the two materials of dielectric_sphere.ipynb. For eps_r = 1.1
    #    only where Mie > -40 dBsm: on this mesh the numerical floor of 3) is about -50 dBsm, and the steep flanks of
    #    the nulls near -40 dBsm deviate by up to about 2 dB
    mesh = sphere_mesh(radius, 0.37, curve_order=2)
    fes = ngs.HDivSurface(mesh, order=0, complex=True)
    print(f"coarse curved mesh: {mesh.GetNE(ngs.BND)} triangles, {fes.ndof} RT_0 dofs per current")
    ops0 = None
    for eps_r, floor, tol in ((4 + 1j, -30.0, 0.5), (1.1, -40.0, 2.0)):
        currents, info = solve_pmchwt(fes, kappa0, eps_r, waves, ops0=ops0)
        ops0 = info["ops0"]
        computed = rcs_db(currents, lambda c: rcs_jm(*c, kappa0, cut_theta, cut_phi))
        dev = deviation(computed, mie_db(eps_r), floor)
        report(f"PMCHWT vs Mie, eps_r = {eps_r}", dev < tol,
               f"max |dB| = {dev:.3f} where Mie > {floor:.0f} dBsm (tol {tol}), residual "
               f"{max(info['relative_residuals']):.1e}, assembly {info['t_assemble']:.1f} s")

    # 3) eps_r -> 1: no scattering. With eps_r = 1 exactly the currents are the incident traces, whose radiated
    #    fields cancel; the discrete cancellation error (a numerical floor) must stay well below the eps_r = 1.1
    #    levels (30 dB under the Mie maximum)
    currents, info = solve_pmchwt(fes, kappa0, 1.0, waves, ops0=ops0)
    peak = float(np.max(rcs_db(currents, lambda c: rcs_jm(*c, kappa0, cut_theta, cut_phi))))
    j_level = float(np.max(db(rcs(currents[0][0], kappa0, cut_theta, cut_phi)[0])))
    mie_peak = float(np.max(mie_db(1.1)))
    report("eps_r = 1 gives vanishing scattering", peak < mie_peak - 30.0,
           f"max RCS {peak:.1f} dBsm (radiation of J alone {j_level:.1f} dBsm, Mie maximum for eps_r = 1.1: "
           f"{mie_peak:.1f} dBsm)")

    # 4) strongly absorbing sphere -> PEC: the PMCHWT result must follow Mie(eps_r) and approach the PEC EFIE
    #    result on the same mesh as |eps_r| grows (surface impedance eta0 / sqrt(eps_r) -> 0)
    efie_currents, _ = solve_efie(fes, kappa0, [plane_wave_load(fes, kappa0, *w) for w in waves])
    pec = rcs_db(efie_currents, lambda c: rcs(c, kappa0, cut_theta, cut_phi))
    pec_mie = mie_db(None)
    distances = []
    for eps_r in (1 + 10j, 1 + 100j, 1 + 1e4j):
        currents, info = solve_pmchwt(fes, kappa0, eps_r, waves, ops0=ops0)
        computed = rcs_db(currents, lambda c: rcs_jm(*c, kappa0, cut_theta, cut_phi))
        distances.append(deviation(computed, pec, -10.0))
        d_mie = deviation(computed, mie_db(eps_r), -10.0)
        d_mie_pec = deviation(mie_db(eps_r), pec_mie, -10.0)
        report(f"lossy sphere eps_r = {eps_r}: PMCHWT vs Mie(eps_r)", d_mie < 0.5,
               f"max |dB| (RCS > -10 dBsm) {d_mie:.2f}; distance to the PEC EFIE {distances[-1]:.2f}, "
               f"Mie(eps_r) vs Mie(PEC) {d_mie_pec:.2f}")
    report("high-loss sphere approaches the PEC result", distances[-1] < 1.0 and np.all(np.diff(distances) < 0),
           "max |dB| to the PEC EFIE for eps_r = 1 + 10j, 1 + 100j, 1 + 1e4j: "
           + ", ".join(f"{d:.2f}" for d in distances))

    # 5) cubed sphere (216 curved quadrilaterals): area, orientation, PMCHWT vs Mie for both materials, eps_r = 1.
    #    Largest deviations on the flanks of minima: lossy vv at Theta = 90 / Phi = 52 deg (0.65 dB at -28 dBsm, the vv
    #    minima come out deeper), lossless hv at Phi = 72 deg (1.5 dB at -48 dBsm)
    mesh = cubed_sphere_mesh(radius, 6)
    fes = ngs.HDivSurface(mesh, order=0, complex=True)
    area_err = ngs.Integrate(ngs.CF(1.0), mesh, ngs.BND) / (4 * pi * radius**2) - 1
    normal = outward_normal_check(mesh)
    report("cubed sphere n = 6: area and orientation", mesh.GetNE(ngs.BND) == 216 and abs(area_err) < 1e-3
           and normal > 0.9, f"{mesh.GetNE(ngs.BND)} quads, {fes.ndof} RT_0 dofs per current, area / (4 pi R^2) - 1 = "
           f"{area_err:.1e}, mean n.(x - c) = {normal:.4f}")
    ops0 = None
    for eps_r, floor, tol in ((4 + 1j, -30.0, 1.0), (1.1, -50.0, 2.0), (1.0, None, None)):
        currents, info = solve_pmchwt(fes, kappa0, eps_r, waves, ops0=ops0)
        ops0 = info["ops0"]
        computed = rcs_db(currents, lambda c: rcs_jm(*c, kappa0, cut_theta, cut_phi))
        if floor is None:
            peak = float(np.max(computed))
            report("cubed sphere n = 6, eps_r = 1: numerical floor", peak < -55.0, f"max RCS {peak:.1f} dBsm")
        else:
            dev = deviation(computed, mie_db(eps_r), floor)
            report(f"cubed sphere n = 6, PMCHWT vs Mie, eps_r = {eps_r}", dev < tol,
                   f"max |dB| = {dev:.3f} where Mie > {floor:.0f} dBsm (tol {tol})")

    if failures:
        raise SystemExit(f"{len(failures)} check(s) failed: {failures}")
    print("all dielectric_common checks passed")
