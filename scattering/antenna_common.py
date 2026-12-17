"""Shared helpers of the scattering notebooks: EFIE for perfectly conducting surfaces with NGSolve BEM, excitation by
a plane wave or a voltage gap, far field and radar cross section. The test cases of the notebooks are taken from the
dissertation of A. Herschlein (https://d-nb.info/1005487006/34).

Conventions:
  * SI units throughout; angles in radians unless a name ends in _deg.
  * Time convention: NGSolve's HelmholtzSL kernel is exp(+i kappa r)/(4 pi r), i.e. time dependence
    exp(-i omega t). Everything in this module (currents, far fields, impedances) is in that convention.
  * Spherical angles: theta from +z, phi from +x towards +y.
  * Plane-wave incidence: (theta, phi) is the direction the wave ARRIVES FROM. The propagation direction is
    k_hat = -r_hat(theta, phi). 'theta' / 'phi' polarisation means E_inc = E0 * theta_hat(theta, phi) /
    E0 * phi_hat(theta, phi).
  * EFIE (PEC, closed or open surface, RT_0 = HDivSurface(order=0)): with A = kappa*V1 - (1/kappa)*V2,
        V1 = [(V_kappa psi_j, psi_i)],  V2 = [(V_kappa div psi_j, div psi_i)],
    the surface current J solves  A J = (i/eta) <E_inc, psi_i>  (n x (E_inc + E_s) = 0 on the surface).
    Open sheets need their rim edges named (e.g. "physical_edge") and passed as open_edges, which sets
    the normal current through the rim to zero.
  * Far field: E_s(r r_hat) = F(r_hat) exp(i kappa r) / r with
        F = i kappa eta / (4 pi) (I - r_hat r_hat) int J(r') exp(-i kappa r_hat.r') dS'.
    Bistatic RCS: sigma = 4 pi r^2 |E_s|^2 / |E_inc|^2 = 4 pi |F|^2 / E0^2, split into the theta and phi
    components of F; dBsm = 10 log10(sigma / 1 m^2).
"""

from collections import Counter
from math import pi, sqrt
from time import perf_counter

import ngsolve as ngs
import numpy as np
import scipy.linalg
import scipy.sparse
from ngsolve.bem import HelmholtzSL

c0 = 299_792_458.0
mu0 = 4e-7 * pi
eps0 = 1.0 / (mu0 * c0**2)
eta0 = sqrt(mu0 / eps0)

BONUS_INTORDER = 3      # extra quadrature order of the single-layer forms and the load vectors
FARFIELD_ORDER = 5      # order of the triangle/quadrilateral rules used for the far-field integral


def wavenumber(frequency_hz, eps_r=1.0):
    """kappa = 2 pi f sqrt(eps_r) / c0 [1/m]."""
    return 2 * pi * frequency_hz * np.sqrt(eps_r) / c0


def spherical_unit_vectors(theta, phi):
    """(r_hat, theta_hat, phi_hat) at the angles theta, phi [rad]; each has shape broadcast(theta, phi) + (3,)."""
    theta, phi = np.broadcast_arrays(np.asarray(theta, float), np.asarray(phi, float))
    st, ct, sp, cp = np.sin(theta), np.cos(theta), np.sin(phi), np.cos(phi)
    r_hat = np.stack([st * cp, st * sp, ct], axis=-1)
    theta_hat = np.stack([ct * cp, ct * sp, -st], axis=-1)
    phi_hat = np.stack([-sp, cp, np.zeros_like(phi)], axis=-1)
    return r_hat, theta_hat, phi_hat


def plane_wave(theta, phi, pol, E0=1.0):
    """Plane wave arriving FROM (theta, phi) [rad].

    Returns (k_hat, e_vec): propagation direction k_hat = -r_hat(theta, phi) and field vector
    e_vec = E0 * theta_hat(theta, phi) for pol='theta', E0 * phi_hat(theta, phi) for pol='phi'.
    The incident field is E_inc(r) = e_vec * exp(i kappa k_hat.r) (time convention exp(-i omega t)).
    """
    r_hat, theta_hat, phi_hat = spherical_unit_vectors(theta, phi)
    if pol == "theta":
        e_vec = E0 * theta_hat
    elif pol == "phi":
        e_vec = E0 * phi_hat
    else:
        raise ValueError("pol must be 'theta' or 'phi'")
    return -r_hat, e_vec


def surface_topology(mesh):
    """Counts of surface elements, boundary edges (used by one element) and non-manifold edges (> 2 elements).

    A closed PEC surface needs boundary_edges == 0; an open sheet has boundary edges only on its rim;
    nonmanifold_edges must be 0 for HDivSurface (no junctions).
    """
    ngmesh = mesh.ngmesh if hasattr(mesh, "ngmesh") else mesh
    edges = Counter()
    nelements = 0
    for element in ngmesh.Elements2D():
        vertices = [vertex.nr for vertex in element.vertices]
        nelements += 1
        for a, b in zip(vertices, vertices[1:] + vertices[:1]):
            edges[(min(a, b), max(a, b))] += 1
    return {
        "elements": nelements,
        "edges": len(edges),
        "boundary_edges": sum(count == 1 for count in edges.values()),
        "nonmanifold_edges": sum(count > 2 for count in edges.values()),
    }


def efie_space(mesh, open_edges=None, order=0):
    """Surface-current space HDivSurface(order) (order 0: RT_0 = RWG on triangles); open_edges = name (regex)
    of the rim edges of open sheets (zero normal current there), None for closed surfaces."""
    if open_edges:
        return ngs.HDivSurface(mesh, order=order, complex=True, dirichlet_bbnd=open_edges)
    return ngs.HDivSurface(mesh, order=order, complex=True)


def plane_wave_load(fes, kappa, k_hat, e_vec, bonus_intorder=BONUS_INTORDER):
    """Load vector <E_inc, psi_i> for E_inc = e_vec exp(i kappa k_hat.r) (see plane_wave)."""
    v = fes.TestFunction()
    k_hat = np.asarray(k_hat, dtype=float)
    phase = ngs.exp(1j * kappa * (k_hat[0] * ngs.x + k_hat[1] * ngs.y + k_hat[2] * ngs.z))
    e_inc = ngs.CF(tuple(complex(c) for c in e_vec)) * phase
    with ngs.TaskManager():
        form = ngs.LinearForm(e_inc * v.Trace() * ngs.ds(bonus_intorder=bonus_intorder)).Assemble()
    return form.vec


def gap_functional(fes, source_faces):
    """g_i = int_C n_imp . psi_i dC on the gap curve C (the voltage gap load for V = 1).

    Evaluated with Gauss' theorem on the surface: int_C n_imp . psi dC = int_{source faces} div psi dS,
    where n_imp is the in-surface normal of C pointing OUT of the source faces. This equals (6.16) only if C
    is the only part of the boundary of the source faces that carries normal current, i.e. all their other
    boundary edges are open rims passed as open_edges (Dirichlet). source_faces: face name or regex.

    Checked (ValueError): every dof with a nonzero entry must belong to an edge shared by exactly one source
    element and one other element, i.e. no free open rim edge of the source faces contributes. Not checkable without
    naming the gap edges: a second junction between the source faces and other faces would be counted as
    part of C (the restriction then is the caller's responsibility).
    """
    mesh = fes.mesh
    region = mesh.Boundaries(source_faces)
    v = fes.TestFunction()
    form = ngs.LinearForm(ngs.div(v.Trace()) * ngs.ds(definedon=region))
    form.Assemble()
    g = np.array(form.vec.FV().NumPy(), copy=True)
    g[~np.array(fes.FreeDofs(), dtype=bool)] = 0
    if not np.any(g):
        raise RuntimeError("empty gap functional: check the face names and the open_edges of the space")
    in_region = region.Mask()
    sides = {}   # dof -> [element is in the source faces] for every surface element using the dof
    for el in mesh.Elements(ngs.BND):
        for dof in fes.GetDofNrs(el):
            sides.setdefault(dof, []).append(bool(in_region[el.index]))
    bad = [dof for dof in np.flatnonzero(np.abs(g) > 1e-10 * np.abs(g).max())
           if sorted(sides.get(dof, [])) != [False, True]]
    if bad:
        raise ValueError(
            f"gap functional: {len(bad)} dof(s) carry flux out of the source faces through edges that are not "
            "shared by one source and one other element; open rims of the source faces must be passed as "
            "open_edges (Dirichlet), the gap must be an interior edge between a source face and another face")
    return g


def gap_load(fes, source_faces, voltage=1.0):
    """Load vector <E_imp, psi_i> = V int_C n_imp . psi_i dC of the voltage gap E_imp = V delta(r - r_imp) n_imp;
    n_imp points out of source_faces across the gap curve (see gap_functional)."""
    vec = ngs.GridFunction(fes).vec.CreateVector()
    vec.FV().NumPy()[:] = voltage * gap_functional(fes, source_faces)
    return vec


def input_impedance(current, source_faces, voltage=1.0):
    """Z_in = V / I with I = int_C n_imp . J dC, for the current solved with
    gap_load(fes, source_faces, voltage). NGSolve convention exp(-i omega t)."""
    g = gap_functional(current.space, source_faces)
    current_through_gap = complex(np.dot(current.vec.FV().NumPy(), g))
    return voltage / current_through_gap

#  use MaxwellSL directly for the EFIE forms? It is slower than the V1,V2 assembly because it evaluates the kernel for every quadrature point, not just once per source element. The V1,V2 assembly is also more memory-efficient (the MaxwellSL matrix is 3x3 blocks, the V1,V2 matrices are scalar). The MaxwellSL kernel is also not FMM-compressed in NGSolve 6
def efie_forms(fes, kappa, use_fmm=False, bonus_intorder=BONUS_INTORDER):
    """(V1, V2) as assembled NGSolve forms; A = kappa*V1.mat - (1/kappa)*V2.mat (kappa = 0 with FMM gives NaN)."""
    u, v = fes.TnT()
    dS = ngs.ds(bonus_intorder=bonus_intorder)
    with ngs.TaskManager():
        V1 = HelmholtzSL(u.Trace() * dS, kappa, use_fmm=use_fmm) * v.Trace() * dS
        V2 = HelmholtzSL(ngs.div(u.Trace()) * dS, kappa, use_fmm=use_fmm) * ngs.div(v.Trace()) * dS
        V1.mat, V2.mat   # trigger assembly inside the TaskManager
    return V1, V2


def _to_dense(mat):
    """numpy array of an assembled (use_fmm=False) single-layer matrix, which NGSolve stores as a full sparse
    matrix; read through its CSR arrays (BaseMatrix.ToDense does one matrix-vector product per column)."""
    values, columns, row_pointers = mat.CSR()
    return scipy.sparse.csr_matrix((np.asarray(values), np.asarray(columns), np.asarray(row_pointers)),
                                   shape=(mat.height, mat.width)).toarray()


def solve_efie(fes, kappa, loads, eta=eta0, direct_max_ndof=3000, use_fmm=None,
               bonus_intorder=BONUS_INTORDER, tol=1e-8, maxsteps=3000):
    """Solve the PEC EFIE  A J = (i/eta) load  for one load vector or a list of them (same operator).

    loads: <E_inc, psi_i> from plane_wave_load / gap_load. Direct dense LU (scipy) if the number of free
    dofs is <= direct_max_ndof, otherwise GMRes (FMM-compressed operator, inverse Gram matrix as
    preconditioner) to the relative residual tol. use_fmm=None picks dense for the direct and FMM for the
    iterative solve. Returns (currents, info): GridFunction(s) of J [A/m] in the shape of `loads`, and a dict
    with method, ndof, relative residuals, iterations and times.
    """
    single = not isinstance(loads, (list, tuple))
    loads = [loads] if single else list(loads)
    free = np.array(fes.FreeDofs(), dtype=bool)
    nfree = int(free.sum())
    direct = nfree <= direct_max_ndof
    if use_fmm is None:
        use_fmm = not direct
    info = {"ndof": fes.ndof, "nfree": nfree, "method": "dense LU" if direct else "GMRes"}
    start = perf_counter()
    V1, V2 = efie_forms(fes, kappa, use_fmm=use_fmm, bonus_intorder=bonus_intorder)
    A = kappa * V1.mat - (1 / kappa) * V2.mat
    info["t_assemble"] = perf_counter() - start

    rhs = [(1j / eta) * np.asarray(load.FV().NumPy()) for load in loads]
    currents = [ngs.GridFunction(fes) for _ in loads]
    start = perf_counter()
    if direct:
        dense = _to_dense(V1.mat)
        dense *= kappa
        dense -= (1 / kappa) * _to_dense(V2.mat)
        if nfree < fes.ndof:
            dense = dense[np.ix_(free, free)]
        lu = scipy.linalg.lu_factor(dense, overwrite_a=True, check_finite=False)
        del dense
        for gf, b in zip(currents, rhs):
            x = np.zeros(fes.ndof, dtype=complex)
            x[free] = scipy.linalg.lu_solve(lu, b[free])
            gf.vec.FV().NumPy()[:] = x
        info["iterations"] = [0] * len(loads)
    else:
        u, v = fes.TnT()
        with ngs.TaskManager():
            gram = ngs.BilinearForm(u.Trace() * v.Trace() * ngs.ds).Assemble()
        pre = gram.mat.Inverse(freedofs=fes.FreeDofs(), inverse="sparsecholesky")
        info["iterations"] = []
        for gf, b in zip(currents, rhs):
            bvec = gf.vec.CreateVector()
            bvec.FV().NumPy()[:] = np.where(free, b, 0)
            solver = ngs.krylovspace.GMResSolver(mat=A, pre=pre, tol=tol, maxiter=maxsteps,
                                                 printrates=False)
            with ngs.TaskManager():
                solver.Solve(rhs=bvec, sol=gf.vec, initialize=True)
            info["iterations"].append(solver.iterations)
    info["t_solve"] = perf_counter() - start

    residuals = []
    for gf, b in zip(currents, rhs):
        r = gf.vec.CreateVector()
        with ngs.TaskManager():
            r.data = A * gf.vec
        res = np.asarray(r.FV().NumPy()) - b
        residuals.append(float(np.linalg.norm(res[free]) / np.linalg.norm(b[free])))
    info["relative_residuals"] = residuals
    return (currents[0] if single else currents), info


def _surface_quadrature(mesh, order=FARFIELD_ORDER):
    """Mapped integration points, their coordinates (Q, 3) and weights (Q,) of a rule of the given order on all
    surface elements (triangles and quadrilaterals, one rule per element type); the weights include the
    surface Jacobian, so curved elements are integrated correctly."""
    rules = {ngs.ET.TRIG: ngs.IntegrationRule(ngs.TRIG, order), ngs.ET.QUAD: ngs.IntegrationRule(ngs.QUAD, order)}
    mips = mesh.MapToAllElements(rules, ngs.BND)
    points = np.asarray(ngs.CF((ngs.x, ngs.y, ngs.z))(mips)).reshape(-1, 3)
    jac = np.asarray(ngs.specialcf.JacobianMatrix(3, 2)(mips)).reshape(-1, 3, 2)
    det = np.sqrt(np.linalg.det(np.einsum("qia,qib->qab", jac, jac)))
    # MapToAllElements maps the elements in mesh order, each with the rule of its type
    reference_weights = np.concatenate([np.asarray(rules[el.type].weights) for el in mesh.Elements(ngs.BND)])
    if len(reference_weights) != len(points):
        raise RuntimeError("surface quadrature: unexpected number of mapped points (unsupported element type?)")
    return mips, points, reference_weights * det


def far_field(current, kappa, theta, phi, eta=eta0, order=FARFIELD_ORDER):
    """Far-field amplitude components (F_theta, F_phi) of the current J at the directions (theta, phi) [rad]:
    E_s(r r_hat) = F exp(i kappa r)/r,  F = i kappa eta/(4 pi) (I - r_hat r_hat) int J exp(-i kappa r_hat.r') dS'.
    Arrays of shape broadcast(theta, phi), NGSolve convention exp(-i omega t)."""
    mesh = current.space.mesh
    mips, points, weights = _surface_quadrature(mesh, order)
    j_w = np.asarray(current(mips)).reshape(-1, 3) * weights[:, None]
    r_hat, theta_hat, phi_hat = spherical_unit_vectors(theta, phi)
    shape = r_hat.shape[:-1]
    r_hat, theta_hat, phi_hat = (a.reshape(-1, 3) for a in (r_hat, theta_hat, phi_hat))
    integral = np.empty((len(r_hat), 3), dtype=complex)
    for start in range(0, len(r_hat), 64):
        block = slice(start, start + 64)
        integral[block] = np.exp(-1j * kappa * r_hat[block] @ points.T) @ j_w
    factor = 1j * kappa * eta / (4 * pi)
    f_theta = factor * np.einsum("ni,ni->n", integral, theta_hat)
    f_phi = factor * np.einsum("ni,ni->n", integral, phi_hat)
    return f_theta.reshape(shape), f_phi.reshape(shape)


def rcs(current, kappa, theta, phi, E0=1.0, eta=eta0):
    """Bistatic RCS components (sigma_theta, sigma_phi) [m^2], sigma_c = 4 pi |F_c|^2 / E0^2 (c = theta, phi),
    of the current J excited by a plane wave of amplitude E0, at the directions (theta, phi) [rad]."""
    f_theta, f_phi = far_field(current, kappa, theta, phi, eta)
    return 4 * pi * np.abs(f_theta) ** 2 / E0**2, 4 * pi * np.abs(f_phi) ** 2 / E0**2


def db(sigma, floor=1e-30):
    """10 log10(sigma), e.g. m^2 -> dBsm."""
    return 10 * np.log10(np.maximum(sigma, floor))


def sample_current(current, points):
    """Surface current density J [A/m] (N, 3 complex) at points (N, 3) on the surface (each point must lie on a
    surface element; RT_0 currents are piecewise linear, tangentially discontinuous across edges)."""
    points = np.asarray(points, dtype=float).reshape(-1, 3)
    mesh = current.space.mesh
    mips = mesh(points[:, 0], points[:, 1], points[:, 2], ngs.BND)
    missing = mips["nr"] < 0
    if np.any(missing):
        raise ValueError(f"{missing.sum()} sample points are not on the surface, e.g. {points[missing][0]}")
    return np.asarray(current(mips)).reshape(-1, 3)


if __name__ == "__main__":
    # Smoke test of the voltage gap: strip dipole along x, length 1 m, width 2 cm,
    # gap edge at x = 0 between the faces "arm_plus" (x > 0) and "arm_minus" (x < 0), 1 V, near resonance.
    from netgen.meshing import MeshingStep
    from netgen.occ import Glue, OCCGeometry, WorkPlane

    length, width, frequency = 1.0, 0.02, 140e6
    arms = []
    for name, x_start in (("arm_plus", 0.0), ("arm_minus", -length / 2)):
        arm = WorkPlane().MoveTo(x_start, -width / 2).Rectangle(length / 2, width).Face()
        arm.faces.name = name
        arm.edges.name = "physical_edge"
        for edge in arm.edges:
            if abs(edge.center[0]) < 1e-12:
                edge.name = "gap"
        arms.append(arm)
    mesh = ngs.Mesh(OCCGeometry(Glue(arms), dim=3).GenerateMesh(maxh=width,
                                                                 perfstepsend=MeshingStep.MESHSURFACE))
    topology = surface_topology(mesh)
    print("strip dipole mesh:", topology)
    assert topology["nonmanifold_edges"] == 0
    fes = efie_space(mesh, "physical_edge")
    kappa = wavenumber(frequency)
    loads = [gap_load(fes, "arm_plus"), gap_load(fes, "arm_minus")]
    (j_plus, j_minus), info = solve_efie(fes, kappa, loads)
    z_plus = input_impedance(j_plus, "arm_plus")
    z_minus = input_impedance(j_minus, "arm_minus")
    print(f"Z_in (exp(-i w t)) = {z_plus:.2f} ohm, R + iX with X = -Im Z: {np.conj(z_plus):.2f} ohm "
          f"({info['method']}, residual {max(info['relative_residuals']):.1e})")
    print(f"Z_in with the gap orientation reversed: {z_minus:.2f} ohm")
    # power balance: 1/2 Re(V I*) = radiated power (1/(2 eta0)) int |F|^2 dOmega, V = 1 V
    current_in = 1.0 / z_plus
    nodes, weights = np.polynomial.legendre.leggauss(40)
    phis = np.linspace(0, 2 * pi, 80, endpoint=False)
    TH, PH = np.meshgrid(np.arccos(nodes), phis, indexing="ij")
    f_theta, f_phi = far_field(j_plus, kappa, TH, PH)
    p_rad = np.sum((np.abs(f_theta) ** 2 + np.abs(f_phi) ** 2) * weights[:, None]) * (2 * pi / len(phis)) / (
        2 * eta0)
    p_in = 0.5 * (1.0 * np.conj(current_in)).real
    print(f"input power {p_in * 1e3:.4f} mW, radiated power {p_rad * 1e3:.4f} mW")
    assert z_plus.real > 0, "Re(Z_in) must be positive"
    assert abs(z_plus - z_minus) < 1e-8 * abs(z_plus), "Z_in must not depend on the gap orientation"
    assert abs(p_rad - p_in) < 0.02 * p_in, "power balance violated"
    # the gap restriction is enforced: without Dirichlet rims, rim edges of the arms would carry flux
    try:
        gap_load(efie_space(mesh), "arm_plus")
    except ValueError as error:
        print("free rim edges rejected:", str(error)[:60], "...")
    else:
        raise AssertionError("gap_functional accepted source faces with free open rim edges")
    print("voltage-gap smoke test passed")

    # Triangle and quadrilateral surface meshes of the plate of pec_plate.ipynb (150 MHz, normal incidence,
    # x-polarised): surface quadrature, optical theorem sigma_ext = sigma_sca (PEC, lossless) and RCS agreement.
    from ngsolve.meshes import MakeStructuredSurfaceMesh

    face = WorkPlane().RectangleC(3.0, 1.4).Face()
    face.edges.name = "physical_edge"
    plates = {
        "triangles": (ngs.Mesh(OCCGeometry(face, dim=3).GenerateMesh(
            maxh=0.108, perfstepsend=MeshingStep.MESHSURFACE)), "physical_edge"),
        "quads": (MakeStructuredSurfaceMesh(quads=True, nx=32, ny=16,
                                            mapping=lambda x, y, z: (3 * x - 1.5, 1.4 * y - 0.7, 0)), ".*"),
    }
    kappa = wavenumber(150e6)
    k_hat, e_vec = np.array([0.0, 0.0, 1.0]), np.array([1.0, 0.0, 0.0])
    cut = np.radians(np.arange(-180.0, 180.5, 1.0))
    cut_rcs = {}
    for name, (plate, rims) in plates.items():
        _, _, quadrature_weights = _surface_quadrature(plate)
        area = quadrature_weights.sum()
        print(f"plate, {name}: {surface_topology(plate)}, quadrature area {area:.6f} m^2")
        assert abs(area - 4.2) < 1e-9, "surface quadrature area"
        fes = efie_space(plate, rims)
        current, _ = solve_efie(fes, kappa, plane_wave_load(fes, kappa, k_hat, e_vec))
        f_theta, f_phi = far_field(current, kappa, TH, PH)
        sigma_sca = np.sum((np.abs(f_theta) ** 2 + np.abs(f_phi) ** 2) * weights[:, None]) * (2 * pi / len(phis))
        f_fwd_theta, f_fwd_phi = far_field(current, kappa, 0.0, 0.0)   # forward = +z; theta_hat = x_hat there
        sigma_ext = 4 * pi / kappa * np.imag(f_fwd_theta)
        print(f"  optical theorem: sigma_ext {sigma_ext:.4f} m^2, sigma_sca {sigma_sca:.4f} m^2, "
              f"centre |Jx| {abs(sample_current(current, [[0, 0, 0]])[0, 0]):.5f} A/m")
        assert abs(sigma_ext - sigma_sca) < 1e-3 * sigma_sca, "optical theorem violated"
        cut_rcs[name] = db(sum(rcs(current, kappa, cut, 0.0)))
    level = cut_rcs["triangles"] > cut_rcs["triangles"].max() - 20
    difference = np.abs(cut_rcs["triangles"] - cut_rcs["quads"])[level].max()
    print(f"RCS cut Phi = 0, triangles vs quads: max difference {difference:.3f} dB (within 20 dB of the maximum)")
    assert difference < 1.0, "triangle and quadrilateral plate RCS disagree"
    print("quadrilateral surface mesh checks passed")
