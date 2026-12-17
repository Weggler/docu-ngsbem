"""Mie series for the far field: bistatic RCS and cross sections of a PEC sphere and of a homogeneous (complex eps_r,
mu_r = 1) sphere, for a plane wave of arbitrary direction and polarisation.

Conventions (same as antenna_common.py):
  * time dependence exp(-i omega t) (Bohren & Huffman, "Absorption and Scattering of Light by Small
    Particles", Ch. 4). A lossy dielectric has Im(eps_r) > 0. With exp(+j omega t) the same
    medium is written eps_r = eps' - j eps''; pass eps' + 1j*eps'' here (4 - 1j there -> 4 + 1j here).
  * The incident plane wave is E_inc = e_vec exp(i kappa k_hat.r) with propagation direction k_hat and
    field vector e_vec (e.g. from antenna_common.plane_wave, which takes the ARRIVAL direction (theta, phi)).
  * Far field E_s(r r_hat) = F exp(i kappa r)/r; bistatic RCS sigma_c = 4 pi |F . c_hat|^2 / |e_vec|^2,
    c = theta, phi of the observation direction (theta from +z, phi from +x).
  * The sphere is centred at the origin.
"""

import numpy as np
from scipy.special import spherical_jn, spherical_yn


def _unit_vectors(theta, phi):
    theta, phi = np.broadcast_arrays(np.asarray(theta, float), np.asarray(phi, float))
    st, ct, sp, cp = np.sin(theta), np.cos(theta), np.sin(phi), np.cos(phi)
    r_hat = np.stack([st * cp, st * sp, ct], axis=-1)
    theta_hat = np.stack([ct * cp, ct * sp, -st], axis=-1)
    phi_hat = np.stack([-sp, cp, np.zeros_like(phi)], axis=-1)
    return r_hat, theta_hat, phi_hat


def mie_coefficients(x, eps_r=None, nmax=None):
    """Mie coefficients a_n, b_n (n = 1..nmax) for the size parameter x = kappa*radius.

    eps_r=None: PEC sphere, a_n = psi_n'(x)/xi_n'(x), b_n = psi_n(x)/xi_n(x).
    Otherwise homogeneous sphere with relative permittivity eps_r (Im >= 0 for losses), mu_r = 1, computed
    with the logarithmic derivative D_n(m x) = psi_n'(m x)/psi_n(m x) (downward recurrence, stable for large
    and strongly absorbing m x; Bohren & Huffman eq. 4.88). Riccati-Bessel psi_n = x j_n, xi_n = x h_n^(1).
    """
    if nmax is None:
        nmax = int(np.ceil(x + 4.05 * x ** (1 / 3) + 2))
    n = np.arange(0, nmax + 1)
    jn = spherical_jn(n, x)
    yn = spherical_yn(n, x)
    psi = x * jn
    xi = x * (jn + 1j * yn)
    nn = n[1:]
    if eps_r is None:
        dpsi = psi[:-1] - nn / x * psi[1:]          # psi_n' = psi_{n-1} - n/x psi_n
        dxi = xi[:-1] - nn / x * xi[1:]
        return dpsi / dxi, psi[1:] / xi[1:]
    eps_r = complex(eps_r)
    if eps_r.imag < 0:
        raise ValueError("eps_r must have Im(eps_r) >= 0 (exp(-i omega t) convention); pass 4+1j for a medium written 4-1j with exp(+j omega t)")
    m = np.sqrt(eps_r)
    mx = m * x
    nstart = int(max(nmax, abs(mx))) + 16
    D = np.zeros(nstart + 1, dtype=complex)
    for k in range(nstart, 0, -1):                  # D_{k-1} = k/mx - 1/(D_k + k/mx)
        D[k - 1] = k / mx - 1 / (D[k] + k / mx)
    Dn = D[1:nmax + 1]
    ta = Dn / m + nn / x
    tb = m * Dn + nn / x
    a = (ta * psi[1:] - psi[:-1]) / (ta * xi[1:] - xi[:-1])
    b = (tb * psi[1:] - psi[:-1]) / (tb * xi[1:] - xi[:-1])
    return a, b


def scattering_amplitudes(cos_theta_s, a, b):
    """S1, S2 (Bohren & Huffman eq. 4.74) at the scattering angles with cosines cos_theta_s (any shape)."""
    mu = np.asarray(cos_theta_s, float)
    pi_prev = np.zeros_like(mu)
    pi_n = np.ones_like(mu)
    s1 = np.zeros(mu.shape, dtype=complex)
    s2 = np.zeros(mu.shape, dtype=complex)
    for n in range(1, len(a) + 1):
        tau_n = n * mu * pi_n - (n + 1) * pi_prev
        c = (2 * n + 1) / (n * (n + 1))
        s1 += c * (a[n - 1] * pi_n + b[n - 1] * tau_n)
        s2 += c * (a[n - 1] * tau_n + b[n - 1] * pi_n)
        pi_prev, pi_n = pi_n, ((2 * n + 1) * mu * pi_n - (n + 1) * pi_prev) / n
    return s1, s2


def far_field(kappa, radius, k_hat, e_vec, theta, phi, eps_r=None):
    """Far-field amplitude components (F_theta, F_phi) at the observation directions (theta, phi) [rad]
    for the incident wave e_vec exp(i kappa k_hat.r) on a sphere of the given radius (eps_r=None: PEC)."""
    k_hat = np.asarray(k_hat, float) / np.linalg.norm(k_hat)
    e_vec = np.asarray(e_vec, dtype=complex)
    a, b = mie_coefficients(kappa * radius, eps_r)
    r_hat, theta_hat, phi_hat = _unit_vectors(theta, phi)
    cos_s = np.clip(r_hat @ k_hat, -1.0, 1.0)
    s1, s2 = scattering_amplitudes(cos_s, a, b)
    # perpendicular unit vector e_perp = -(k_hat x r_hat)/|k_hat x r_hat|; any vector normal to k_hat in the
    # forward/backward direction (where S1 = +-S2 makes the result independent of the choice)
    cross = np.cross(k_hat, r_hat)
    norm = np.linalg.norm(cross, axis=-1, keepdims=True)
    helper = np.array([1.0, 0.0, 0.0]) if abs(k_hat[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    fallback = np.cross(k_hat, helper)
    fallback /= np.linalg.norm(fallback)
    e_perp = np.where(norm > 1e-12, -cross / np.where(norm > 1e-12, norm, 1.0), fallback)
    e_par_inc = np.cross(k_hat, e_perp)
    e_par_sca = np.cross(r_hat, e_perp)
    E_par = e_par_inc @ e_vec
    E_perp = e_perp @ e_vec
    F = (s2 * E_par)[..., None] * e_par_sca + (s1 * E_perp)[..., None] * e_perp
    F = F / (-1j * kappa)
    return np.einsum("...i,...i->...", F, theta_hat), np.einsum("...i,...i->...", F, phi_hat)


def rcs(kappa, radius, k_hat, e_vec, theta, phi, eps_r=None):
    """Bistatic RCS components (sigma_theta, sigma_phi) [m^2] = 4 pi |F_c|^2 / |e_vec|^2 (eps_r=None: PEC)."""
    f_theta, f_phi = far_field(kappa, radius, k_hat, e_vec, theta, phi, eps_r)
    e2 = float(np.sum(np.abs(np.asarray(e_vec)) ** 2))
    return 4 * np.pi * np.abs(f_theta) ** 2 / e2, 4 * np.pi * np.abs(f_phi) ** 2 / e2


def cross_sections(kappa, radius, eps_r=None):
    """(sigma_ext, sigma_sca) [m^2] from the coefficient sums (Bohren & Huffman eqs. 4.61, 4.62)."""
    a, b = mie_coefficients(kappa * radius, eps_r)
    n = np.arange(1, len(a) + 1)
    ext = 2 * np.pi / kappa**2 * np.sum((2 * n + 1) * (a + b).real)
    sca = 2 * np.pi / kappa**2 * np.sum((2 * n + 1) * (np.abs(a) ** 2 + np.abs(b) ** 2))
    return ext, sca


def pec_neumann_trace(points, kappa, radius, k_hat=(0, 0, 1), e_vec=(1, 0, 0), nmax=None):
    """PEC electric Neumann trace in the legacy NGSolve convergence convention.

    points are Cartesian points on the exact sphere, shape (..., 3). The incident
    electric field is e_vec exp(i*kappa*k_hat.x), with exp(-i*omega*t) time
    dependence. The returned trace equals kappa times the unknown in the
    existing NGSolve EFIE test. It is not the physical current n x H.

    The series is translated from mie.cpp;
    arbitrary transverse complex polarisation is obtained by linearity and
    rotational symmetry. Inputs must lie on the exact sphere.
    """
    pts = np.asarray(points, dtype=float)
    if pts.ndim == 0 or pts.shape[-1] != 3:
        raise ValueError('points must have shape (..., 3)')
    if not np.isfinite(kappa) or not np.isfinite(radius) or kappa <= 0 or radius <= 0:
        raise ValueError('kappa and radius must be positive finite values')
    kh = np.asarray(k_hat, dtype=float)
    ev = np.asarray(e_vec, dtype=complex)
    if kh.shape != (3,) or ev.shape != (3,) or not np.all(np.isfinite(kh)) or not np.all(np.isfinite(ev)):
        raise ValueError('k_hat and e_vec must be finite 3-vectors')
    norm = np.linalg.norm(kh)
    if norm == 0:
        raise ValueError('k_hat must be nonzero')
    kh = kh / norm
    if abs(kh @ ev) > 1e-12 * max(1.0, np.linalg.norm(ev)):
        raise ValueError('e_vec must be transverse to k_hat')
    r = np.linalg.norm(pts, axis=-1)
    if not np.allclose(r, radius, rtol=1e-8, atol=1e-12*radius):
        raise ValueError('points must lie on the sphere')
    helper = np.eye(3)[np.argmin(np.abs(kh))]
    ex = helper - kh * (helper @ kh)
    ex /= np.linalg.norm(ex)
    ey = np.cross(kh, ex)
    direction = pts / r[..., None]
    mu = np.clip(direction @ kh, -1.0, 1.0)
    sint = np.linalg.norm(direction - mu[..., None] * kh, axis=-1)
    x = kappa * radius
    if nmax is None:
        nmax = max(20, int(np.ceil(x + 4.05 * x**(1/3) + 20)))
    if not isinstance(nmax, (int, np.integer)) or nmax < 1:
        raise ValueError('nmax must be a positive integer')
    ns = np.arange(1, nmax + 1)
    j = spherical_jn(ns, x)
    y = spherical_yn(ns, x)
    dj = j + x * spherical_jn(ns, x, derivative=True)
    dh = dj - 1j * (y + x * spherical_yn(ns, x, derivative=True))
    hh = x * (j - 1j * y)
    S1 = np.zeros_like(mu, dtype=complex)
    S2 = np.zeros_like(mu, dtype=complex)
    # pi_n = P_n'(mu), tau_n = d P_n^1(cos theta) / d theta
    # in the sign convention used by the legacy series. The recurrence
    # evaluates their continuous limits at both poles without division by sin(theta).
    pi_prev = np.zeros_like(mu)
    pi_n = np.ones_like(mu)
    for i, n in enumerate(ns):
        tau_n = n * mu * pi_n - (n + 1) * pi_prev
        a = (-1j)**n * (2*n+1)/(n*(n+1))
        S1 += a*(tau_n/dh[i] - 1j*pi_n/hh[i])
        S2 += a*(-pi_n/dh[i] - tau_n/(1j*hh[i]))
        pi_prev, pi_n = pi_n, ((2*n+1)*mu*pi_n-(n+1)*pi_prev)/n
    theta_vec = np.where((sint > 1e-14)[...,None],
                         (mu[...,None]*direction-kh)/np.where(sint>1e-14,sint,1.0)[...,None], ex)
    phi_vec = np.cross(kh, direction)/np.where(sint>1e-14,sint,1.0)[...,None]
    phi_vec = np.where((sint > 1e-14)[...,None], phi_vec, ey)
    # The azimuth of the observation direction is computed separately for
    # each independent transverse polarisation.
    def contribution(axis, axis_perp):
        cosphi = direction @ axis / np.where(sint>1e-14,sint,1.0)
        sinphi = direction @ axis_perp / np.where(sint>1e-14,sint,1.0)
        cosphi = np.where(sint>1e-14, cosphi, 1.0)
        sinphi = np.where(sint>1e-14, sinphi, 0.0)
        # At a pole, choose the spherical frame aligned with this polarisation.
        et = np.where((sint>1e-14)[...,None], theta_vec, mu[...,None]*axis)
        ep = np.where((sint>1e-14)[...,None], phi_vec, axis_perp)
        return ((np.conj(S1)*cosphi)[...,None]*et +
                (np.conj(S2)*sinphi)[...,None]*ep) / radius
    return (ev @ ex)*contribution(ex, ey) + (ev @ ey)*contribution(ey, -ex)


if __name__ == "__main__":
    c0 = 299_792_458.0
    failures = []

    def check(name, value, reference, rtol):
        err = abs(value - reference) / abs(reference)
        ok = err <= rtol
        print(f"{'ok  ' if ok else 'FAIL'} {name}: {value:.6g} vs {reference:.6g} (rel. err {err:.1e}, tol {rtol:g})")
        if not ok:
            failures.append(name)

    def incidence(theta, phi, pol):   # arrival direction (theta, phi), as antenna_common.plane_wave
        r_hat, theta_hat, phi_hat = _unit_vectors(theta, phi)
        return -r_hat, (theta_hat if pol == "theta" else phi_hat)

    radius = 1.0
    kappa = 2 * np.pi * 100e6 / c0       # R = 1 m, f = 100 MHz, ka = 2.0958 (as in dielectric_sphere.ipynb)
    k_hat, e_vec = incidence(np.radians(60), np.radians(60), "theta")
    z_hat, x_hat = np.array([0, 0, 1.0]), np.array([1.0, 0, 0])

    # 1) backscatter: angular evaluation at theta_s = pi vs the series sum (B&H eq. 4.82)
    for eps in (None, 4 + 1j, 1.1):
        a, b = mie_coefficients(kappa * radius, eps)
        n = np.arange(1, len(a) + 1)
        series = np.pi / kappa**2 * abs(np.sum((2 * n + 1) * (-1) ** n * (a - b))) ** 2
        st, sp = rcs(kappa, radius, k_hat, e_vec, np.radians(60), np.radians(60), eps)
        check(f"backscatter series vs S1(pi), eps_r={eps}", st + sp, series, 1e-10)

    # 2) optical theorem sigma_ext = (4 pi / kappa^2) Re S(0), and energy: sigma_ext = sigma_sca if lossless
    for eps in (None, 1.1, 4 + 1j):
        a, b = mie_coefficients(kappa * radius, eps)
        s1, _ = scattering_amplitudes(np.array(1.0), a, b)
        ext, sca = cross_sections(kappa, radius, eps)
        check(f"optical theorem, eps_r={eps}", 4 * np.pi / kappa**2 * s1.real, ext, 1e-10)
        if eps is None or complex(eps).imag == 0:
            check(f"lossless: sigma_sca = sigma_ext, eps_r={eps}", sca, ext, 1e-10)
        else:
            ok = ext > sca
            print(f"{'ok  ' if ok else 'FAIL'} lossy: sigma_ext {ext:.4f} > sigma_sca {sca:.4f} m^2, eps_r={eps}")
            if not ok:
                failures.append("lossy absorption")

    # 3) bistatic RCS integrated over all directions = sigma_sca (oblique incidence, both polarisations)
    nodes, weights = np.polynomial.legendre.leggauss(80)
    phis = np.linspace(0, 2 * np.pi, 160, endpoint=False)
    TH, PH = np.meshgrid(np.arccos(nodes), phis, indexing="ij")
    W = weights[:, None] * (2 * np.pi / len(phis))
    for eps in (None, 4 + 1j):
        for pol in ("theta", "phi"):
            kh, ev = incidence(np.radians(60), np.radians(60), pol)
            st, sp = rcs(kappa, radius, kh, ev, TH, PH, eps)
            check(f"int sigma dOmega/(4 pi) = sigma_sca, eps_r={eps}, {pol}-pol",
                  np.sum((st + sp) * W) / (4 * np.pi), cross_sections(kappa, radius, eps)[1], 1e-8)

    # 4) Rayleigh limit (ka = 0.01): PEC 9 pi a^2 (ka)^4, dielectric 4 pi k^4 a^6 |(eps-1)/(eps+2)|^2
    k_small = 0.01
    st, sp = rcs(k_small, radius, z_hat, x_hat, np.pi, 0.0)
    check("Rayleigh PEC backscatter", st + sp, 9 * np.pi * radius**2 * k_small**4, 1e-3)
    for eps in (4 + 1j, 1.1):
        st, sp = rcs(k_small, radius, z_hat, x_hat, np.pi, 0.0, eps)
        check(f"Rayleigh dielectric backscatter, eps_r={eps}", st + sp,
              4 * np.pi * k_small**4 * radius**6 * abs((eps - 1) / (eps + 2)) ** 2, 1e-3)

    # 4b) theta/phi split and phase at oblique incidence (ka = 0.01), against the Rayleigh dipole far fields
    #     F = k^2 a^3 [alpha (e - r (r.e)) + beta r x (k x e)], dielectric: alpha = (eps-1)/(eps+2), beta = 0;
    #     PEC: alpha = 1 (electric dipole), beta = 1/2 (magnetic dipole m = -2 pi a^3 H_inc)
    TH4, PH4 = np.meshgrid(np.radians(np.arange(5.0, 180.0, 10.0)), np.radians(np.arange(0.0, 360.0, 15.0)))
    r4, th4, ph4 = _unit_vectors(TH4, PH4)
    for eps in (None, 4 + 1j):
        alpha, beta = (1.0, 0.5) if eps is None else ((eps - 1) / (eps + 2), 0.0)
        for pol in ("theta", "phi"):
            kh, ev = incidence(np.radians(60), np.radians(60), pol)
            dipole = alpha * (ev - r4 * (r4 @ ev)[..., None]) + beta * np.cross(r4, np.cross(kh, ev))
            dipole *= k_small**2 * radius**3
            f_theta, f_phi = far_field(k_small, radius, kh, ev, TH4, PH4, eps)
            scale = np.abs(dipole).max()
            err_theta = np.abs(f_theta - np.einsum("...i,...i->...", dipole, th4)).max() / scale
            err_phi = np.abs(f_phi - np.einsum("...i,...i->...", dipole, ph4)).max() / scale
            ok = max(err_theta, err_phi) < 1e-3
            print(f"{'ok  ' if ok else 'FAIL'} Rayleigh dipole far field, eps_r={eps}, {pol}-pol: max error "
                  f"F_theta {err_theta:.1e}, F_phi {err_phi:.1e} (relative to max |F|, tol 1e-3)")
            if not ok:
                failures.append(f"dipole far field {eps} {pol}")

    # 5) known PEC values: sigma_b / (pi a^2) = 3.65 at its first maximum near ka = 1 (the classic monostatic
    #    RCS curve of the PEC sphere, e.g. Balanis, Advanced Engineering Electromagnetics, Ch. 11),
    #    -> 1 (geometrical optics) for large ka
    ka = np.linspace(0.8, 1.2, 401)
    back = np.array([sum(rcs(k, radius, z_hat, x_hat, np.pi, 0.0)) for k in ka]) / np.pi
    print(f"     PEC first maximum sigma_b/(pi a^2) = {back.max():.4f} at ka = {ka[np.argmax(back)]:.3f}")
    check("PEC first maximum of sigma_b/(pi a^2)", back.max(), 3.65, 0.01)
    check("PEC sigma_b/(pi a^2) at ka = 100 (geometrical optics)",
          sum(rcs(100.0, radius, z_hat, x_hat, np.pi, 0.0)) / np.pi, 1.0, 0.02)

    # 6) a strongly absorbing (good conductor) sphere approaches the PEC sphere: surface impedance
    #    1/sqrt(eps_r) = 1e-3 eta0 for eps_r = 1 + 1e6 j
    st_p, sp_p = rcs(kappa, radius, k_hat, e_vec, TH, PH)
    st_c, sp_c = rcs(kappa, radius, k_hat, e_vec, TH, PH, 1 + 1e6j)
    level = np.maximum(st_p + sp_p, 1e-3 * np.max(st_p + sp_p))
    rel = np.max(np.abs((st_c + sp_c) - (st_p + sp_p)) / level)
    ok = rel < 1e-2
    print(f"{'ok  ' if ok else 'FAIL'} eps_r = 1 + 1e6j vs PEC: max rel. RCS difference {rel:.1e} (tol 1e-2)")
    if not ok:
        failures.append("good conductor -> PEC")

    if failures:
        raise SystemExit(f"{len(failures)} check(s) failed: {failures}")
    print("all Mie self-checks passed")
