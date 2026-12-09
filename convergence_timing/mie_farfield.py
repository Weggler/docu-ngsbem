"""Mie series far field of a perfectly conducting (PEC) sphere.

Analytic reference for the convergence experiment Maxwell_Mie_Farfield_Convergence.py. Follows Bohren & Huffman, "Absorption and
Scattering of Light by Small Particles", Ch. 4.

Conventions:
  * time dependence exp(-i omega t);
  * incident plane wave E_inc(x) = e_vec exp(i kappa k_hat.x), sphere centred at the origin;
  * far-field pattern F defined by E_s(x) ~ F(x_hat) exp(i kappa |x|) / |x| for |x| -> infinity;
  * observation direction x_hat given by (theta, phi), theta measured from +z and phi from +x;
    the components returned are F.theta_hat and F.phi_hat.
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


def _mie_coefficients(x):
    """Mie coefficients a_n, b_n (n = 1..nmax) of a PEC sphere for the size parameter x = kappa*radius.

    a_n = psi_n'(x)/xi_n'(x), b_n = psi_n(x)/xi_n(x) with the Riccati-Bessel functions
    psi_n = x j_n and xi_n = x h_n^(1). The series is truncated at
    nmax = ceil(x + 4.05 x^(1/3) + 2).
    """
    nmax = int(np.ceil(x + 4.05 * x ** (1 / 3) + 2))
    n = np.arange(0, nmax + 1)
    jn = spherical_jn(n, x)
    yn = spherical_yn(n, x)
    psi = x * jn
    xi = x * (jn + 1j * yn)
    nn = n[1:]
    dpsi = psi[:-1] - nn / x * psi[1:]          # psi_n' = psi_{n-1} - n/x psi_n
    dxi = xi[:-1] - nn / x * xi[1:]
    return dpsi / dxi, psi[1:] / xi[1:]


def _scattering_amplitudes(cos_theta_s, a, b):
    """S1, S2 (Bohren & Huffman eq. 4.74) at scattering angles with cosines cos_theta_s (any shape)."""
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


def far_field(kappa, radius, k_hat, e_vec, theta, phi):
    """Far-field pattern of a PEC sphere, components (F_theta, F_phi).

    Parameters
    ----------
    kappa : wavenumber.
    radius : sphere radius (sphere centred at the origin).
    k_hat : propagation direction of the incident plane wave (3-vector, normalised internally).
    e_vec : polarisation / amplitude of the incident plane wave (3-vector, orthogonal to k_hat).
    theta, phi : observation angles in radians (arrays of the same or broadcastable shape).

    Returns
    -------
    (F_theta, F_phi) : complex arrays of the shape of the broadcast (theta, phi), the components of
    F(x_hat) along theta_hat and phi_hat, where E_s(x) ~ F(x_hat) exp(i kappa |x|)/|x|.
    """
    k_hat = np.asarray(k_hat, float) / np.linalg.norm(k_hat)
    e_vec = np.asarray(e_vec, dtype=complex)
    a, b = _mie_coefficients(kappa * radius)
    r_hat, theta_hat, phi_hat = _unit_vectors(theta, phi)
    cos_s = np.clip(r_hat @ k_hat, -1.0, 1.0)
    s1, s2 = _scattering_amplitudes(cos_s, a, b)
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
