#!/usr/bin/env python
"""Convergence of the far field pattern for the scattering of a plane wave at a PEC sphere.

Same boundary value problem and discretisation as Maxwell_Mie_Convergence.py (sphere curved with order max(4, 2p)). Instead of the surface
current, the far field pattern E_inf(theta, phi) of the scattered field is compared with the Mie series
(mie_farfield.py).
"""

from ngsolve import *
from pathlib import Path
import numpy as np

from convergence_timing import mie_farfield
from convergence_timing.common import append_results
from convergence_timing.Maxwell_Mie_Convergence import kappa, solve_maxwell_mie

csv_path = Path("bem_results.csv")

radius = 0.25                                 # sphere of Maxwell_Mie_Convergence.py
k_hat, e_vec = (0, 0, 1), (1, 0, 0)           # E_inc = (1,0,0) exp(i kappa z)


def directions(ntheta=10, nphi=20):
    """Quadrature rule on the unit sphere: Gauss-Legendre in cos(theta), equidistant in phi."""
    nodes, weights = np.polynomial.legendre.leggauss(ntheta)
    phi = np.linspace(0, 2 * np.pi, nphi, endpoint=False)
    theta, phi = np.meshgrid(np.arccos(nodes), phi, indexing="ij")
    weight = np.repeat(weights[:, None], nphi, axis=1) * (2 * np.pi / nphi)
    return theta.ravel(), phi.ravel(), weight.ravel()


def far_field(j, mesh, theta, phi, intorder):
    """Far field pattern (E_theta, E_phi) of E = SL(j) in the directions (theta[i], phi[i]):
    E_c = kappa/(4 pi) int_Gamma j . e_c exp(-i kappa e_r . y) ds_y,  c = theta, phi."""
    theta_, phi_ = Parameter(0), Parameter(0)
    e_r = CF((sin(theta_) * cos(phi_), sin(theta_) * sin(phi_), cos(theta_)))
    e_theta = CF((cos(theta_) * cos(phi_), cos(theta_) * sin(phi_), -sin(theta_)))
    e_phi = CF((-sin(phi_), cos(phi_), 0))
    integrand = kappa / (4 * pi) * exp(-1j * kappa * e_r * CF((x, y, z))) * CF((e_theta * j, e_phi * j))
    E = []
    with TaskManager():
        for t, p in zip(theta, phi):
            theta_.Set(t)
            phi_.Set(p)
            E.append(Integrate(integrand, mesh, BND, order=intorder))
    return np.array(E).T


def run_maxwell_mie_farfield(order, n):
    mesh, j, h, elapsed = solve_maxwell_mie(order, n, curve_order=max(4, 2 * order))

    theta, phi, weight = directions()
    E = far_field(j, mesh, theta, phi, intorder=2 * order + 8)
    E_ref = np.array(mie_farfield.far_field(kappa, radius, k_hat, e_vec, theta, phi))

    # relative L2 error of the far field pattern on the unit sphere
    error = np.sqrt(np.sum(weight * np.abs(E - E_ref) ** 2) / np.sum(weight * np.abs(E_ref) ** 2))
    print(order, j.space.ndof, error)

    return {
        "order": order,
        "h": h,
        "ndof": j.space.ndof,
        "err": float(error),
        "time": elapsed,
        "type": "mie_farfield",
    }


def main():
    results = []

    print("order ndof error")
    for order in range(1, 4):
        for n in range(1, 5):
            results.append(run_maxwell_mie_farfield(order, n))

    append_results(results, csv_path)


if __name__ == "__main__":
    main()
