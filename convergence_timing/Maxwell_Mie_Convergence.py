#!/usr/bin/env python

from netgen.occ import *
import netgen.meshing as meshing
from ngsolve import *
from ngsolve.bem import *
from ngsolve.krylovspace import GMRes
from pathlib import Path
import time
import numpy as np

from mie_reference import pec_neumann_trace

from convergence_timing.common import append_results, max_mesh_size

csv_path = Path("bem_results.csv")

# Scattering on a sphere
radius = 0.25
sp = Sphere((0, 0, 0), radius)
kappa = 5.0
E_inc = CF((1, 0, 0)) * exp(1j * kappa * z)



def current_error(mesh, current, *, kappa, radius, k_hat=(0, 0, 1), e_vec=(1, 0, 0), intorder=12):
    """NGSolve adapter: compute the absolute L2 error against the exact-sphere Mie trace.

    Quadrature points on the curved mesh are radially projected to the sphere;
    vectors are compared in Cartesian coordinates on the discrete surface.
    Geometry, trace comparison and quadrature errors therefore remain included.
    """
    coords, values, weights = [], [], []
    xyz = CoefficientFunction((x, y, z))
    rules = {}
    for element in mesh.Elements(BND):
        if element.type not in rules:
            rules[element.type] = IntegrationRule(element.type, intorder)
        ir = rules[element.type]
        trafo = mesh.GetTrafo(ElementId(BND, element.nr))
        mapped = trafo(ir)
        coords.append(np.asarray(xyz(mapped)))
        values.append(np.asarray(current(mapped)))
        weights.extend(ip.weight * trafo(ip).measure for ip in ir)
    coords = np.concatenate(coords)
    values = np.concatenate(values)
    points = radius * coords / np.linalg.norm(coords, axis=-1, keepdims=True)
    reference = pec_neumann_trace(points, kappa, radius, k_hat, e_vec)
    return float(np.sqrt(np.sum(np.asarray(weights) * np.sum(np.abs(values-reference)**2, axis=-1))))


def solve_maxwell_mie(order, n, curve_order=4):
    """Solve the EFIE for the surface current on the mesh of refinement level n.

    Returns (mesh, j, h, elapsed), where j is the solution of V j = -M E_inc as it enters the
    representation formula E = SL(j), h the mesh size and elapsed the time for assembly and solve.
    The sphere is approximated by elements curved with polynomial order curve_order.
    """
    requested_maxh = 0.2 / n
    mesh = Mesh(
        OCCGeometry(sp).GenerateMesh(
            maxh=requested_maxh, perfstepsend=meshing.MeshingStep.MESHSURFACE
        )
    ).Curve(curve_order)
    h = max_mesh_size(mesh)
    fesHDiv = HDivSurface(mesh, order=order, complex=True)
    uHDiv, vHDiv = fesHDiv.TnT()

    rhs = LinearForm(-E_inc * vHDiv * ds(bonus_intorder=10)).Assemble()

    j = GridFunction(fesHDiv)
    start = time.time()
    intorder = order + 1
    with TaskManager():
        pre = (
            BilinearForm(
                uHDiv * vHDiv * ds(bonus_intorder=intorder)
            )
            .Assemble()
            .mat.Inverse(freedofs=fesHDiv.FreeDofs())
        )
        # V = MaxwellSingleLayerPotentialOperator(fesHDiv, kappa, intorder=intorder)
        # GMRes(A=V.mat, pre=pre, b=rhs.vec, x=j.vec, tol=1e-11, maxsteps=2000, printrates=False)
        V1 = (
            HelmholtzSL(uHDiv * ds(bonus_intorder=intorder), kappa)
            * vHDiv
            * ds(bonus_intorder=intorder)
        )
        V2 = (
            HelmholtzSL(div(uHDiv) * ds(bonus_intorder=intorder), kappa)
            * div(vHDiv)
            * ds(bonus_intorder=intorder)
        )
        V = kappa * V1.mat - (1 / kappa) * V2.mat
        GMRes(
            A=V,
            pre=pre,
            b=rhs.vec,
            x=j.vec,
            tol=1e-11,
            maxsteps=2000,
            printrates=False,
        )

    end = time.time()
    elapsed = end - start

    return mesh, j, h, elapsed


def run_maxwell_mie(order, n):
    mesh, j, h, elapsed = solve_maxwell_mie(order, n)
    fesHDiv = j.space

    j.vec[:] *= kappa

    error = current_error(mesh, j, kappa=kappa, radius=radius, intorder=2 * order + 10)
    print(order, fesHDiv.ndof, error)

    return {
        "order": order,
        "h": h,
        "ndof": fesHDiv.ndof,
        "err": float(error),
        "time": elapsed,
        "type": "mie",
    }


def main():
    results = []

    print("order ndof error")
    for order in range(1, 5):
        for n in range(1, 7):
            results.append(run_maxwell_mie(order, n))

    append_results(results, csv_path)


if __name__ == "__main__":
    main()
