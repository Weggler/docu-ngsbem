"""Check quadrature convergence of the batched NGSolve surface adapter."""
import numpy as np
import ngsolve as ngs
from netgen.occ import OCCGeometry, Sphere
from convergence_timing.Maxwell_Mie_Convergence import current_error


def test_mie_norm_quadrature_on_curved_surface():
    mesh=ngs.Mesh(OCCGeometry(Sphere((0,0,0),.25)).GenerateMesh(maxh=.4)).Curve(4)
    zero=ngs.CoefficientFunction((0,0,0))
    # The Mie trace is tangential and nonzero. Increasing the quadrature order
    # must leave its norm stable; the same path is used by the BEM test.
    a=current_error(mesh,zero,kappa=5,radius=.25,intorder=12)
    b=current_error(mesh,zero,kappa=5,radius=.25,intorder=16)
    assert np.isfinite(a) and a>0
    assert abs(a-b)/b < 1e-8
