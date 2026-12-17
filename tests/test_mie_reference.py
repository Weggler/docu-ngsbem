"""Small regression checks for the independent Mie reference."""
import numpy as np
import pytest
from mie_reference import far_field, pec_neumann_trace


def test_trace_is_continuous_at_poles_and_rotates():
    r=.25; eps=1e-6
    pole=np.array([[0,0,r],[0,0,-r]])
    for sign, target in [(1,pole[0]),(-1,pole[1])]:
        value=pec_neumann_trace(target,5,r)
        for az in (0.,.9,2.1):
            nearby=r*np.array([eps*np.cos(az),eps*np.sin(az),sign*np.sqrt(1-eps**2)])
            np.testing.assert_allclose(pec_neumann_trace(nearby,5,r),value,rtol=1e-5,atol=2e-5)
    Q=np.array([[0,0,1],[1,0,0],[0,1,0]])
    points=np.array([[.25,0,0],[.15,.2,0]])
    ev=np.array([1.,1j,0.]); kh=np.array([0.,0.,1.])
    np.testing.assert_allclose(pec_neumann_trace(points@Q.T,5,r,Q@kh,Q@ev),
                               pec_neumann_trace(points,5,r,kh,ev)@Q.T,rtol=1e-12,atol=1e-12)


def test_trace_radiates_mie_far_field():
    r=.25; k=5.
    nodes,w=np.polynomial.legendre.leggauss(24)
    mu,phi=np.meshgrid(nodes,np.arange(48)*2*np.pi/48,indexing='ij')
    dirs=np.stack((np.sqrt(1-mu**2)*np.cos(phi),np.sqrt(1-mu**2)*np.sin(phi),mu),axis=-1)
    trace=pec_neumann_trace(r*dirs,k,r)
    weights=w[:,None]*(2*np.pi/48)*r*r
    for theta,phi in ((.8,.3),(2.3,1.3)):
        er=np.array([np.sin(theta)*np.cos(phi),np.sin(theta)*np.sin(phi),np.cos(theta)])
        et=np.array([np.cos(theta)*np.cos(phi),np.cos(theta)*np.sin(phi),-np.sin(theta)])
        ep=np.array([-np.sin(phi),np.cos(phi),0])
        field=np.sum(weights[...,None]*np.exp(-1j*k*r*(dirs@er))[...,None]*trace,axis=(0,1))/(4*np.pi)
        np.testing.assert_allclose([field@et,field@ep],far_field(k,r,[0,0,1],[1,0,0],theta,phi),rtol=1e-11,atol=1e-12)


def test_invalid_trace_inputs():
    with pytest.raises(ValueError):
        pec_neumann_trace([1,0,0],5,.25)
    with pytest.raises(ValueError):
        pec_neumann_trace([.25,0,0],5,.25,e_vec=(1,0,1))


def test_trace_truncation_at_larger_size_parameter():
    point=np.array([.25,0,0]); size=50.; k=size/.25
    default=pec_neumann_trace(point,k,.25)
    longer=pec_neumann_trace(point,k,.25,nmax=100)
    np.testing.assert_allclose(default,longer,rtol=1e-10,atol=1e-10)
