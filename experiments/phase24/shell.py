"""Independent shooting for the asymptotic normalization of the initial ray."""
import numpy as np
from scipy.special import kv
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def shell(M,ps,D=-60.,ratio=20.99766247,end=50.):
    L=-4*D
    Q=ratio*M
    k=2*Q/L

    # Integrate in Z. y=r_w-2L m'_W/H avoids m''_W ~ log(w).
    def rhs(z,state):
        r,y,P=state
        m=M*(1-z*z*kv(2,z)/2+ps*z**4*np.exp(-z))
        dm=M*k*(z*kv(1,z)/4+ps*z*z*(4-z)*np.exp(-z)/2)
        H=r*r+2*L*m/r
        v=y+2*L*dm/H
        Hdot=2*r*v+2*L*(dm/r-m*v/r**2)
        return 2*z/k*np.array([v,2*L*dm*Hdot/H**2,-m/(2*r*r)])

    sol=solve_ivp(rhs,(1.e-9,end),[Q,.5-M/Q,-.5],rtol=2e-13,atol=1e-14,method='DOP853')
    if not sol.success:
        raise ArithmeticError(sol.message)
    r,A,P=sol.y[:,-1]
    return A,(1+4*P*A)/2-M/r


def tune(M):
    p=brentq(lambda p:shell(M,p)[1],-.001,.001,xtol=1.e-13)
    A,residual=shell(M,p)
    return dict(ps1e5=p*1e5,A=A,residual=residual)
