"""Generate mixed fourth derivatives from the gauge-fixed spherical action."""
import sympy as s
from pathlib import Path

X = [[[s.Symbol(f'x[{i}][{j}][{k}]') for k in range(4)]
      for j in range(3)] for i in range(3)]
a,b,c,f,d = s.symbols('a b c f d')
r,h,p,z = X[0][0]
# h=rho-log(sqrt M), in (u,w). p,z are departures from constant modes.
g = r*r*s.exp(-2*h)
def dot(i,j):
    return -2*g*(X[1][0][i]*X[0][1][j]+X[1][0][i]*X[0][1][j])
R,H,P,Z = [-4*g*t for t in X[1][1]]
S = R/r-dot(0,0)/r**2
eta = 2-2*(H-S)
A = 1-eta/6
I = (r*r*eta+6*dot(0,0)
     -16*s.pi*(b*(P**2/2+A*dot(2,2))+Z**2/2+A*dot(3,3))
     +(c-2*b/3)/(12*s.pi)*(eta-6*R/r)**2
     +s.Rational(2,3)*(d+a*p+8*s.pi*f*z)*eta**2
     +2*b*((4*p-2*P/3)*(eta-2)+4*P*S+8*A*dot(2,0)/r))
L = I/g
def total(expr,u,v):
    return sum(expr.diff(t)*X[i+u][j+v][k] for i in range(3-u)
               for j in range(3-v) for k,t in enumerate(X[i][j]) if t in expr.free_symbols)
out = []
for k in range(4):
    m = L.diff(X[1][1][k])
    eq = (L.diff(X[0][0][k])-total(L.diff(X[1][0][k]),1,0)
          -total(L.diff(X[0][1][k]),0,1)+total(total(m,0,1),1,0))
    out.extend([m.diff(t) for t in X[1][1]]+[-eq.xreplace(dict.fromkeys(X[2][2],0))])
tmp, values = s.cse(out, symbols=s.numbered_symbols('y'))
with Path(__file__).with_name('rhs.inc').open('w') as stream:
    for t,e in tmp:
        print(f'const double {t} = {s.ccode(e)};',file=stream)
    for i,e in enumerate(values):
        print(f'm[{i//5}][{i%5}] = {s.ccode(e)};',file=stream)
