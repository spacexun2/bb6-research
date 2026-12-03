# Independent numerical check using arXiv:2612.00211v1, Section 2.
# L unit segment (direction 0), T equilateral triangle side 1/2 with a side in direction psi,
# R rectangle a x b, b=(1-a)/2, side of length a in direction phi. Minimise hull area over translations.
import math, random
from mpmath import mp, mpf, findroot, cos, sin, tan, atan, pi, sqrt
mp.dps = 30
def theta_star(a):
    b=(1-a)/2
    return findroot(lambda x: cos(pi/6-x)/4 - sqrt(3)*a/8 - b/2*cos(x), mpf('0.05'))
def phi_cross(a):
    s=pi/6+theta_star(a); return atan(cos(s)/(2-sin(s)))
def Astar(a): return cos(pi/6-theta_star(a))/4
def B(a,phi): return a/2*sin(phi)+(1-a)/4*cos(phi)
ac=findroot(lambda a: B(a,phi_cross(a))-Astar(a), mpf('0.495'))
th=theta_star(ac); ph=phi_cross(ac); A=Astar(ac)
print('a_c   =',mp.nstr(ac,14)); print('theta*=',mp.nstr(th,14)); print('phi_x =',mp.nstr(ph,14)); print('A*    =',mp.nstr(A,14))
ac,th,ph,A=float(ac),float(th),float(ph),float(A)
def hull_area(pts):
    pts=sorted(pts)
    def cross(o,a,b): return (a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0])
    lo=[]
    for p in pts:
        while len(lo)>=2 and cross(lo[-2],lo[-1],p)<=0: lo.pop()
        lo.append(p)
    up=[]
    for p in reversed(pts):
        while len(up)>=2 and cross(up[-2],up[-1],p)<=0: up.pop()
        up.append(p)
    h=lo[:-1]+up[:-1]
    return 0.5*abs(sum(h[i][0]*h[(i+1)%len(h)][1]-h[(i+1)%len(h)][0]*h[i][1] for i in range(len(h))))
def shapes(a,phi,psi):
    b=(1-a)/2
    e=lambda t:(math.cos(t),math.sin(t))
    T=[(0,0),(0.5*e(psi)[0],0.5*e(psi)[1]),(0.5*e(psi+math.pi/3)[0],0.5*e(psi+math.pi/3)[1])]
    u=e(phi); v=(-u[1],u[0])
    R=[(0,0),(a*u[0],a*u[1]),(a*u[0]+b*v[0],a*u[1]+b*v[1]),(b*v[0],b*v[1])]
    return T,R
def area(x,T,R):
    L=[(0.0,0.0),(1.0,0.0)]
    return hull_area(L+[(p[0]+x[0],p[1]+x[1]) for p in T]+[(p[0]+x[2],p[1]+x[3]) for p in R])
def nm(f,x0,step=0.2,it=6000):
    n=len(x0); S=[list(x0)]+[[x0[j]+(step if j==i else 0) for j in range(n)] for i in range(n)]
    F=[f(s) for s in S]
    for _ in range(it):
        o=sorted(range(n+1),key=lambda i:F[i]); S=[S[i] for i in o]; F=[F[i] for i in o]
        c=[sum(S[i][j] for i in range(n))/n for j in range(n)]
        xr=[c[j]+(c[j]-S[-1][j]) for j in range(n)]; fr=f(xr)
        if fr<F[0]:
            xe=[c[j]+2*(c[j]-S[-1][j]) for j in range(n)]; fe=f(xe)
            if fe<fr: S[-1],F[-1]=xe,fe
            else: S[-1],F[-1]=xr,fr
        elif fr<F[-2]: S[-1],F[-1]=xr,fr
        else:
            xc=[c[j]+0.5*(S[-1][j]-c[j]) for j in range(n)]; fc=f(xc)
            if fc<F[-1]: S[-1],F[-1]=xc,fc
            else:
                S=[S[0]]+[[S[0][j]+0.5*(S[i][j]-S[0][j]) for j in range(n)] for i in range(1,n+1)]; F=[F[0]]+[f(s) for s in S[1:]]
    i=min(range(n+1),key=lambda i:F[i]); return F[i],S[i]
def minimise(a,phi,psi,seed=0):
    T,R=shapes(a,phi,psi); f=lambda x: area(x,T,R)
    rnd=random.Random(seed); best=None; vals=[]
    for k in range(10):
        x0=[rnd.uniform(-0.3,0.8),rnd.uniform(-0.4,0.4),rnd.uniform(-0.3,0.8),rnd.uniform(-0.4,0.4)]
        v,x=nm(f,x0)
        for st in (0.05,0.01,0.002,0.0003):   # restarts to escape nonsmooth stalls
            v,x=nm(f,x,step=st,it=3000)
        vals.append(v)
        if best is None or v<best[0]: best=(v,x)
    return best, max(vals)-min(vals)
print('\ncontrol: first pair (phi,psi)=(theta,theta) variants should reach A*')
for name,phi,psi in [('(th,th)',th,th),('(th,th+pi/3)',th,th+math.pi/3),('(-th,-th)',-th,-th),('(-th,-th+pi/3)',-th,-th+math.pi/3)]:
    (v,x),spread=minimise(ac,phi,psi)
    print(f'{name:18s} min area = {v:.10f}  excess over A* = {v-A:+.3e}  spread over restarts = {spread:.1e}')
print('\nsecond pair (phi_x, theta*) variants')
for name,phi,psi in [('(ph,th)',ph,th),('(ph,th+pi/3)',ph,th+math.pi/3),('(-ph,-th)',-ph,-th),('(-ph,-th+pi/3)',-ph,-th+math.pi/3),('(ph,-th)',ph,-th),('(ph,-th+pi/3)',ph,-th+math.pi/3),('(-ph,th)',-ph,th),('(-ph,th+pi/3)',-ph,th+math.pi/3)]:
    (v,x),spread=minimise(ac,phi,psi)
    print(f'{name:18s} min area = {v:.10f}  excess over A* = {v-A:+.3e}  spread over restarts = {spread:.1e}')
