"""Diagnostic only. Fit stationary triples then check the unfactored equations."""
import numpy as np
from scipy.optimize import root
from scipy.special import roots_legendre
from mpmath import mp

def parameters(L,t,E,math):
    b,e=math.exp(L),math.exp(-E)
    a=t*b
    def data(m):
        B=m/b
        # Rationalize the two differences of turn weights from one.
        A,C=math.sqrt(1+a*a),math.sqrt(1+b*b)
        n=(-1/(A+a)-B)/A
        p=(-1/(C+b)+B)/C
        lam=(p-n)/(a+b)
        h=1+n+lam*a
        F2=h*h-B*B
        v=(2*h+(b-a)*lam)*lam*a*b*b/F2
        q=lam*lam*a*b**3/F2
        return (1-e-v-q)*F2,h,lam,B,q
    c=data(0)[0]
    l=(data(1)[0]-data(-1)[0])/2
    j=(data(1)[0]+data(-1)[0])/2-c
    m=-2*c/(l-math.sqrt(l*l-4*j*c))
    residual,h,lam,B,q=data(m)
    if abs(residual)>1.e-12:
        raise ValueError("turn condition")
    return a,b,e,h,lam,B,q

nodes,weights=roots_legendre(256)
def fit(L,guess):
    def fun(pair):
        t,E=pair
        a,b,e,h,lam,B,q=parameters(L,t,E,np)
        result=np.zeros(2)
        for sig,d,count in [(-1,a,4),(1,b,2)]:
            for upper in [False,True]:
                if not upper:
                    ds=np.arcsinh(d/2)/2
                    s=ds*(1+nodes)
                    x=sig*np.sinh(s)
                    jac=np.cosh(s)
                    u,v=1+x/a,1-x/b
                elif sig<0:
                    ds=1/np.sqrt(8)
                    s=ds*(1+nodes)
                    u=s*s
                    x=-a*(1-u)
                    jac=2*a*s
                    v=1-x/b
                else:
                    ds=np.arcsinh(np.sqrt(.5/e))/2
                    s=ds*(1+nodes)
                    v=e*np.sinh(s)**2
                    x=b*(1-v)
                    jac=b*e*np.sinh(2*s)
                    u=1+x/a
                D=(h*h-B*B)*u*v*(v*(1+q*x/b)+e*x/b)
                w=weights*count*ds*jac/np.sqrt(D)
                result+=np.array([w.dot(x*(h+lam*x)/b**2),w.dot((x+B)/(1+x*x))])
        return result
    sol=root(fun,guess,tol=1.e-11)
    if np.linalg.norm(sol.fun)>1.e-9 or min(sol.x)<0:
        raise ValueError(str(sol))
    return sol.x

def check(L,pair,order):
    t,E=map(mp.mpf,pair)
    a,b,e,h,lam,B,_=parameters(L,t,E,mp)
    nodes,weights=mp.gauss_quadrature(order,"legendre")
    S=X=Z=deficit=mp.mpf(0)
    # Direct integration in x with Delta from (4), no moment subtraction.
    for sig,d,count in [(-1,a,4),(1,b,2)]:
        for upper in [False,True]:
            if not upper:
                end=mp.asinh(d/2)
            elif sig<0:
                end=1/mp.sqrt(2)
            else:
                end=mp.asinh(mp.sqrt(1/(2*e)))
            N=int(mp.ceil(end))
            ds=end/(2*N)
            for i in range(N):
                for node,wt in zip(nodes,weights):
                    u=(node+1+2*i)*ds
                    if not upper:
                        x=sig*mp.sinh(u)
                        jac=mp.cosh(u)
                    elif sig<0:
                        x=-a*(1-u*u)
                        jac=2*a*u
                    else:
                        x=b*(1-e*mp.sinh(u)**2)
                        jac=b*e*mp.sinh(2*u)
                    r=h+lam*x
                    D=(1+x*x)*r*r-(x+B)**2
                    if D<=0 or r<=0:
                        raise ValueError("unphysical sample")
                    w=count*wt*ds*jac/mp.sqrt(D)
                    S+=r*w
                    X+=x*r*w/b**2
                    Z+=(x+B)*w/(1+x*x)
                    deficit+=(r-x*(x+B)/(1+x*x))*w
    return X,Z,S/b-8*t,4*t-L-2*mp.log(4*t),E-L,b*(deficit-3*mp.pi)-4*t

for L in (8,16,32,64):
    pair=fit(L,[(L+2*np.log(L)-1)/4,L+2-np.log(4)])
    mp.dps=100+2*L
    p=check(L,pair,24)
    q=check(L,pair,36)
    print("L",L,"t",repr(float(pair[0])),"E",repr(float(pair[1])))
    print("max order difference", mp.nstr(max(abs(x-y) for x,y in zip(p,q)),6))
    print("x moment / b^2 and eta residual", *[mp.nstr(x,6) for x in q[:2]])
    print("S/b-8t, 4t-L-2log(4t), E-L, b(deficit-3pi)-4t",
          *[mp.nstr(x,12) for x in q[2:]],flush=True)
    if max(abs(x) for x in q[:2])>1.e-9 or max(abs(x-y) for x,y in zip(p,q))>1.e-6:
        raise ValueError("fit or quadrature mismatch")
