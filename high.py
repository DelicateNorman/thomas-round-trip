from mpmath import mp as m
import gmpy2 as g
def run(L,step):
    g.get_context().precision=int((7*L+260)*1.5)
    m.prec=g.get_context().precision
    b=m.exp(L)
    def num(x):
        return g.mpfr(str(x))
    def rec(t,E):
        a=t*b
        def params(mu):
            B=mu/b
            rb=(b+B)/m.sqrt(1+b*b)
            ra=(a-B)/m.sqrt(1+a*a)
            lam=(rb-ra)/(b+a)
            h=rb-lam*b
            e=-2*b*(b*rb**2+(1+b*b)*rb*lam-(b+B))/((1+1/t)*(h*h-B*B))
            return h,lam,B,e
        mu=m.findroot(lambda x:params(x)[-1]-m.exp(-E),1)
        return (a,b,*params(mu)[:-1])
    nodes=[]
    for j in range(-(2*L+95)*step,(3*L+180)*step):
        ex=g.exp(g.mpfr(j)/step)
        nodes.append((ex/(1+ex),ex/(1+ex)**2/step))
    def integrals(t,E):
        a,bb,h,lam,B=map(num,rec(t,E))
        S=Y=Z=Om=g.mpfr(0)
        for D,sign,factor in [(a,-1,4),(bb,1,2)]:
            for u,weight in nodes:
                x=sign*D*u
                r=h+lam*x
                delta=(1+x*x)*r*r-(x+B)**2
                dt=weight*D*factor/g.sqrt(delta)
                dEta=dt*(x+B)/(1+x*x)
                S+=r*dt
                Z+=dEta
                Y+=x*r*dt
                Om+=x*dEta
        return [m.mpf(str(x)) for x in (Y/bb**2,Z,S,Om)]
    t0=(L+2*m.log(L)-1)/4
    E0=L+2-m.log(4)
    t,E=t0,E0
    for j in range(7):
        F=m.matrix(integrals(t,E)[:2])
        if max(abs(x) for x in F)< m.mpf('1e-35'):break
        h=m.mpf('1e-35')
        c1=(m.matrix(integrals(t+h,E)[:2])-F)/h
        c2=(m.matrix(integrals(t,E+h)[:2])-F)/h
        d=m.lu_solve(m.matrix([[c1[0],c2[0]],[c1[1],c2[1]]]),F)
        t-=d[0]
        E-=d[1]
    Y,Z,S,Om=integrals(t,E)
    print(L,step,'t E',*(m.nstr(x,17) for x in [t,E]),'resid',m.nstr(max(abs(Y),abs(Z)),4),'corrections',*(m.nstr(x,14) for x in [E-E0,4*t-L-2*m.log(4*t)+1,S/b-8*t-2,b*(S-Om-3*m.pi)-4*t+5,m.sqrt((S-Om-3*m.pi)*S/2)-m.log(S)-m.log(m.log(S))+m.log(2)+3]),flush=True)
for L in (8,24,60,120):
 for h in (int(L/9.86)+5,int(L/9.86)+8):run(L,h)
