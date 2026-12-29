"""Short trip constant. Interval signs followed by an independent quadrature."""
from flint import arb, ctx
from mpmath import mp

ctx.prec = 256
def equation(lam):
    z = lam / 2
    w = (((1-lam)*(1+z))/((1+lam)*(1-z))).sqrt()
    A = arb.pi()+2*w.atan()
    return (2*w/(1+w*w)-lam*A)/(1-lam*lam).sqrt()**3

def coefficient(lam):
    return lam/(4*(1-lam**2/4).sqrt())

def check(a,b):
    if not (0 < a and a < b and b < 1 and equation(a)>0 and equation(b)<0):
        raise ValueError("invalid bracket")

n = 2159835834948137957352666408769217129933
a,b = arb(n)/10**40, arb(n+1)/10**40
check(a,b)
for pair in [(b,a),(a,a),(b,b),(a/2,a),(b,2*b)]:
    try:
        check(*pair)
    except ValueError:
        continue
    raise ValueError("false bracket accepted")
print("Five invalid brackets rejected")
print("lower endpoint and integral", a, equation(a))
print("upper endpoint and integral", b, equation(b))
print("C endpoints", coefficient(a), coefficient(b))
if not (coefficient(a)>arb("0.05431353305") and coefficient(b)<arb("0.05431353306")):
    raise ValueError("C prefix not verified")

mp.dps = 65
def direct(lam):
    return mp.quad(lambda x: mp.cos(x)/(1+lam*mp.cos(x))**2,
                   [mp.pi, 3*mp.pi/2, 2*mp.pi, 5*mp.pi/2+mp.asin(lam/2)])
lam = mp.findroot(direct, (mp.mpf('.2'), mp.mpf('.23')))
if not n < lam*10**40 < n+1:
    raise ValueError("quadrature mismatch")
print("Independent numerical root",lam)
print("Numerical C", lam/(4*mp.sqrt(1-lam*lam/4)))
