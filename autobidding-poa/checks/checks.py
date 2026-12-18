"""Audit selected autobidding identities and certify the n=3 numerical optimum.
Python 3.10+; standard library only. Run with python3 checks.py.
All checks use rational arithmetic; displayed decimal endpoints round outward.
The references to sections are to the included manuscript.
"""
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise RuntimeError("Please run without -O so the checks are enabled.")


def exp_bounds(t, n=34):
    """For 0 <= t <= 3 enclose e**t by Taylor and a geometric tail."""
    assert 0 <= t <= 3
    term = acc = Q(1)
    for j in range(1, n+1):
        term *= t / j
        acc += term
    tail = term * t / (n + 1) / (1 - t / (n + 2))
    return acc, acc + tail


def sign_bounds(z, k=2):
    """Enclose k*z*exp(1+(1+exp(z))*z)-1, an increasing function of z."""
    lo, hi = exp_bounds(z)
    a = exp_bounds(1 + (1+lo)*z)[0]
    b = exp_bounds(1 + (1+hi)*z)[1]
    return k*z*a-1, k*z*b-1


def print_interval(name, bounds, digits=18):
    scale = 10**digits
    a, b = bounds
    def outward(q, upper=False):
        v = q*scale
        v = -(-v.numerator // v.denominator) if upper else v.numerator // v.denominator
        return f"{v//scale}.{v%scale:0{digits}d}"
    print(f"{name}: {outward(a)} < {name} < {outward(b, True)}")


def certify_three():
    lo = Q("0.137053293452138625891720")
    hi = lo + Q(1,10**24)
    assert sign_bounds(lo)[1] < 0 < sign_bounds(hi)[0]
    c0, c1 = exp_bounds(lo)[0], exp_bounds(hi)[1]
    r = c0 + 1/hi, c1 + 1/lo
    u = 1 + 1/c1, 1 + 1/c0
    assert Q("8.443321005546816") < r[0] < r[1] < Q("8.443321005546817")
    assert Q("1.871923757066856") < u[0] < u[1] < Q("1.871923757066857")
    print("Rational enclosures for three bidders, optimized undominated profile:")
    for key, bounds in [('z', (lo,hi)), ('c',(c0,c1)), ('r',r), ('U',u)]:
        print_interval(key,bounds)


def audit_slack():
    checks = 0
    for r, t, d, bid in product((Q(1,5),Q(1,2),Q(1),Q(2),Q(7),Q(101)),
                                (Q(j,12) for j in range(12)),
                                (Q(j,13) for j in range(1,80)),
                                (Q(1,7),Q(1),Q(19))):
        a = 1/r
        mu = t/(1+a)
        x = 1/(1+d)
        p = bid*x
        v = mu*bid*(1+a/(1-x))
        D = 1-(1+a)*mu
        f = a*mu/D
        slack = x*v-p
        assert slack == p*D*(f/d-1)
        assert f*slack-d*slack == p*D*(d-f)**2/d >= 0
        assert x*v+f*slack == p*(mu+(1+f)*a*mu/d) >= 0
        checks += 1
    print(f"Checked the slack identities at {checks:,} rational tuples.")


def audit_tie():
    for n in range(2,101):
        opt = 1 + Q(n-1,n)
        assert opt == 2-Q(1,n)
        eps = Q(1,n*n)
        x = Q(1,n)
        paid = x
        private = x*(1-eps)
        assert eps*x + private == paid
        assert 1+(n-1)*private == opt-(n-1)*eps*x
    x, v = Q(1,3), Q(7,4)
    assert v == 1 + Q(1,2)/(1-x)
    assert 1-x*v == Q(5,12)
    assert v + 1 - x*v == Q(13,6) > Q(5,3)
    print("Checked tie witnesses for n=2,...,100 and the 13/6 example.")


def audit_two_branches():
    # At r=1, the lower branch has y0^3=k(1+y0). Bracket it exactly.
    for k in (1,2,3,7,11):
        r = 1
        c_lo, c_hi = Q(0), Q(1)
        for _ in range(80):
            z = (c_lo+c_hi)/2
            if k*z*z+z > 1: c_hi = z
            else: c_lo = z
        assert k*c_hi**2 < 1  # cy* = k c^(r+1)
        lo, hi = Q(1), Q(k+2)
        for _ in range(80):
            y = (lo+hi)/2
            if y**3 > k*(1+y): hi = y
            else: lo = y
        def cost(y): return y*(1+y*y/k)/(1+2*y)
        assert cost(lo)<=1<=cost(hi)
        assert lo>k*c_hi
    # A first-branch case with c=1,r=k+1,y*=k.
    for k in range(1,30):
        r=k+1
        y=Q(k)
        h=1+(1+y)/(r*y)
        s=Q(1)
        assert (1+s*y)/h==k
        assert (1+s*y-h)/(1+y)>=0
        assert 1+y*h/(1+s*y)==2
    print("Checked both undominated branches on rational brackets and exact boundary cases.")


def audit_positive():
    print("Strictly positive three-bidder equilibrium witnesses (r=2):")
    old=Q(1)
    for j in (1,2,3,4,6):
        d=Q(1,10**j)
        bids=[[Q(1),Q(1),Q(1)], [d*d,d,d*d], [d*d,d*d,d]]
        shares=[[b*b/sum(t*t for t in row) for b in row] for row in bids]
        W=Q(0)
        values=[[],[],[]]
        for i in range(3):
            x=[row[i] for row in shares]
            b=[row[i] for row in bids]
            p=sum(a*t for a,t in zip(x,b))
            pm=[t*(1+Q(1,2)/(1-a)) for a,t in zip(x,b)]
            mu=p/sum(a*t for a,t in zip(x,pm))
            v=[mu*t for t in pm]
            assert 0 < mu < 1 and min(v)>0
            assert sum(a*h for a,h in zip(x,v))==p
            W+=p
            for h,row in zip(v,values): row.append(h)
        ratio=sum(max(row) for row in values)/W
        assert old < ratio < Q(5,3)
        old=ratio
        print_interval("ratio at eta=1e-"+str(j), (ratio,ratio), digits=12)
    assert Q(5,3)-old < Q(1,100000)


if __name__ == "__main__":
    certify_three()
    audit_slack()
    audit_tie()
    audit_two_branches()
    audit_positive()
    print("All checks passed. The universal proofs are analytic, not a finite extrapolation.")

