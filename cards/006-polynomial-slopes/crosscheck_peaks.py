"""Independently check the quadratic peaks by bracketing phase critical points."""

from collections import Counter
from decimal import Decimal as Dec, localcontext
from fractions import Fraction as F
from math import factorial, gcd, pi, tan

B, M = 10**24, 2**44
P = 3141592653589793238462643
bounds = {1:(69314,69316), 3:(56335,56337), 4:(61396,61399),
          5:(52359,52361), 7:(46137,46140), 8:(49385,49387),
          12:(45631,45633), 16:(47311,47314)}

def atan_interval(d):
    lo = sum((-1)**i * F(1, (2*i+1)*d**(2*i+1)) for i in range(50))
    return lo, lo + F(1, 101*d**101)

a, b = atan_interval(2), atan_interval(3)
assert F(P,B) < 4*(a[0]+b[0]) < 4*(a[1]+b[1]) < F(P+1,B)
assert F(P+1, 2*B) < F(8,5)
for n in (36, 37):
    assert B * F(8,5)**n / factorial(n) < 1

def folded_sincos(v, d):
    x = P*v//d
    x2 = x*x
    s, c = x, B
    st, ct = s, c
    for k in range(1,18):
        st = st*x2//(B*B*(2*k)*(2*k+1))
        ct = ct*x2//(B*B*(2*k-1)*(2*k))
        sign = (-1)**k
        s += sign*st
        c += sign*ct
    return max(0,s-40), min(B,s+40), c-40, c+40

def at(q, hist, i):
    d = q*M
    for r, w in hist:
        v = (i*q+r*M) % d
        sl, sh, cl, ch = folded_sincos(min(v,d-v),d)
        if 2*v > d:
            cl, ch = -ch, -cl
        yield v, w, sl, sh, cl, ch

def cot_bound(q, hist, i):
    lo = hi = 0
    for _, w, sl, sh, cl, ch in at(q,hist,i):
        assert sl > 0
        lo += w * (cl*B//(sh if cl >= 0 else sl))
        hi -= w * (-ch*B//(sl if ch >= 0 else sh))
    return lo, hi

def max_bracket(q, hist, left, right):
    l, h = left/q, right/q
    for _ in range(44):
        mid = (l+h)/2
        if sum(w/tan(pi*((mid+r/q)%1)) for r,w in hist) > 0:
            l = mid
        else:
            h = mid
    i = round(M*(l+h)/2)
    il, ih = i-8, i+8
    assert left*M < il*q < ih*q < right*M
    assert cot_bound(q,hist,il)[0] > 0 > cot_bound(q,hist,ih)[1]
    lb = ub = 1
    d = q*M
    for v, w, sl, _, _, _ in at(q,hist,il):
        vh = v+(ih-il)*q
        assert vh < d
        v_max = min(vh,d-v) if not 2*v <= d <= 2*vh else None
        s_max = B if v_max is None else folded_sincos(v_max,d)[1]
        lb *= (2*sl)**w
        ub *= (2*s_max)**w
    return lb, ub

def period(q, hist):
    zeros = sorted((-r)%q for r,_ in hist)+[q]
    pairs = [max_bracket(q,hist,l,r) for l,r in zip(zeros,zeros[1:])]
    return max(x for x,_ in pairs), max(y for _,y in pairs), len(pairs)

def peak(q, value):
    return Dec(value).ln()/q - Dec(B).ln()

def scaled_exp(q, level, upper):
    x = (Dec(q)*level).exp()
    return (x.next_plus() if upper else x.next_minus()).scaleb(24*q)

with localcontext() as ctx:
    ctx.prec = 52
    groups = gaps = numerators = 0
    inactive, high = [], {}
    for q in range(1,128):
        cache, data = {}, {}
        for a in range(q):
            if gcd(a,q) != 1:
                continue
            hist = tuple(sorted(Counter(a*j*j%q for j in range(q)).items()))
            rev = tuple(sorted(((-r)%q,w) for r,w in hist))
            key = min(hist,rev)
            if key not in cache:
                cache[key] = period(q,key)
                gaps += cache[key][2]
            data[a] = cache[key][:2]
        groups += len(cache)
        numerators += len(data)
        lo = max(x for x,_ in data.values())
        hi = max(y for _,y in data.values())
        assert peak(q,hi)-peak(q,lo) < Dec("1e-9")
        if q in bounds:
            low, up = (Dec(t)/100000 for t in bounds[q])
            assert lo > scaled_exp(q,low,True)
            assert hi < scaled_exp(q,up,False)
            high[q] = peak(q,lo)
            winners = [a for a,(_,y) in data.items() if y >= lo]
            print(f"{q:3}  {high[q]:.11f}  {winners}")
        else:
            assert hi < scaled_exp(q,Dec(".45"),False)
            inactive.append((peak(q,hi),q))
        if q == 5:
            low5 = peak(q,data[2][0])
            assert data[2][0] > scaled_exp(q,Dec(".39275"),True)
    print(f"{numerators=}, {groups=}, {gaps=}")
    print("Nearest inactive:", [(str(round(p,11)),q) for p,q in sorted(inactive,reverse=True)[:4]])
    print(f"q=5 low and mean: {low5:.11f} {(high[5]+low5)/2:.11f}")
    t = sum(p*sum(gcd(a,q)==1 for a in range(q)) for q,p in high.items() if q!=12)
    print(f"Budgets: {(t-27*Dec('.458'))/2:.11f} {(t-27*high[12])/2:.11f} {(t+4*high[12]-31*Dec('.45'))/2:.11f}")
