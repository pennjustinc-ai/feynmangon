"""Exact rational certificate for the least N meeting the area tolerance."""
from fractions import Fraction as Q
from phase1 import N
S=10**420

def atan_interval(q):
    lo=hi=0;k=0
    while True:
        t=S//((2*k+1)*q**(2*k+1))
        if t==0: # alternating tail has magnitude less than 1/S
            if k%2: lo-=1
            else: hi+=1
            return Q(lo,S),Q(hi,S)
        if k%2: lo-=t+1;hi-=t
        else: lo+=t;hi+=t+1
        k+=1

a,b=atan_interval(5);c,d=atan_interval(239)
lo,hi=16*a-4*d,16*b-4*c
assert 3<lo<hi<4

def error_bounds(n):
    # x - sin(x) is bounded between x^3/6-x^5/120 and x^3/6.
    # Separate interval endpoints conservatively; no floating arithmetic.
    return lo**3/(6*n*n)-hi**5/(120*n**4),hi**3/(6*n*n)
tol=Q(1,2*10**762)
assert error_bounds(N)[1]<tol<error_bounds(N-1)[0]
# Area increases with n >= 3: derivative sin(x)-x cos(x)>0,
# since its derivative wrt x is x sin(x)>0 on (0, pi/3].
print('Exact rational certificate PASS: N qualifies and N-1 does not; monotonicity establishes minimality.')
