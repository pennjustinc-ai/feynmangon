"""Exact correlations on cyclic distance fields with finite additive corrections."""
from phase1 import N

def d(n,i,j):
    t=(i-j)%n
    return min(t,n-t)

def correlation(n,a,b):
    assert n>=3
    h,p=divmod(n,2); k=d(n,a,b)
    c0=h*(h+1)*(2*h+1)//3-(1-p)*h*h
    return c0-h*k*k-p*k*(k-1)//2+2*k*(k*k-1)//3

def arc_product(n,start,length,a,b):
    """Independent baseline: split at corners and sum affine products."""
    assert n>=3 and 0<=length<=n
    if not length:return 0
    h=n//2; cuts={0,length}
    for o in (a,b):
        for x in (o,o+h,o+h+1):
            t=(x-start)%n
            if 0<t<length:cuts.add(t)
    cuts=sorted(cuts); total=0
    for l,r in zip(cuts,cuts[1:]):
        m=r-l;x=d(n,start+l,a);y=d(n,start+l,b)
        u=d(n,start+l+1,a)-x if m>1 else 0
        v=d(n,start+l+1,b)-y if m>1 else 0
        total+=m*x*y+(x*v+y*u)*m*(m-1)//2+u*v*m*(m-1)*(2*m-1)//6
    return total

def corrected(n,a,b,A,B):
    assert all(0<=i<n for i in A) and all(0<=i<n for i in B)
    return (correlation(n,a,b)+sum(v*d(n,i,b) for i,v in A.items())
            +sum(v*d(n,i,a) for i,v in B.items())
            +sum(v*B.get(i,0) for i,v in A.items()))

def reversible_xor(n,a,b,A,B,out,width):
    """Logical involution, not a gate-level implementation."""
    assert width>0 and 0<=out<1<<width
    return out ^ (corrected(n,a,b,A,B) % (1<<width))
