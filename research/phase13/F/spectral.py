"""Exact spectral certificates for Phase 13D. Standard library only."""
from math import gcd
from fractions import Fraction
from phase1 import N

M=1<<32

def dist(i,n): return min(i%n,(-i)%n)
def field(i,n,q,m=M): return (dist(i,n)//q)%m

def unwrapped_zero_count(n,q):
    assert n%2==0 and q>0
    m=n//(2*q)
    assert m>0
    a,b,c=gcd(n,m*q),gcd(n,q),gcd(n,(m+1)*q-1)
    # root sets A\B and C\{1}; B and C intersect only at 1
    return a-b+c-gcd(a,c)

def difference_fold(n,q,modulus,d):
    """Fold (1-z)F(z) modulo z^d-1, d divides n. No n-length loop."""
    assert n%2==0 and n%d==0 and q>0 and modulus>1
    a=[0]*d; m=n//(2*q)
    for weight,step,count in ((1,q,m),(-modulus,q*modulus,m//modulus)):
        p=d//gcd(d,step); cycles,tail=divmod(count,p)
        for j in range(1,p+1):
            w=weight*(cycles+(j<=tail))
            a[(j*step)%d]+=w; a[(1-j*step)%d]-=w
    return a

def cyclotomic_5pow2(j):
    assert j>=0
    step=1 if j==0 else 1<<(j-1)
    p=[0]*(4*step+1)
    for i in range(5):p[i*step]=1 if j==0 or i%2==0 else -1
    return p

def trim(a):
    while a and not a[-1]:a.pop()
    return a

def remainder(a,b):
    a=trim(list(a)); assert b and b[-1]==1
    while len(a)>=len(b):
        k=len(a)-len(b); c=a[-1]
        for j,x in enumerate(b):a[k+j]-=c*x
        trim(a)
    return a

def gcd_poly(a,b):
    a=trim(list(map(Fraction,a)));b=trim(list(map(Fraction,b)))
    while b:
        lead=b[-1];b=[x/lead for x in b]
        a,b=b,remainder(a,b)
    return [x/a[-1] for x in a] if a else []

def exact_small_rank(n,q,modulus):
    p=[field(i,n,q,modulus) for i in range(n)]; cyc=[-1]+[0]*(n-1)+[1]
    return n-(len(gcd_poly(p,cyc))-1)

def sparse_rank(addresses,g=256,p=5):
    groups={}
    for a in addresses:
        r=a%(g*p);groups.setdefault(r%g,set()).add(r)
    return sum(min(p-1,len(v)) for v in groups.values())

def projector_entry(a,b,n,g=256,p=5):
    """Entry of missing-mode orthogonal projector on R^n."""
    assert n%(g*p)==0
    return Fraction(p*int((a-b)%(g*p)==0)-int((a-b)%g==0),n//g)

def certificate():
    h=N//2;q=1<<1236;m=h//q;v=1<<256;l=h//v
    a,b,c=gcd(N,m*q),gcd(N,q),gcd(N,(m+1)*q-1)
    assert N%2==0 and m==1358499695 and 0<m<M
    assert (a,b,c)==(1280,256,5) and a%c==0
    assert l%5==3 and (l//M)%5==0 and v%5==1 and gcd(a,v+1)==1
    assert unwrapped_zero_count(N,q)==1024
    checks=[]
    for j in range(9):
        d=5<<j;phi=cyclotomic_5pow2(j)
        rtop=remainder(difference_fold(N,q,M,d),phi)
        rlow=remainder(difference_fold(N,v,M,d),phi)
        assert not rtop and rlow
        checks.append({'order':d,'degree':len(phi)-1,'top_remainder':rtop,'scale256_remainder':rlow})
    assert sum(c['degree'] for c in checks)==1024
    return {'N':str(N),'address_bits':N.bit_length(),'top_scale':1236,'top_max_value':m,'top_gcds':[a,b,c], 'top_rank':str(N-1024),'missing_modes':1024,'second_scale':256,'second_jump_count_mod5':l%5,'second_wrap_count_mod5':l//M%5,'gcd_q_plus_1_1280':gcd(a,v+1),'combined_rank':str(N),'cyclotomic_checks':checks}
