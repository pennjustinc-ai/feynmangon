"""Exact quantized cyclic field correlation, two integer algorithms."""
from correlation import d
from phase1 import N
SHIFTS=(0,32,256,512,768,1024,1200,1236)
def word(n,i,o,s,b=32):return (d(n,i,o)>>s)&((1<<b)-1)
def ones(x,j):
    h=1<<j;q,r=divmod(x,2*h);return q*h+max(0,r-h)
def prefix(x,j,k,delta):
    h=1<<k;q,r=divmod(x,2*h);base=ones(h+delta,j)
    return q*(ones(2*h+delta,j)-base)+(ones(r+delta,j)-base if r>h else 0)
def pair(m,A,j,B,k):
    if j>k:A,B,j,k=B,A,k,j
    return prefix(B+m,j,k,A-B)-prefix(B,j,k,A-B)
def affine(m,u,e,v,f,s,t,b=32,c=32):
    A=u if e==1 else -u-1;B=v if f==1 else -v-1
    aa=[ones(A+m,j)-ones(A,j) for j in range(s,s+b)];bb=[ones(B+m,k)-ones(B,k) for k in range(t,t+c)]
    total=0
    for j in range(b):
        for k in range(c):
            p=pair(m,A,s+j,B,t+k)
            if e==f==-1:p=m-aa[j]-bb[k]+p
            elif e==-1:p=bb[k]-p
            elif f==-1:p=aa[j]-p
            total+=p<<(j+k)
    return total

def dp(m,u,e,v,f,s,t,b=32,c=32):
    """Independent carry/borrow digit DP, retaining count, sums and product moment."""
    if not m:return 0
    A=u if e==1 else -u-1;B=v if f==1 else -v-1
    states={(0,0,0):(1,0,0,0)}
    for j in range(max(m.bit_length(),s+b,t+c)):
        aa=(A>>j)&1;bb=(B>>j)&1;lim=(m>>j)&1
        wa=1<<(j-s) if s<=j<s+b else 0;wb=1<<(j-t) if t<=j<t+c else 0
        new={}
        for (ca,cb,borrow),(num,sa,sb,p) in states.items():
            for x in (0,1):
                a=x+aa+ca;z=x+bb+cb;key=(a>>1,z>>1,int(x<lim+borrow))
                da=wa*((a&1)^(e==-1));db=wb*((z&1)^(f==-1));q,qa,qb,qp=new.get(key,(0,0,0,0))
                new[key]=(q+num,qa+sa+num*da,qb+sb+num*db,qp+p+da*sb+db*sa+num*da*db)
        states=new
    assert sum(v[0] for k,v in states.items() if k[2])==m
    return sum(v[3] for k,v in states.items() if k[2])

def segments(n,start,L,a,b):
    assert n>=3 and 0<=start<n and 0<=L<=n and 0<=a<n and 0<=b<n
    h=n//2;cuts={0,L}
    for o in (a,b):
        for z in (o,o+h,o+h+1):
            x=(z-start)%n
            if 0<x<L:cuts.add(x)
    cuts=sorted(cuts)
    for l,r in zip(cuts,cuts[1:]):
        u=d(n,start+l,a);v=d(n,start+l,b);m=r-l
        e=d(n,start+l+1,a)-u if m>1 else 1;f=d(n,start+l+1,b)-v if m>1 else 1
        assert e in (-1,1) and f in (-1,1)
        yield m,u,e,v,f

def arc(n,start,L,a,b,s,t,wa=32,wb=32,method=affine):
    assert min(s,t)>=0 and min(wa,wb)>0
    return sum(method(m,u,e,v,f,s,t,wa,wb) for m,u,e,v,f in segments(n,start,L,a,b))
def corrected(n,start,L,a,b,s,t,A,B,wa=32,wb=32,method=affine):
    assert all(0<=i<n and 0<=v<1<<wa for i,v in A.items())
    assert all(0<=i<n and 0<=v<1<<wb for i,v in B.items())
    result=arc(n,start,L,a,b,s,t,wa,wb,method)
    for i in A.keys()|B.keys():
        if (i-start)%n<L:
            x=word(n,i,a,s,wa);y=word(n,i,b,t,wb);result+=(x^A.get(i,0))*(y^B.get(i,0))-x*y
    return result
def reversible(n,start,L,a,b,s,t,A,B,out,wa=32,wb=32):
    assert 0<=out<1<<(n.bit_length()+wa+wb)
    return out^corrected(n,start,L,a,b,s,t,A,B,wa,wb)
