"""Exact cyclic range sum compiled to Fredkin gates, fixed scale per circuit.
Independent binary/coordinate-code simulator; not Aquarius native execution."""
import hashlib, json, random, time, struct
from pathlib import Path
from phase1 import N,W
from phase3 import Builder,const,test_case
from phase5 import SHIFTS,range_sum,sum_words_before
ROOT=Path(__file__).parent

def pad(xs,w):return (xs+[0]*w)[:w]
def add(b,x,y,w):return b.add(pad(x,w),pad(y,w))[0]
def sub(b,x,y,w):return b.sub(pad(x,w),pad(y,w))[0]
def mul(b,x,y,w):
    cols=[[] for _ in range(w)]
    for i,a in enumerate(x):
        for j,c in enumerate(y[:max(0,w-i)]):
            z=b.AND(a,c)
            if z:cols[i+j].append(z)
    for i,col in enumerate(cols):
        while len(col)>2:
            a,c,d=col.pop(),col.pop(),col.pop();p=b.xor(a,c)
            col.append(b.xor(p,d))
            if i+1<w:cols[i+1].append(b.xor(b.AND(a,c),b.AND(p,d)))
    return add(b,[c[0] if c else 0 for c in cols],[c[1] if len(c)>1 else 0 for c in cols],w)

def A(b,t,s,m,z):
    # q=c*2^m+k, t=q*2^s+r. A = c*(2^(2m-1)-2^(m-1))*2^s + k(k-1)/2*2^s + rk.
    k=pad(t[s:s+m],m);c=t[s+m:];r=t[:s]
    cyc=sub(b,[0]*(s+2*m-1)+c,[0]*(s+m-1)+c,z)
    km1=sub(b,k,const(1,m),m)
    tri=mul(b,k,km1,2*m)[1:]
    tail=add(b,[0]*s+tri,mul(b,r,k,z),z)
    return add(b,cyc,tail,z)

def prefix(b,t,n,w,s,m,z):
    h=n//2+1
    _,low=b.sub(const(h,w),t)
    reflected=sub(b,const(n+1,w),t,w)
    u=b.choose(low,t,reflected)
    v=A(b,u,s,m,z)
    C=sum_words_before(h,s,m)+sum_words_before(n-h+1,s,m)
    return b.choose(low,v,sub(b,const(C,z),v,z))

def make(n,s,m=32):
    w=n.bit_length();z=w+m
    assert 0<=s<=w and m>=1
    b=Builder({'i':w,'o':w,'length':w,'out':z});r=b.regs
    def fn():
        a,ok=b.sub(r['i'],r['o']);a=b.choose(ok,a,add(b,a,const(n,w),w))
        e,carry=b.add(a,r['length']);e=e+[carry]
        reduced,wrap=b.sub(e,const(n,w+1));e=b.choose(wrap,reduced[:w],e[:w])
        pa=prefix(b,a,n,w,s,m,z);pe=prefix(b,e,n,w,s,m,z)
        total=range_sum(0,n,0,s,n,m)
        correction=[wrap if bit else 0 for bit in const(total,z)]
        return add(b,sub(b,pe,pa,z),correction,z)
    b.compute_copy(fn,r['out']);spec=b.finish();spec.update(modulus=str(n),width=w,scale=s,word_bits=m,output_bits=z)
    return spec

def digest(spec):
    h=hashlib.sha256();h.update(json.dumps({k:v for k,v in spec.items() if k!='gates'},sort_keys=True).encode())
    for c,a,b in spec['gates']:h.update(struct.pack('<III',c,a,b))
    return h.hexdigest()

def check(spec,i,o,L,y,coord):
    n=int(spec['modulus']);s=spec['scale'];m=spec['word_bits']
    st={'i':i,'o':o,'length':L,'out':y};expect=dict(st,out=y^range_sum(i,L,o,s,n,m))
    test_case(spec,st,expect,coord)

def main():
    rng=random.Random(602);rec={'mode':'independent Fredkin binary and coordinate-code simulation','modulus':str(N),'width':W,'operations':{},'small_exhaustive_round_trips':0}
    for n in (3,4,5,7,8,11):
        for s in range(min(3,n.bit_length())+1):
            spec=make(n,s,3)
            for i in range(n):
                for o in range(n):
                    for L in range(n+1):
                        y=rng.getrandbits(spec['output_bits']);check(spec,i,o,L,y,False);rec['small_exhaustive_round_trips']+=1
    print('small',rec['small_exhaustive_round_trips'],flush=True)
    for s in SHIFTS:
        t=time.perf_counter();spec=make(N,s);build=time.perf_counter()-t;z=spec['output_bits']
        cases=[(0,0,0),(0,0,N),(N-1,0,1),(N-1,0,2),(N//2,0,2),(N//2+1,0,N//2),(0,N-1,N-1),(N-1,N-1,N)]
        cases += [(rng.randrange(N),rng.randrange(N),rng.randrange(N+1)) for _ in range(4)]
        start=time.perf_counter()
        for i,o,L in cases:
            y=rng.getrandbits(z)
            for coord in (False,True):check(spec,i,o,L,y,coord)
        info={'gates':len(spec['gates']),'rails':spec['wires'],'output_bits':z,'round_trips':2*len(cases),'build_seconds':build,'test_seconds':time.perf_counter()-start,'sha256_canonical_metadata_and_le_triples':digest(spec),'whole_cycle_sum':str(range_sum(0,N,0,s))}
        rec['operations'][str(s)]=info;print('scale',s,{k:v for k,v in info.items() if k!='whole_cycle_sum'},flush=True)
        del spec
    rec['full_width_round_trips']=sum(v['round_trips'] for v in rec['operations'].values());(ROOT/'receipt.json').write_text(json.dumps(rec,indent=2));print('complete',rec['full_width_round_trips'],flush=True)
if __name__=='__main__':main()
