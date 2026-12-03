"""Exact multiscale procedural memory. Independent Fredkin simulator, not Aquarius runtime."""
import json, random, time, hashlib
from pathlib import Path
from phase1 import N,W
from phase3 import Builder, const, distance, test_case
import phase4 as p4
ROOT=Path(__file__).parent
SHIFTS=(0,32,256,512,768,1024,1200,1236)
MASK=(1<<32)-1

def word(i,o,s,n=N,b=32):
    x=(i-o)%n
    return (min(x,n-x)>>s)&((1<<b)-1)

def sum_words_before(t,s,b=32):
    """Sum floor(v/2**s) mod 2**b for 0 <= v < t."""
    q,r=divmod(t,1<<s); cycles,k=divmod(q,1<<b); m=1<<b
    return (1<<s)*(cycles*m*(m-1)//2+k*(k-1)//2)+r*k

def prefix(t,n,s,b=32):
    assert 0<=t<=n
    h=n//2+1
    if t<=h:return sum_words_before(t,s,b)
    return sum_words_before(h,s,b)+sum_words_before(n-h+1,s,b)-sum_words_before(n-t+1,s,b)

def range_sum(i,length,o,s,n=N,b=32):
    assert 0<=i<n and 0<=o<n and 0<=length<=n and s>=0 and b>0
    a=(i-o)%n; e=a+length
    return prefix(e,n,s,b)-prefix(a,n,s,b) if e<=n else prefix(n,n,s,b)-prefix(a,n,s,b)+prefix(e-n,n,s,b)

def make_generator(overlay=False):
    regs=p4.regs('read') if overlay else {'i':W,'payload':32}
    regs.update(origin=W,scale=3)
    b=Builder(regs);r=b.regs
    def fn():
        d=distance(b,r['i'],r['origin']); out=[0]*32
        for k,s in enumerate(SHIFTS):
            flag=p4.equal(b,r['scale'],const(k,3))
            out=[b.xor(x,b.AND(flag,y)) for x,y in zip(out,d[s:s+32],strict=True)]
        return out
    b.compute_copy(fn,r['payload']); spec=b.finish()
    if overlay:
        rd=p4.make('read'); oldbase=2+2*sum(map(len,rd['registers'].values())); newbase=b.base
        assert all(spec['registers'][k]==v for k,v in rd['registers'].items())
        def relocate(x):return x+newbase-oldbase if x>=oldbase else x
        spec['gates'] += [tuple(map(relocate,g)) for g in rd['gates']]
        spec['wires']=max(spec['wires'],rd['wires']+newbase-oldbase)
    return spec

def main():
    rng=random.Random(20261205); result={'mode':'independent Fredkin and coordinate-coded simulation, not native Aquarius','N':str(N),'W':W,'shifts':SHIFTS,'operations':{}}
    pairs=[(0,0),(N-1,0),(0,N-1),(0,N//2),(0,N//2+1),(N-1,N-1),(N//2,0),(N//2+1,0)]+[(rng.randrange(N),rng.randrange(N)) for _ in range(6)]
    for overlay in (False,True):
        spec=make_generator(overlay); cases=0;t=time.perf_counter()
        for j,(i,o) in enumerate(pairs):
            for k,s in enumerate(SHIFTS):
                st=dict(i=i,origin=o,scale=k,payload=rng.getrandbits(32))
                if overlay:
                    st.update(p4.bank(rng)); st['hits']=rng.randrange(4);p=i>>p4.S
                    st[f'r{p}_0']=p4.pack(i,rng.getrandbits(32),j%3!=0)
                    st[f'r{p}_1']=p4.pack(i,rng.getrandbits(32),j%3==2)
                expected=dict(st,payload=st['payload']^word(i,o,s))
                if overlay:expected=p4.ref('read',expected)
                for coord in (False,True):test_case(spec,st,expected,coord);cases+=1
        name='overlay' if overlay else 'generator'; raw=json.dumps(spec,separators=(',',':')).encode();(ROOT/f'{name}.json').write_bytes(raw)
        result['operations'][name]={'gates':len(spec['gates']),'rails':spec['wires'],'round_trips':cases,'seconds':round(time.perf_counter()-t,3),'sha256':hashlib.sha256(raw).hexdigest()};print(name,result['operations'][name],flush=True)
    small=0
    for n in range(3,19):
        for b in (1,2,3):
            for s in (0,1,2,3):
                for a in range(n):
                    acc=0
                    for length in range(n+1):
                        assert range_sum(a,length,0,s,n,b)==acc;small+=1
                        acc+=word((a+length)%n,0,s,n,b)
    result['small_exhaustive_range_checks']=small
    full=0
    for s in SHIFTS:
        for j in range(40):
            a=rng.randrange(N);o=rng.randrange(N);length=rng.randrange(129)
            if j<4:a=(o+[0,N-1,N//2,N//2+1][j])%N
            assert range_sum(a,length,o,s)==sum(word((a+x)%N,o,s) for x in range(length));full+=1
            length=rng.randrange(N+1); cut=rng.randrange(length+1); z=range_sum(a,length,o,s)
            assert z==range_sum(a,cut,o,s)+range_sum((a+cut)%N,length-cut,o,s);full+=1
            assert 0<=z<=length*MASK
            assert range_sum(a,N,o,s)==range_sum(0,N,0,s);full+=1
    result['full_width_range_checks']=full
    for n in (3,4,5,16,17,N):
        m=n//2;assert range_sum(0,n,0,0,n,n.bit_length())==m*(m+n%2)
    result['whole_cycle_exact_distance_checks']=6
    a=N-45000;o=0;s=0;length=100000
    t=time.perf_counter();v=sum(word((a+x)%N,o,s) for x in range(length));slow=time.perf_counter()-t
    reps=1000;t=time.perf_counter()
    for _ in range(reps):z=range_sum(a,length,o,s)
    fast=(time.perf_counter()-t)/reps;assert v==z
    result['benchmark']={'arc_length':length,'enumeration_seconds':slow,'formula_seconds':fast,'ratio':slow/fast,'caveat':'host Python exact arithmetic only, no native Aquarius or energy inference'}
    result['example_full_cycle_sums']={str(s):str(range_sum(0,N,0,s)) for s in SHIFTS}
    result['information_bound']={'origin_bits':W,'scale_bits':3,'explicit_table_bits':str(32*N),'descriptor_bits':W+3,'caveat':'fixed algorithm and modulus excluded; only family of generated tables, not arbitrary storage'}
    (ROOT/'receipt.json').write_text(json.dumps(result,indent=2));print(json.dumps({k:v for k,v in result.items() if k not in ('N','example_full_cycle_sums','information_bound')},indent=2),flush=True)
if __name__=='__main__':main()
