"""Phase 4: reversible prefix-sharded sparse memory and exact cyclic shell queries.
Reference Fredkin simulator; no native Aquarius execution.
"""
import json, random, time, hashlib
from pathlib import Path
from phase1 import N,W
from phase3 import Builder, const, initial, run, test_case
ROOT=Path(__file__).parent
P=3; S=W-P; SHARDS=((N-1)>>S)+1; LANES=2; B=32; MASK=(1<<S)-1

def region(p,d):
    assert 0<=d<=W and 0<=p<1<<d
    return min(N,p<<(W-d)),min(N,(p+1)<<(W-d))

def shell(center,r):
    """Disjoint half-open intervals at distance <=r, clipped cyclically."""
    assert 0<=center<N and r>=0
    if r>=N//2:return [(0,N)]
    lo=(center-r)%N; hi=(center+r)%N
    return [(lo,hi+1)] if lo<=hi else [(0,hi+1),(lo,N)]

def equal(b,a,c):
    t=1
    for x,y in zip(a,c,strict=True):t=b.AND(t,b.xor(x,y)^1)
    return t

def flags(b,i):
    # Shared prefix DAG, high bit first.
    cur={0:1}
    for bit in reversed(i[S:]):
        cur={2*p+k:b.AND(v,bit if k else bit^1) for p,v in cur.items() for k in (0,1)}
    return cur

def regs(op):
    r={'i':W,'payload':B,'hits':LANES,'free':LANES,'lane':1,'incoming':S+B+1}
    r.update({f'r{p}_{l}':S+B+1 for p in range(SHARDS) for l in range(LANES)})
    return r

def make(op,hier=True):
    b=Builder(regs(op)); r=b.regs;i=r['i']; inc=r['incoming']
    start=len(b.g); ptr=b.next
    f=flags(b,i) if hier else {}
    end=len(b.g)
    for p in range(SHARDS):
        for l in range(LANES):
            record=r[f'r{p}_{l}']; key=record[:S]; data=record[S:S+B]; valid=record[-1]
            a=len(b.g); q=b.next
            prefix=f[p] if hier else equal(b,i[S:],const(p,P))
            if op=='read': cond=b.AND(prefix,b.AND(valid,equal(b,key,i[:S])))
            elif op=='free':cond=b.AND(prefix,valid^1)
            elif op=='exchange':cond=b.AND(prefix,r['lane'][0] if l else r['lane'][0]^1)
            else:raise ValueError(op)
            z=len(b.g)
            if op=='read':
                b.flip(r['hits'][l],cond)
                for x,y in zip(data,r['payload']):
                    st=len(b.g);old=b.next;t=b.AND(cond,x);en=len(b.g);b.flip(y,t);b.g.extend(reversed(b.g[st:en]));b.next=old
            elif op=='free':b.flip(r['free'][l],cond)
            else:b.exchange(record,inc,cond)
            b.g.extend(reversed(b.g[a:z]));b.next=q
    b.g.extend(reversed(b.g[start:end]));b.next=ptr
    return b.finish()

def pack(key,data,valid=1):return (key&MASK)|(data<<S)|(valid<<(S+B))
def unpack(x):return x&MASK,(x>>S)&((1<<B)-1),x>>(S+B)
def ref(op,state):
    out=state.copy();i=state['i'];p=i>>S
    if p>=SHARDS:return out
    for l in range(LANES):
        rn=f'r{p}_{l}';v=state.get(rn,0);key,data,valid=unpack(v)
        if op=='read' and valid and key==i&MASK:out['payload']=out.get('payload',0)^data;out['hits']=out.get('hits',0)^(1<<l)
        if op=='free' and not valid:out['free']=out.get('free',0)^(1<<l)
        if op=='exchange' and l==state.get('lane',0):out[rn],out['incoming']=state.get('incoming',0),v
    return out

def bank(rng):
    d={}
    for p in range(SHARDS):
        lo,hi=region(p,P)
        for l in range(LANES):d[f'r{p}_{l}']=pack(rng.randrange(lo,hi),rng.getrandbits(B),rng.randrange(2))
    return d

def main():
    rng=random.Random(20261204); ops=('read','free','exchange'); specs={op:make(op) for op in ops}; receipt={'N':str(N),'width':W,'prefix_bits':P,'shards':SHARDS,'slots':SHARDS*LANES,'independent_payload_bits':SHARDS*LANES*B,'mode':'independent fixed Fredkin gate simulator, not native Aquarius','operations':{}}
    cases=[]
    for p in range(SHARDS):
        lo,hi=region(p,P)
        for i in (lo,hi-1,rng.randrange(lo,hi)):
            for mode in range(3):
                st=bank(rng);st.update(i=i,payload=rng.getrandbits(B),hits=rng.randrange(4),free=rng.randrange(4),lane=rng.randrange(2),incoming=pack(i,rng.getrandbits(B)))
                if mode==1:st[f'r{p}_0']=pack(i,7)
                if mode==2:st[f'r{p}_0']=pack(i,7);st[f'r{p}_1']=pack(i,19)
                cases.append(st)
    for op,spec in specs.items():
        flat=make(op,False);t=time.perf_counter()
        for st in cases:
            for coord in (False,True):test_case(spec,st,ref(op,st),coord)
            test_case(flat,st,ref(op,st))
        raw=json.dumps(spec,separators=(',',':')).encode();(ROOT/f'{op}.json').write_bytes(raw)
        receipt['operations'][op]={'hier_gates':len(spec['gates']),'flat_prefix_gates':len(flat['gates']),'hier_rails':spec['wires'],'flat_prefix_rails':flat['wires'],'hier_round_trips':len(cases)*2,'flat_round_trips':len(cases),'seconds':round(time.perf_counter()-t,3),'sha256':hashlib.sha256(raw).hexdigest()}
        print(op,receipt['operations'][op],flush=True)
    # End-to-end allocation, read, replacement, deletion, with every previous record retained.
    # Fixed circuit registers share layout; input preparation/returned records are explicit host steps.
    i=N-1;p=i>>S; st={'i':i}; trace=[]
    def step(op,st):
        out=ref(op,st);test_case(specs[op],st,out);trace.append(op);return out
    q=step('free',st);assert q['free']==3
    a=dict(st,lane=0,incoming=pack(i,0x12345678));a=step('exchange',a);assert a['incoming']==0
    read=step('read',a);assert read['payload']==0x12345678 and read['hits']==1
    a=dict(a,incoming=pack(i,0xabcdef01));a=step('exchange',a);old=a['incoming'];assert unpack(old)[1]==0x12345678
    read=step('read',a);assert read['payload']==0xabcdef01
    a=dict(a,incoming=0);a=step('exchange',a);deleted=a['incoming'];assert unpack(deleted)[1]==0xabcdef01
    assert step('read',a).get('hits',0)==0;assert step('free',a)['free']==3
    receipt['lifecycle_operations']=trace
    # Exact prefix partition identities, sampled all depths; all addresses around cuts.
    parts=0
    for d in range(W+1):
        for i in (0,N-1,rng.randrange(N)):
            p=i>>(W-d);lo,hi=region(p,d);assert lo<=i<hi
            if d<W:
                l=region(2*p,d+1);r=region(2*p+1,d+1);assert (lo,hi)==(l[0],r[1]) and l[1]==r[0]
            parts+=1
    # Full-width shell oracle checks; exhaustive small cycles are in verify_composition.py.
    shell_tests=0
    for c in (0,1,N//2,N-1):
        for r in (0,1,2,N//2-1,N//2,N):
            s=shell(c,r);assert sum(b-a for a,b in s)==min(N,2*r+1)
            for i in (0,N-1,c,(c+r)%N,(c+r+1)%N,rng.randrange(N)):
                assert any(a<=i<b for a,b in s)==(min(abs(i-c),N-abs(i-c))<=r);shell_tests+=1
    receipt.update(prefix_partition_checks=parts,full_width_shell_membership_checks=shell_tests,round_trips=sum(x['hier_round_trips']+x['flat_round_trips'] for x in receipt['operations'].values())+len(trace),storage_note='record prefix implicit in shard; 3 bits per slot saved vs unrestricted full-key records; restricted bucket occupancy; no global storage gain demonstrated')
    (ROOT/'receipt.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt,indent=2))
if __name__=='__main__':main()
