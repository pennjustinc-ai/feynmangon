"""Fixed Fredkin netlists for full-width cyclic arithmetic and finite memory.
All registers are dual-rail; rails 0,1 hold constants. Scratch is restored.
The simulator is independent, not the native Aquarius particle runtime.
"""
import json, random, time, hashlib
from pathlib import Path
from phase1 import N,W
ROOT=Path(__file__).parent
class Builder:
    def __init__(self, regs):
        self.regs={}; self.next=2; self.g=[]
        for name,width in regs.items(): self.regs[name]=self.alloc(width)
        self.base=self.next; self.high=self.next
    def alloc(self,n=1):
        a=list(range(self.next,self.next+2*n,2)); self.next+=2*n; return a
    def temp(self):
        a=self.alloc()[0]; self.high=max(self.high,self.next); return a
    def cs(self,c,a,b):
        assert len({c,a,b})==3
        self.g.append((c,a,b))
    def flip(self,t,c=1):
        if c!=0: self.cs(c,t,t^1)
    def xor(self,a,b):
        if a==0:return b
        if b==0:return a
        if a==1:return b^1
        if b==1:return a^1
        if a==b:return 0
        if a==b^1:return 1
        t=self.temp();self.flip(t,a);self.flip(t,b);return t
    def AND(self,a,b):
        if a==0 or b==0 or a==b^1:return 0
        if a==1:return b
        if b==1 or a==b:return a
        t=self.temp();self.cs(a,b,0);self.cs(0,t,t^1);self.cs(a,b,0);return t
    def mux(self,c,a,b): # c ? a : b
        return self.xor(b,self.AND(c,self.xor(a,b)))
    def add(self,a,b,c=0):
        out=[]
        for x,y in zip(a,b,strict=True):
            p=self.xor(x,y);out.append(self.xor(p,c));c=self.xor(self.AND(x,y),self.AND(p,c))
        return out,c
    def sub(self,a,b): return self.add(a,[x^1 for x in b],1)
    def choose(self,c,a,b):return [self.mux(c,x,y) for x,y in zip(a,b,strict=True)]
    def compute_copy(self,fn,target):
        start=len(self.g);ptr=self.next; out=fn();end=len(self.g)
        for x,y in zip(out,target,strict=True):self.flip(y,x)
        self.g.extend(reversed(self.g[start:end])); self.next=ptr
    def exchange(self,a,b,c=1):
        for x,y in zip(a,b,strict=True):self.cs(c,x,y);self.cs(c,x^1,y^1)
    def finish(self):return dict(modulus=str(N),width=W,registers=self.regs,wires=self.high,gates=self.g)
def const(n,w=None):return [(n>>i)&1 for i in range(W if w is None else w)]
def modadd(b,x,k):
    s,c=b.add(x,k);s=s+[c];d,ok=b.sub(s,const(N,W+1));return b.choose(ok,d[:W],s[:W])
def modsub(b,x,k):
    d,ok=b.sub(x,k); corrected,_=b.add(d,const(N)); return b.choose(ok,d,corrected)
def distance(b,x,y):
    d=modsub(b,x,y); other,_=b.sub(const(N),d); _,ok=b.sub(d,other);return b.choose(ok,other,d)
def make_translate():
    b=Builder({'i':W,'k':W,'work':W}); i,k,t=[b.regs[x] for x in ('i','k','work')]
    b.compute_copy(lambda:modadd(b,i,k),t);b.exchange(i,t);b.compute_copy(lambda:modsub(b,i,k),t);return b.finish()
def make_distance():
    b=Builder({'i':W,'j':W,'out':W});i,j,o=[b.regs[x] for x in ('i','j','out')];b.compute_copy(lambda:distance(b,i,j),o);return b.finish()
R=random.Random(20261203)
ADDR=[0,1,2,N//2,N//2+1,N-2,N-1,R.randrange(3,N//2)]
assert len(set(ADDR))==8
def make_memory(write):
    b=Builder({'i':W,'payload':32,**{f'm{j}':32 for j in range(len(ADDR))}});i,p=b.regs['i'],b.regs['payload']
    for j,a in enumerate(ADDR):
        start=len(b.g);ptr=b.next;c=1
        for z,bit in zip(i,const(a)):c=b.AND(c,z if bit else z^1)
        end=len(b.g);m=b.regs[f'm{j}']
        if write:b.exchange(p,m,c)
        else:
            for x,y in zip(m,p):
                tmp=len(b.g);old=b.next;t=b.AND(c,x);last=len(b.g);b.flip(y,t);b.g.extend(reversed(b.g[tmp:last]));b.next=old
        b.g.extend(reversed(b.g[start:end]));b.next=ptr
    return b.finish()
def initial(spec,values,coord=False):
    s=bytearray([0,1])*(spec['wires']//2)
    for key,rs in spec['registers'].items():
        v=values.get(key,0);assert 0<=v<1<<len(rs)
        for j,r in enumerate(rs):s[r]=(v>>j)&1;s[r+1]=1-s[r]
    return bytearray(2*x+1 for x in s) if coord else s # coordinate codes 1,3

def run(s,g,back=False,coord=False):
    active=3 if coord else 1
    for c,a,b in (reversed(g) if back else g):
        if s[c]==active:s[a],s[b]=s[b],s[a]
    return s

def test_case(spec,before,after,coord=False):
    s=initial(spec,before,coord);original=s[:];expected=initial(spec,after,coord);g=spec['gates']
    run(s,g,coord=coord);assert s==expected, 'forward mismatch (including scratch)'
    run(s,g,True,coord);assert s==original, 'inverse mismatch'

def main():
    specs={'translate':make_translate(),'distance':make_distance(),'read':make_memory(False),'exchange':make_memory(True)}
    pairs=[(0,0),(0,N-1),(N-1,1),(N-1,N-1),(N//2, N//2),(0,N//2),(0,N//2+1),(1,N-1),(N-1,0)]+[(R.randrange(N),R.randrange(N)) for _ in range(32)]
    results={}; cases={k:[] for k in specs}
    for x,k in pairs:
        cases['translate'].append(({'i':x,'k':k},{'i':(x+k)%N,'k':k}))
        d=min(abs(x-k),N-abs(x-k));o=R.randrange(1<<W)
        cases['distance'].append(({'i':x,'j':k,'out':o},{'i':x,'j':k,'out':o^d}))
    for x in ADDR+[3,N-3]+[R.randrange(N) for _ in range(12)]:
        bank={f'm{j}':R.getrandbits(32) for j in range(len(ADDR))};p=R.getrandbits(32);a={'i':x,'payload':p,**bank};b=a.copy();c=a.copy()
        if x in ADDR:
            key=f'm{ADDR.index(x)}';b['payload']^=bank[key];c['payload'],c[key]=bank[key],p
        cases['read'].append((a,b));cases['exchange'].append((a,c))
    for key,spec in specs.items():
        t=time.perf_counter()
        for a,b in cases[key]:
            test_case(spec,a,b);test_case(spec,a,b,True)
        dt=time.perf_counter()-t
        path=ROOT/f'{key}.json';raw=json.dumps(spec,separators=(',',':')).encode();path.write_bytes(raw)
        results[key]={'cases_per_backend':len(cases[key]),'gates':len(spec['gates']),'rails':spec['wires'],'coordinate_float32_bytes':spec['wires']*4,'test_seconds':round(dt,3),'sha256':hashlib.sha256(raw).hexdigest()}
        print(key,results[key],flush=True)
    receipt={'mode':'independent Fredkin / coordinate-coded permutation (not Aquarius runtime)','operations':results,'memory_addresses':[str(a) for a in ADDR],'memory_payload_bits':32*len(ADDR),'total_round_trips':2*sum(len(v) for v in cases.values())}
    receipt['small_modulus_exhaustive_cases']=exhaustive()
    # Composition uses the same persistent layout, padded to the larger scratch space.
    ex,rd=specs['exchange'],specs['read'];assert ex['registers']==rd['registers']
    pad=dict(ex,wires=max(ex['wires'],rd['wires']));a=cases['exchange'][0][0]
    b=cases['exchange'][0][1];c=dict(b,payload=b['payload']^b['m0'])
    for coord in (False,True):
        s=initial(pad,a,coord);before=s[:]
        run(s,ex['gates'],coord=coord);assert s==initial(pad,b,coord)
        run(s,rd['gates'],coord=coord);assert s==initial(pad,c,coord)
        run(s,rd['gates'],True,coord);run(s,ex['gates'],True,coord);assert s==before
    receipt['composed_exchange_read_inverse_backends']=2
    # Large arbitrary jumps compose and invert exactly.
    spec=specs['translate'];k=N//2+1;s=initial(spec,{'i':N-1,'k':k});before=s[:]
    for _ in range(17):run(s,spec['gates'])
    assert s==initial(spec,{'i':(N-1+17*k)%N,'k':k})
    for _ in range(17):run(s,spec['gates'],True)
    assert s==before;receipt['composed_translation_steps']=17
    # Measure the same logical translation on host CPU, no GPU or energy inference.
    s=initial(specs['translate'],{'i':0,'k':N-1});g=specs['translate']['gates'];reps=30
    t=time.perf_counter();
    for _ in range(reps):run(s,g)
    gate_time=(time.perf_counter()-t)/reps
    x=0;k=N-1;reps2=100000;t=time.perf_counter()
    for _ in range(reps2):x=(x+k)%N
    direct=(time.perf_counter()-t)/reps2
    receipt['host_benchmark']={'gate_translation_seconds':gate_time,'python_int_translation_seconds':direct,'ratio':gate_time/direct,'caveat':'different abstraction levels; host software only, not energy or native Aquarius'}
    (ROOT/'receipt.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt,indent=2))
def exhaustive():
    global N,W
    orig=N,W;total=0
    try:
        for N in (3,4,5,7,8,11,16,17,31):
            W=N.bit_length(); t,d=make_translate(),make_distance()
            for i in range(N):
                for k in range(N):
                    test_case(t,{'i':i,'k':k},{'i':(i+k)%N,'k':k})
                    test_case(d,{'i':i,'j':k,'out':3},{'i':i,'j':k,'out':3^min(abs(i-k),N-abs(i-k))})
                    total+=2
    finally:N,W=orig
    return total
if __name__=='__main__':main()
