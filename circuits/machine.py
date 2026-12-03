"""Shared-state Fredkin computer; external reversible instruction schedule, not native Aquarius."""
from functools import lru_cache
from array import array
import ctypes as C
from pathlib import Path
try:
    _execute=C.CDLL(str(Path(__file__).with_name("runner.so"))).execute
    _execute.argtypes=[C.c_void_p,C.c_void_p,C.c_void_p,C.c_size_t,C.c_uint8,C.c_int];_execute.restype=None
except OSError:_execute=None
import phase3 as p3, phase4 as p4, phase5 as p5, phase6 as p6
from phase1 import N,W
Z=W+32
REGS={**p4.regs('read'),'origin':W,'scale':3,'k':W,'j':W,'dist':W,'length':W,'sum':Z,'move_work':W,'base_work':Z}
BANK=[f'r{p}_{l}' for p in range(p4.SHARDS) for l in range(2)]

def correction_spec():
    b=p3.Builder({**{k:REGS[k] for k in ('i','origin','scale','length','sum','base_work')},**{k:REGS[k] for k in BANK}});r=b.regs
    cw=32+len(BANK).bit_length()+1
    def fn():
        acc=[0]*cw
        scales=[p4.equal(b,r['scale'],p3.const(k,3)) for k in range(8)]
        for p in range(p4.SHARDS):
            a,c=[r[f'r{p}_{l}'] for l in range(2)]
            dup=b.AND(b.AND(a[-1],c[-1]),p4.equal(b,a[:p4.S],c[:p4.S]))
            for l,rec in enumerate((a,c)):
                key=rec[:p4.S]+p3.const(p,p4.P);mask=rec[p4.S:p4.S+32]
                if l==0:mask=[b.xor(x,b.AND(dup,y)) for x,y in zip(mask,c[p4.S:p4.S+32])]
                valid=b.AND(rec[-1],dup^1) if l else rec[-1]
                arc=p3.modsub(b,key,r['i']);_,ge=b.sub(arc,r['length']);hit=b.AND(valid,ge^1)
                d=p3.distance(b,key,r['origin']);base=[0]*32
                for flag,s in zip(scales,p5.SHIFTS):base=[b.xor(x,b.AND(flag,y)) for x,y in zip(base,d[s:s+32])]
                new=[b.xor(x,y) for x,y in zip(base,mask)];delta=p6.sub(b,new,base,cw)
                acc=p6.add(b,acc,[b.AND(hit,x) for x in delta],cw)
        return p6.add(b,r['base_work'],acc+[acc[-1]]*(Z-cw),Z)
    b.compute_copy(fn,r['sum']);return b.finish()

@lru_cache(maxsize=None)
def small_spec(op):
    return {'MOVE':p3.make_translate,'DIST':p3.make_distance,'READ':lambda:p4.make('read'),'FREE':lambda:p4.make('free'),'SWAP':lambda:p4.make('exchange'),'GEN':p5.make_generator,'CORRECT':correction_spec}[op]()
@lru_cache(maxsize=1)
def sum_spec(scale):return p6.make(N,p5.SHIFTS[scale])

class Machine:
    def __init__(self,values=None,coord=False):
        b=p3.Builder(REGS);self.regs=b.regs;self.base=b.base;self.coord=coord;self.active=3 if coord else 1;self.zero=1 if coord else 0
        self.s=p3.initial(b.finish(),values or {},coord);self.gates=0;self.peak=len(self.s)
    def get(self,k):return sum((self.s[a]==self.active)<<i for i,a in enumerate(self.regs[k]))
    def snapshot(self):return {k:self.get(k) for k in self.regs}
    def assert_clean(self):
        assert self.s[0]==self.zero and self.s[1]==self.active
        assert self.s[self.base:]==bytearray([self.zero,self.active])*((len(self.s)-self.base)//2)
        assert all(self.s[a]!=self.s[a+1] for rr in self.regs.values() for a in rr)
        assert self.get('move_work')==self.get('base_work')==0
    def execute_spec(self,spec,aliases=None,back=False):
        aliases=aliases or {};localbase=2+2*sum(map(len,spec['registers'].values()));mapping=[0,1]+[0]*(localbase-2)
        for k,rs in spec['registers'].items():
            dest=self.regs[aliases.get(k,k)];assert len(rs)==len(dest)
            for a,z in zip(rs,dest):mapping[a]=z;mapping[a+1]=z+1
        need=self.base+spec['wires']-localbase
        if need>len(self.s):self.s.extend(bytearray([self.zero,self.active])*((need-len(self.s))//2))
        mapping.extend(range(self.base,need));state=self.s;active=self.active;g=spec['gates']
        if _execute is not None:
            if 'packed' not in spec:spec['packed']=array('I',(x for gate in g for x in gate))
            mp=array('I',mapping);packed=spec['packed'];buf=(C.c_uint8*len(state)).from_buffer(state)
            _execute(buf,packed.buffer_info()[0],mp.buffer_info()[0],len(g),active,back)
        else:
            for c,a,b in (reversed(g) if back else g):
                if state[mapping[c]]==active:
                    a,b=mapping[a],mapping[b];state[a],state[b]=state[b],state[a]
        self.gates+=len(g);self.peak=max(self.peak,len(state))
    def xor(self,k,mask):
        assert k not in ('move_work','base_work') and 0<=mask<1<<REGS[k]
        for j,a in enumerate(self.regs[k]):
            if (mask>>j)&1:self.s[a],self.s[a+1]=self.s[a+1],self.s[a];self.gates+=1
    def step(self,ins,back=False):
        op,*args=ins
        if op=='INV':return self.step(args[0],not back)
        if op=='XOR':return self.xor(*args)
        if op=='SCALE':return self.xor('scale',args[0])
        if op=='SUM':
            assert self.get('base_work')==0
            spec=sum_spec(self.get('scale'));alias={'o':'origin','out':'base_work'}
            self.execute_spec(spec,alias)
            self.execute_spec(small_spec('CORRECT'),back=back)
            self.execute_spec(spec,alias,back=True);return
        alias={'MOVE':{'work':'move_work'},'DIST':{'out':'dist'}}.get(op,{})
        self.execute_spec(small_spec(op),alias,back)
    def program(self,program,back=False):
        for ins in (reversed(program) if back else program):self.step(ins,back)

def masks(st):
    out={}
    for p in range(p4.SHARDS):
        for l in range(2):
            key,data,valid=p4.unpack(st[f'r{p}_{l}']);key|=p<<p4.S
            if valid:
                assert key<N,'invalid populated key';out[key]=out.get(key,0)^data
    return out

def corrected_sum(st):
    i,o,L,s=st['i'],st['origin'],st['length'],p5.SHIFTS[st['scale']]
    v=p5.range_sum(i,L,o,s)
    for key,mask in masks(st).items():
        if (key-i)%N<L:
            g=p5.word(key,o,s);v+=(g^mask)-g
    assert 0<=v<1<<Z
    return v

def reference(st,ins,back=False):
    op,*args=ins;out=st.copy()
    if op=='INV':return reference(st,args[0],not back)
    if op=='XOR':out[args[0]]^=args[1]
    elif op=='SCALE':out['scale']^=args[0]
    elif op=='MOVE':out['i']=(st['i']+(-1 if back else 1)*st['k'])%N
    elif op=='DIST':out['dist']^=min(abs(st['i']-st['j']),N-abs(st['i']-st['j']))
    elif op=='GEN':out['payload']^=p5.word(st['i'],st['origin'],p5.SHIFTS[st['scale']])
    elif op in ('READ','FREE','SWAP'):out=p4.ref({'READ':'read','FREE':'free','SWAP':'exchange'}[op],st)
    elif op=='SUM':out['sum']^=corrected_sum(st)
    else:raise ValueError(op)
    return out
