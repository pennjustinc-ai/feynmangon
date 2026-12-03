"""Run actual Fredkin simulations. GMP arithmetic is reference-only in runner.cpp."""
import hashlib,json,random,subprocess,time
from pathlib import Path
from circuit import counts,write
from accelerated import Accelerated
from observe import N,P,Q
from collections import defaultdict
HERE=Path(__file__).resolve().parent
rng=random.Random(1316)

def run(w,cases):
    path=HERE/f'add{w}.txt';write(w,path)
    inp='\n'.join(' '.join(map(str,c)) for c in cases)+'\n'
    lines=subprocess.check_output([str(HERE/'runner'),str(path)],input=inp.encode(),timeout=180).decode().splitlines()
    assert len(lines)==len(cases)
    info=counts(w);res=[]
    for c,line in zip(cases,lines):
        tag,mode,f,r,bits,rails,sec,inv,*values=line.split();assert tag=='PASS' and mode==c[0]
        f,r,bits,rails=map(int,(f,r,bits,rails));assert r==2*f and rails==2*bits+2
        if mode=='add':assert f==info['fredkin_gate_count'] and bits==9*w and not values
        else:
            rows=c[1];assert f==rows*w*(info['fredkin_gate_count']+6*w) and bits==(2*rows+9)*w
            p=(1<<w)-1;assert list(map(int,values))==[(x+a*c[2])%p for x,a in zip(c[3::2],c[4::2])]
        res.append(dict(mode=mode,forward_gates=f,roundtrip_gates=r,logical_bits=bits,rails=rails,forward_seconds=float(sec),inverse_seconds=float(inv),outputs=list(map(int,values))))
    return res

def main():
    start=time.perf_counter();ct=defaultdict(int);total=0;small=[];full=[]
    for w in (2,3,4,5):
        p=(1<<w)-1;cases=[('add',x,y) for x in range(p) for y in range(p)]
        out=run(w,cases);ct['exhaustive_small_additions']+=len(out);total+=sum(x['roundtrip_gates'] for x in out)
        small.append(dict(width=w,addition_cases=len(out)))
    for w in (2,3,4):
        p=(1<<w)-1 # input: multiplier, accumulator, weight
        cases=[('batch',1,b,s,a) for b in range(p) for s in range(p) for a in range(p)]
        out=run(w,cases);ct['exhaustive_small_multiply_accumulates']+=len(out);total+=sum(x['roundtrip_gates'] for x in out)
        next(x for x in small if x['width']==w)['multiply_cases']=len(out)
    for w in (8,16,64):
        p=(1<<w)-1;cases=[('add',rng.randrange(p),rng.randrange(p)) for _ in range(32)]+[('batch',1,rng.randrange(p),rng.randrange(p),rng.randrange(p)) for _ in range(12)]
        out=run(w,cases);ct['random_intermediate_arithmetic']+=len(out);total+=sum(x['roundtrip_gates'] for x in out)
    w=1279;p=P
    edge=[0,1,2,(1<<1278)-1,1<<1278,p-2,p-1]
    cases=[('add',x,y) for x in edge for y in edge]+[('add',rng.randrange(p),rng.randrange(p)) for _ in range(40)]
    out=run(w,cases);ct['full_width_additions']+=len(out);total+=sum(x['roundtrip_gates'] for x in out)
    full_add={'trials':len(out),'forward_gates_each':out[0]['forward_gates'],'logical_bits':out[0]['logical_bits'],'rails':out[0]['rails'],'median_forward_seconds':__import__('statistics').median(x['forward_seconds'] for x in out)}
    # Every multiplier bit executed, even zeros. Dense random operands and nonzero S.
    cases=[('batch',1,b,s,a) for b,s,a in [(0,p-1,p-1),(1,0,p-1),(p-1,p-1,p-1),(1<<1278,1,2)]+[(rng.randrange(p),rng.randrange(p),rng.randrange(p)) for _ in range(6)]]
    out=run(w,cases);ct['full_width_multiply_accumulates']+=len(out);total+=sum(x['roundtrip_gates'] for x in out)
    full_mul={'trials':len(out),'forward_gates_each':out[0]['forward_gates'],'logical_bits':out[0]['logical_bits'],'rails':out[0]['rails'],'median_forward_seconds':__import__('statistics').median(x['forward_seconds'] for x in out)}
    # Phase 13O integration: compute the public raw update weight vector at a fixed coordinate
    # using the unmodified observer. Run the actual gate accumulator with nonzero initial state.
    # Preserve and restore all measurement words AND input weights and delta.
    k=4;t=time.perf_counter();o=Accelerated(k=k);setup=time.perf_counter()-t
    a=123;t=time.perf_counter();o.update_raw(a,1);weights=list(o.snapshot());weight_seconds=time.perf_counter()-t
    o.state=[rng.randrange(p) for _ in range(2*k)];initial=o.state[:];delta=-7
    t=time.perf_counter();o.update_raw(a,delta);reference_seconds=time.perf_counter()-t;expected=list(o.snapshot())
    cases=[('batch',2*k,delta%p,*[z for pair in zip(initial,weights) for z in pair])]
    out=run(w,cases);r=out[0];assert r['outputs']==expected;ct['full_width_observer_update_trials']+=1;ct['observer_register_equivalence_checks']+=len(expected);total+=r['roundtrip_gates']
    # Additional independent gate batch at k=2, using real structured coefficient moment weights.
    # Input values are supplied as classical registers; generation is not compiled.
    o2=Accelerated(k=2);o2.update(N-1,1);ws=list(o2.snapshot());o2.state=[rng.randrange(p) for _ in range(4)];ini=o2.state[:];o2.update(N-1,11);expected2=list(o2.snapshot())
    out2=run(w,[('batch',4,11,*[v for pair in zip(ini,ws) for v in pair])]);r2=out2[0];assert r2['outputs']==expected2;ct['full_width_observer_update_trials']+=1;ct['observer_register_equivalence_checks']+=len(expected2);total+=r2['roundtrip_gates']
    def digest(vals):return hashlib.sha256(b''.join(v.to_bytes(160,'little') for v in vals)).hexdigest()
    def detail(r,initial,weights,delta):
        return {**{key:v for key,v in r.items() if key!='outputs'},'rows':len(initial),'measurement_bits':len(initial)*w,'input_operand_bits':(len(initial)+1)*w,'shared_scratch_bits':8*w,'measurement_initial_sha256':digest(initial),'measurement_forward_sha256':digest(r['outputs']),'measurement_restored_sha256':digest(initial),'input_weights_sha256':digest(weights),'increment_mod_p':str(delta%p),'initial_residues':list(map(str,initial)),'weights':list(map(str,weights)),'forward_residues':list(map(str,r['outputs']))}
    raw=detail(r,initial,weights,delta);raw.update(address=a,setup_seconds=setup,weight_evaluation_seconds=weight_seconds,phase13o_reference_update_seconds=reference_seconds)
    structured=detail(r2,ini,ws,11);structured['address']=str(N-1)
    receipt=dict(status='PASS',width=w,modulus=str(p),adder=counts(w),small_cases=small,counts=dict(ct),total_verification_units=sum(ct.values()),total_executed_fredkin_gates=total,full_width_addition=full_add,full_width_multiply_accumulate=full_mul,raw_observer=raw,structured_observer=structured,elapsed_seconds=time.perf_counter()-start,scope='Actual CPU simulated Fredkin truth tables; exact forward checks, all ancillary rails checked and reverse entire trace restores initial state. Host generates measurement weights, initializes inputs and checks outputs. No hardware/gate-level weight evaluation or thermodynamic claim.')
    (HERE/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps({**{k:v for k,v in receipt.items() if k not in ('modulus','raw_observer','structured_observer')},'raw_observer':{k:v for k,v in raw.items() if k not in ('initial_residues','weights','forward_residues','increment_mod_p')},'structured_observer':{k:v for k,v in structured.items() if k not in ('initial_residues','weights','forward_residues','address')}},indent=2))
if __name__=='__main__':main()
