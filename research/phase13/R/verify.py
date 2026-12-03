"""Reproduce gate-level experiments. Compiler uses public geometry only."""
from compiler import compile_all
from deterministic import Deterministic
from observe import N,Q,P
from pathlib import Path
import random,subprocess,json,time,hashlib,sys
from collections import Counter,defaultdict
HERE=Path(__file__).resolve().parent
rng=random.Random(1318);counts=Counter();total_gates=0;results=[]
def run(t,folder,mode,b,events,initial=None,label=''):
    global total_gates
    initial=list(initial if initial is not None else [0]*t.d)
    payload=' '.join(map(str,[mode,b,len(events),*initial,*[x for e in events for x in e]]))+'\n'
    now=time.perf_counter();out=subprocess.check_output([str(HERE/'runner'),str(HERE/folder)],input=payload.encode(),timeout=180).decode().split();wall=time.perf_counter()-now
    assert out[0]=='PASS';f,r,bits,rails,cg,pg,ag=map(int,out[1:8]);cs,ps,ac,inv=map(float,out[8:12]);vals=list(map(int,out[12:12+t.d]));readouts=list(map(int,out[12+t.d:]));assert len(readouts)==2*len(events) and r==2*f and f==cg+pg+ag and rails==2*bits+2
    expected=initial[:]
    for ix,(a,w) in enumerate(events):
        rr,tt,cc=t.coords(a);x=rr*t.K+t.h*tt+cc;wt=t.weight(tt)%t.p
        assert readouts[2*ix:2*ix+2]==[x,wt]
        if mode=='observe':
            for j in range(t.d):expected[j]=(expected[j]+w*wt*pow(x,j,t.p))%t.p
    assert expected==vals
    if mode=='observe':
        width=t.p.bit_length();nb=t.n.bit_length();assert pg==len(events)*2*(t.d-1)*nb*(79*width-40);assert ag==len(events)*t.d*b*(79*width-40)
    else:assert pg==ag==0
    total_gates+=r;counts[label]+=len(events)
    return vals,dict(mode=mode,label=label,k=t.k,events=len(events),signed_increment_bits=b,forward_gates=f,roundtrip_gates=r,logical_bits=bits,rails=rails,chart_weight_gates=cg,power_generation_and_cleanup_gates=pg,accumulation_gates=ag,chart_weight_seconds=cs,powers_seconds=ps,accumulation_seconds=ac,inverse_seconds=inv,runner_wall_seconds=wall)
def recognize(t,events):
    pending=defaultdict(int)
    for i,w in events:pending[i%t.n]+=w
    pending={i:w for i,w in pending.items() if w}
    if len(pending)!=4:raise ValueError('not a recognized stencil')
    for i,w in pending.items():
        loc=[(i+s)%t.n for s in (0,t.A,t.B,t.A+t.B)]
        if len(set(loc))==4 and all(pending.get(a)==w*s for a,s in zip(loc,(1,-1,-1,1))):
            return [((i+s)%t.n,w*sgn) for s,sgn in ((-t.q,1),(1-t.q,-1),(0,-1),(1,1))]
    raise ValueError('not a recognized stencil')
def main():
    global total_gates
    start=time.perf_counter();setup={}
    mode=sys.argv[1] if len(sys.argv)>1 else "all"
    if mode not in ("all","base","stream"):raise ValueError("mode")
    if mode=="stream":
        saved=json.loads((HERE/"base_receipt.json").read_text());counts.update(saved["counts"]);total_gates=saved["total_executed_fredkins"];results.extend(saved["experiments"]);setup.update(saved["setup"]);t=Deterministic(N,Q,4,P)
    else:
        for n,q,k,p in ((170,16,1,8191),(170,16,2,8191),(330,16,2,8191)):
            folder=f'small{n}k{k}';t=compile_all(HERE/folder,n,q,k,p)
            _,r=run(t,folder,'chart',4,[(i,0) for i in range(n)],label='exhaustive_small_chart_weights');results.append(r)
            for j in range(10):
                e=[(rng.randrange(n),rng.choice([-8,-7,-1,0,1,7])) for _ in range(1+j%4)]
                _,r=run(t,folder,'observe',4,e,[rng.randrange(p) for _ in range(t.d)],label='small_observation_events');results.append(r)
        now=time.perf_counter();t=compile_all(HERE/'full',N,Q,4,P);setup['full_template_generation_seconds']=time.perf_counter()-now
        print('small checks complete',dict(counts),flush=True)
        cases={0,1,N-1,123,124,N//2}
        for v in (0,1,t.R-1,t.tail,t.tail+1,t.L-1):cases.add(t.address(t.h*v+min(3,t.h-1)))
        cases=sorted(cases);_,r=run(t,'full','chart',4,[(i,0) for i in cases],label='full_width_chart_weights');results.append(r)
        print('full chart complete',len(cases),flush=True)
        now=time.perf_counter();single=compile_all(HERE/'fullk1',N,Q,1,P);setup['single_template_generation_seconds']=time.perf_counter()-now
        _,r=run(single,'fullk1','observe',4,[(N-1,-8)],[P-1,5],label='full_width_single_observation');results.append(r)
        print('single full observation complete',r['forward_gates'],flush=True)
        (HERE/'base_receipt.json').write_text(json.dumps(dict(counts=dict(counts),total_executed_fredkins=total_gates,experiments=results,setup=setup,elapsed_seconds=time.perf_counter()-start),indent=2)+'\n')
        if mode=='base':return
    # Read raw address/delta ONLY, never use archived supplied_weights.
    a=json.loads((HERE/'phase13p_stream_receipt.json').read_text());raw=[(int(x['address']),x['delta']) for x in a['events']]
    now=time.perf_counter();events=recognize(t,raw);setup['host_stencil_recognition_seconds']=time.perf_counter()-now
    print('starting full width structured stream',flush=True)
    vals,stream=run(t,'full','observe',4,events,label='full_width_stencil_coefficient_events');results.append(stream)
    assert vals==list(map(int,a['forward_residues']));digest=hashlib.sha256(b''.join(v.to_bytes(160,'little') for v in vals)).hexdigest();assert digest==a['measurement_forward_sha256'];counts['archived_measurement_hash_match']+=1
    t.state=vals;now=time.perf_counter();recovered=t.recover(bound=7);decode=time.perf_counter()-now
    assert recovered=={int(i):w for i,w in a['recovered'].items()}==dict(events);counts['decoded_gate_measurement_state']+=1
    stream.update(forward_sha256=digest,decode_seconds=decode)
    for payload in [f'chart 4 1 '+ '0 '*t.d+f'{N} 0',f'chart 4 1 '+ '0 '*t.d+'0 8']:
        bad=subprocess.run([str(HERE/'runner'),str(HERE/'full')],input=payload.encode(),capture_output=True);assert bad.returncode!=0;counts['invalid_input_rejections']+=1
    for bad in ([(0,1)],[(0,1),(1,1),(2,1),(3,1)]):
        try:recognize(t,bad)
        except ValueError:counts['invalid_stencil_rejections']+=1
        else:raise AssertionError('must reject')
    receipt=dict(status='PASS',counts=dict(counts),total_verification_units=sum(counts.values()),total_executed_fredkins=total_gates,setup=setup,stream=stream,experiments=results,recovered={str(a):w for a,w in recovered.items()},elapsed_seconds=time.perf_counter()-start+(saved['elapsed_seconds'] if mode=='stream' else 0),scope='Actual CPU Fredkin execution for structured coefficient address/weight generation and accumulation, including exact reverse. Raw stencil recognition and decode on host. No arbitrary raw dual-weight evaluation, GPU, or energy measurement.')
    (HERE/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print('PASS',counts, total_gates,stream,receipt['elapsed_seconds'],flush=True)
if __name__=='__main__':main()
