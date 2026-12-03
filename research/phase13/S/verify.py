"""Matched fixed-window gate simulations. Run small, boundary, stream1, stream3 separately."""
from compiler import compile_all
from observe import N,Q,P
from pathlib import Path
from collections import defaultdict,Counter
import subprocess,random,json,time,hashlib,sys
HERE=Path(__file__).resolve().parent
rng=random.Random(1319);counts=Counter();records=[];start=time.perf_counter()
def run(t,folder,b,events,initial,win,label):
    payload=' '.join(map(str,['observe',b,len(events),*initial,*[x for e in events for x in e]]))+'\n'
    now=time.perf_counter();out=subprocess.check_output([str(HERE/'runner'),str(HERE/folder),str(win)],input=payload.encode(),timeout=180).decode().split();wall=time.perf_counter()-now
    assert out[0]=='PASS';f,r,bits,rails,cg,pg,ag,tg=map(int,out[1:9]);cs,ps,ac,ts,inv=map(float,out[9:14]);vals=list(map(int,out[14:14+t.d]));readouts=list(map(int,out[14+t.d:]));assert len(readouts)==2*len(events) and r==2*f and f==cg+pg+ag+tg and rails==2*bits+2
    expected=initial[:]
    for ix,(a,v) in enumerate(events):
        rr,tt,cc=t.coords(a);x=rr*t.K+t.h*tt+cc;wt=t.weight(tt)%t.p
        assert readouts[2*ix:2*ix+2]==[x,wt]
        for j in range(t.d):expected[j]=(expected[j]+v*wt*pow(x,j,t.p))%t.p
    assert vals==expected
    w=t.p.bit_length();nb=t.n.bit_length();adder=73*w-40;mac=79*w-40;e=len(events)
    if win==1: power=nb*mac;table=0
    else:
        power=sum(adder+(4*((1<<min(win,w-i))-1)+2)*w for i in range(0,w,win));table=2*((1<<win)-2)*(adder+w)
    assert pg==2*e*(t.d-1)*power and tg==e*table and ag==e*t.d*b*mac
    rec=dict(label=label,window=win,k=t.k,events=e,signed_bits=b,forward_gates=f,roundtrip_gates=r,logical_bits=bits,rails=rails,chart_gates=cg,power_gates=pg,table_gates=tg,accumulation_gates=ag,chart_seconds=cs,power_seconds=ps,table_seconds=ts,accumulation_seconds=ac,inverse_seconds=inv,runner_wall_seconds=wall,forward_seconds=cs+ps+ts+ac)
    counts[label]+=e;records.append(rec);return vals,rec
def recognize(t,raw):
    a=defaultdict(int)
    for i,v in raw:a[i%t.n]+=v
    a={i:v for i,v in a.items() if v};assert len(a)==4
    for i,v in a.items():
        if all(a.get((i+s)%t.n)==v*sg for s,sg in zip((0,t.A,t.B,t.A+t.B),(1,-1,-1,1))):return [((i+s)%t.n,v*sg) for s,sg in ((-t.q,1),(1-t.q,-1),(0,-1),(1,1))]
    raise ValueError('not stencil')
def save(mode):
    rec=dict(status='PASS',counts=dict(counts),verification_units=sum(counts.values()),total_executed_fredkins=sum(r['roundtrip_gates'] for r in records),experiments=records,elapsed_seconds=time.perf_counter()-start,scope='CPU simulated Fredkin gates, structured writes after host recognition; no raw dual evaluator, physical hardware, energy or independent replication')
    (HERE/f'{mode}_receipt.json').write_text(json.dumps(rec,indent=2)+'\n');print('PASS',mode,dict(counts),rec['total_executed_fredkins'],rec['elapsed_seconds'],flush=True)
def main(mode):
    if mode=='small':
        for n,q,k,p in ((170,16,1,8191),(170,16,2,8191),(330,16,2,8191)):
            folder=f'small{n}k{k}';t=compile_all(HERE/folder,n,q,k,p)
            events=[(i,rng.choice([-8,-7,-1,0,1,7])) for i in range(n)];initial=[rng.randrange(p) for _ in range(t.d)];ref=None
            for win in (1,2,3,4):
                v,r=run(t,folder,4,events,initial,win,'small_gate_observation_events');assert ref is None or v==ref;ref=v
            print('completed',folder,flush=True)
    elif mode=='boundary':
        t=compile_all(HERE/'fullk1',N,Q,1,P)
        for win in (1,2,3,4):
            run(t,'fullk1',4,[(N-1,-8)],[P-1,5],win,'full_width_boundary_events')
    elif mode.startswith('stream'):
        win=int(mode[-1]);t=compile_all(HERE/'full',N,Q,4,P);a=json.loads((HERE/'phase13p_stream_receipt.json').read_text());raw=[(int(x['address']),x['delta']) for x in a['events']];events=recognize(t,raw)
        vals,r=run(t,'full',4,events,[0]*t.d,win,'full_width_archived_stream_events');digest=hashlib.sha256(b''.join(v.to_bytes(160,'little') for v in vals)).hexdigest();assert digest==a['measurement_forward_sha256'];counts['archived_hash_checks']+=1
        t.state=vals;now=time.perf_counter();recovered=t.recover(bound=7);r['decode_seconds']=time.perf_counter()-now;assert recovered==dict(events)=={int(i):v for i,v in a['recovered'].items()};counts['decoded_stream_checks']+=1;r['forward_sha256']=digest
        print('stream',win,r,flush=True)
    elif mode=='reject':
        t=compile_all(HERE/'full',N,Q,4,P)
        for win,payload in ((5,'observe 4 1 '+'0 '*t.d+'0 0'),(3,'observe 4 1 '+'0 '*t.d+f'{N} 0'),(3,'observe 4 1 '+'0 '*t.d+'0 8')):
            rr=subprocess.run([str(HERE/'runner'),str(HERE/'full'),str(win)],input=payload.encode(),capture_output=True);assert rr.returncode!=0;counts['rejections']+=1
    else:raise ValueError(mode)
    save(mode)
if __name__=='__main__':main(sys.argv[1])
