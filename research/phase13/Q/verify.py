"""Execute all gates using the inherited Fredkin truth-table interpreter.
Recompile runners with g++ -O3 -std=c++17 ... -lgmpxx -lgmp.
"""
import json,subprocess,random,time,statistics,hashlib
from pathlib import Path
from collections import Counter
import compact,reference_circuit
HERE=Path(__file__).resolve().parent
rng=random.Random(1317)
P=(1<<1279)-1

def execute(w,cases,reference=False):
    comp=reference_circuit if reference else compact
    path=HERE/('reference' if reference else 'compact')
    path=path.with_name(path.name+str(w)+'.txt');comp.write(w,path)
    inp='\n'.join(' '.join(map(str,c)) for c in cases)+'\n'
    t=time.perf_counter();output=subprocess.check_output([str(HERE/('reference_runner' if reference else 'signed_runner')),str(path)],input=inp.encode(),timeout=90).decode().splitlines();wall=time.perf_counter()-t
    assert len(output)==len(cases)
    result=[];p=(1<<w)-1;adder=comp.counts(w)['fredkin_gate_count'];n=comp.counts(w)['logical_wires']
    for c,line in zip(cases,output):
        tag,mode,f,r,bits,rails,sec,inv,*vals=line.split();assert tag=='PASS' and mode==c[0]
        f,r,bits,rails=map(int,(f,r,bits,rails));assert r==2*f and rails==2*bits+2
        vals=list(map(int,vals))
        if mode=='add':assert f==adder and bits==n and not vals
        else:
            b=w if reference else c[1];offset=1 if reference else 2;rows=c[offset];e=1 if mode=='batch' else c[offset+1]
            if mode=='batch':
                d=c[offset+1];pairs=c[offset+2:];expected=[(s+a*d)%p for s,a in zip(pairs[::2],pairs[1::2])]
            else:
                expected=list(c[offset+2:offset+2+rows]);tail=c[offset+2+rows:]
                for j in range(e):
                    d=tail[j*(rows+1)];weights=tail[j*(rows+1)+1:(j+1)*(rows+1)];expected=[(s+d*a)%p for s,a in zip(expected,weights)]
            assert vals==expected and f==e*rows*b*(adder+6*w) and bits==(rows+e*rows)*w+e*b+n-w
        result.append(dict(mode=mode,forward_gates=f,roundtrip_gates=r,logical_bits=bits,rails=rails,forward_seconds=float(sec),inverse_seconds=float(inv),outputs=vals))
    return result,wall

def main():
    t=time.perf_counter();counts=Counter();gates=0;reference_gates=0
    def trial(w,cases,label,reference=False):
        nonlocal gates,reference_gates
        res,_=execute(w,cases,reference);counts[label]+=len(res)
        if reference:reference_gates+=sum(x['roundtrip_gates'] for x in res)
        else:gates+=sum(x['roundtrip_gates'] for x in res)
        return res
    for w in (2,3,4,5):
        p=(1<<w)-1;trial(w,[('add',s,a) for s in range(p) for a in range(p)],'exhaustive_additions')
    for w in (2,3,4):
        p=(1<<w)-1
        for b in range(1,w+1):
            trial(w,[('batch',b,1,d,s,a) for d in range(-(1<<(b-1)),1<<(b-1)) for s in range(p) for a in range(p)],'exhaustive_signed_products')
    for w in (8,16,64):
        p=(1<<w)-1;trial(w,[('add',rng.randrange(p),rng.randrange(p)) for _ in range(24)],'intermediate_additions')
        cases=[]
        for b in sorted({1,2,min(8,w),min(16,w),min(32,w),w}):
            lo=-(1<<(b-1));hi=(1<<(b-1))-1
            for d in sorted({lo,hi,0,-1,rng.randint(lo,hi)}):cases.append(('batch',b,1,d,rng.randrange(p),rng.randrange(p)))
        trial(w,cases,'intermediate_signed_products')
    w=1279;p=P;edge=[0,1,2,(1<<1278)-1,1<<1278,p-2,p-1]
    a=trial(w,[('add',s,v) for s in edge for v in edge]+[('add',rng.randrange(p),rng.randrange(p)) for _ in range(24)],'full_width_additions')
    full={};matched=[]
    for b in (1,4,8,16,32,64,1279):
        lo=-(1<<(b-1));hi=(1<<(b-1))-1
        ds=[lo,hi,0,-1,rng.randint(lo,hi)]
        cases=[('batch',b,1,d,rng.randrange(p),rng.randrange(p)) for d in ds]
        out=trial(w,cases,'full_width_signed_products');full[str(b)]={'trials':len(out),'forward_gates_each':out[0]['forward_gates'],'logical_bits':out[0]['logical_bits'],'median_forward_seconds':statistics.median(x['forward_seconds'] for x in out),'median_inverse_seconds':statistics.median(x['inverse_seconds'] for x in out)}
        if b in (4,32,1279):
            ref=trial(w,[('batch',1,c[3]%p,c[4],c[5]) for c in cases],'matched_reference_products',True)
            assert [x['outputs'] for x in ref]==[x['outputs'] for x in out]
            matched.append({'b':b,'new':full[str(b)],'reference':{'trials':len(ref),'forward_gates_each':ref[0]['forward_gates'],'logical_bits':ref[0]['logical_bits'],'median_forward_seconds':statistics.median(x['forward_seconds'] for x in ref)}})
    # Reject one-step overflow and noncanonical operands before arithmetic.
    compact.write(8,HERE/'reject8.txt')
    for c in ['batch 4 1 -9 0 1','batch 4 1 8 0 1','batch 0 1 0 0 1','batch 9 1 0 0 1','add 255 0']:
        bad=subprocess.run([str(HERE/'signed_runner'),str(HERE/'reject8.txt')],input=(c+'\n').encode(),capture_output=True);assert bad.returncode!=0 and not bad.stdout;counts['invalid_input_rejections']+=1
    # Replay exactly the archived 13P raw stream weights, without regenerating duals.
    archive=json.loads((HERE/'phase13p_stream_receipt.json').read_text());events=archive['events'];rows=2*archive['k'];e=len(events)
    tail=[v for ev in events for v in (ev['delta'],*map(int,ev['supplied_weights']))]
    streams=[]
    for b in (4,32):
        case=('stream',b,rows,e,*([0]*rows),*tail)
        out,wall=execute(w,[case]);o=out[0];gates+=o['roundtrip_gates'];counts['continuous_stream_replays']+=1
        assert o['outputs']==list(map(int,archive['forward_residues']));digest=hashlib.sha256(b''.join(v.to_bytes(160,'little') for v in o['outputs'])).hexdigest();assert digest==archive['measurement_forward_sha256']
        streams.append(dict(b=b,**{k:v for k,v in o.items() if k!='outputs'},runner_wall_seconds=wall,forward_sha256=digest))
    # Same machine, same archived operands, actual full-width baseline replay.
    ref_tail=[v for ev in events for v in (ev['delta']%p,*map(int,ev['supplied_weights']))]
    ref,wall=execute(w,[('stream',rows,e,*([0]*rows),*ref_tail)],True);o=ref[0];reference_gates+=o['roundtrip_gates'];counts['reference_stream_replay']+=1
    assert o['outputs']==list(map(int,archive['forward_residues']))
    baseline=dict(**{k:v for k,v in o.items() if k!='outputs'},runner_wall_seconds=wall,forward_sha256=archive['measurement_forward_sha256'])
    # Recover from actual gate readout, not from the archived coefficient descriptor.
    from accelerated import Accelerated
    now=time.perf_counter();observer=Accelerated(k=archive['k']);setup=time.perf_counter()-now
    observer.state=list(map(int,archive['forward_residues'])) # overwritten by actual new gate output below
    out,wall=execute(w,[('stream',4,rows,e,*([0]*rows),*tail)]);gates+=out[0]['roundtrip_gates'];counts['continuous_stream_decode_replay']+=1
    observer.state=out[0]['outputs'];now=time.perf_counter();got=observer.recover(bound=7);decode=time.perf_counter()-now;assert got=={int(k):v for k,v in archive['recovered'].items()};counts['decoded_gate_measurement_states']+=1
    rec=dict(status='PASS',counts=dict(counts),total_verification_units=sum(counts.values()),optimized_executed_fredkins=gates,reference_executed_fredkins=reference_gates,total_executed_fredkins=gates+reference_gates,adder=compact.counts(w),reference_adder=reference_circuit.counts(w),full_width_adder={'trials':len(a),'median_forward_seconds':statistics.median(x['forward_seconds'] for x in a)},full_width_products=full,matched_products=matched,stream_replays=streams,matched_reference_stream=baseline,decoder_setup_seconds=setup,decode_seconds=decode,recovered={str(k):v for k,v in got.items()},elapsed_seconds=time.perf_counter()-t,scope='Actual Fredkin CPU simulation; signed inputs fixed declared b; full forward/inverse verification; archived raw weights replayed, generation not rerun or reversed; observer and decoder conventional; no hardware claim.')
    (HERE/'receipt.json').write_text(json.dumps(rec,indent=2)+'\n');print(json.dumps(rec,indent=2))
if __name__=='__main__':main()
