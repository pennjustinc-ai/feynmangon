import json,statistics,platform
from pathlib import Path
from observe import N,P
core=json.loads(Path('core.json').read_text());raw=json.loads(Path('raw.json').read_text());assert core['status']=='PASS_CORE' and raw['status']=='PASS'
counts=core['counts'];counts['full_width_raw_stencil_checks']=raw['verification_units'];bench={}
for k in (1,2,4,8,12):
    bench[str(k)]={}
    for mode in ('deterministic','direct'):
        rr=[r for r in core['runs'] if r['k']==k and r['mode']==mode];bench[str(k)][mode]=dict(median_decode_ms=statistics.median(r['decode_seconds']*1000 for r in rr),median_update_ms=statistics.median(r['update_seconds']*1000 for r in rr),register_bytes=rr[0]['packed_bytes'],actual_support=[r['actual_support'] for r in rr],degrees=[r['degree'] for r in rr])
r=dict(status='PASS',N=str(N),prime_bits=P.bit_length(),counts=counts,total_verification_units=sum(counts.values()),benchmarks=bench,raw_stencil=raw,core_elapsed_seconds=core['elapsed_seconds'],runs=core['runs'],environment=platform.platform(),scope='cut-free 2k linear identifiability; bounded integer output and promised model; inherited root splitting retry cap; measured CPU only; no GPU, gate-level synthesis, independent replication or hardware advantage')
Path('receipt.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps({k:v for k,v in r.items() if k not in ('N','runs')},indent=2))
