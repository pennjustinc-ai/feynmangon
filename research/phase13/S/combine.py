from pathlib import Path
from collections import Counter
import json
here=Path(__file__).resolve().parent
modes=('small','boundary','stream1','stream3','stream4','reject')
parts=[json.loads((here/f'{m}_receipt.json').read_text()) for m in modes]
counts=Counter(); experiments=[]
for p in parts:
    assert p['status']=='PASS';counts.update(p['counts']);experiments.extend(p['experiments'])
streams={str(r['window']):r for r in experiments if r['label']=='full_width_archived_stream_events'}
assert len({r['forward_sha256'] for r in streams.values()})==1
r0=streams['1'];comparison={}
for win,r in streams.items():
    comparison[win]=dict(gate_speedup=r0['forward_gates']/r['forward_gates'],gate_reduction=1-r['forward_gates']/r0['forward_gates'],forward_time_speedup=r0['forward_seconds']/r['forward_seconds'],wall_speedup=r0['runner_wall_seconds']/r['runner_wall_seconds'],logical_bit_increase=r['logical_bits']-r0['logical_bits'],power_and_table_speedup=r0['power_gates']/(r['power_gates']+r['table_gates']))
receipt=dict(status='PASS',counts=dict(counts),verification_units=sum(counts.values()),total_executed_fredkins=sum(p['total_executed_fredkins'] for p in parts),batch_elapsed_seconds=sum(p['elapsed_seconds'] for p in parts),streams=streams,comparison=comparison,experiments=experiments,scope='CPU Fredkin truth-table simulations for structured coefficient observation. Host recognizer, decoder and public template generation excluded from logical rail accounting. No arbitrary raw dual evaluator or hardware claim. Single matched full-stream execution per window.')
(here/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps({k:v for k,v in receipt.items() if k!='experiments' and k!='streams'},indent=2))
