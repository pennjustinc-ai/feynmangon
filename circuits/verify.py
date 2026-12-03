import random,time,json,hashlib
from pathlib import Path
from machine import *
R=random.Random(707);rec={'mode':'independent Fredkin simulation; external reversible instruction schedule','full_width':W,'operations':{},'programs':0,'instruction_checks':0,'sum_round_trips':0,'direct_enumeration_checks':0}
def digest(st):return hashlib.sha256(json.dumps(st,sort_keys=True).encode()).hexdigest()
def check_step(m,st,ins,back=False):
    expect=reference(st,ins,back);m.step(ins,back);m.assert_clean();assert m.snapshot()==expect,(ins,back);rec['instruction_checks']+=1;return expect

def sample(i,o,L,scale,duplicate=True):
    st={k:0 for k in REGS};st.update(i=i,origin=o,length=L,scale=scale,k=N-1,j=N//2,payload=R.getrandbits(32),dist=R.getrandbits(W),sum=R.getrandbits(Z),hits=1,free=2,lane=0)
    p=i>>p4.S;st[f'r{p}_0']=p4.pack(i,0xdeadbeef);st[f'r{p}_1']=p4.pack(i if duplicate else min(N-1,((p+1)<<p4.S)-1),0x12345678)
    other=(p+1)%p4.SHARDS;st[f'r{other}_0']=p4.pack(other<<p4.S,0xffffffff)
    st['incoming']=p4.pack(i,0x87654321);return st

def main():
    t=time.perf_counter()
    for op in ('MOVE','DIST','READ','FREE','SWAP','GEN','CORRECT'):
        s=small_spec(op);rec['operations'][op]={'gates':len(s['gates']),'local_rails':s['wires']};print(op,rec['operations'][op],flush=True)
    for scale in range(8):
        for j,(i,o,L) in enumerate(((N-2,N//2,5),(0,N-1,N),(N//2,0,0),(R.randrange(N),R.randrange(N),R.randrange(1,25)))):
            st=sample(i,o,L,scale,j%2==0);m=Machine(st,coord=(j%2==1));before=m.snapshot()
            st=check_step(m,st,('SUM',));st=check_step(m,st,('SUM',),True);assert st==before;rec['sum_round_trips']+=1
            if L<100:
                mm=masks(st);want=sum(p5.word((i+k)%N,o,p5.SHIFTS[scale])^mm.get((i+k)%N,0) for k in range(L));assert want==corrected_sum(st);rec['direct_enumeration_checks']+=1
        rec['operations'][f'SUM_{scale}']={'gates':2*len(sum_spec(scale)['gates'])+len(small_spec('CORRECT')['gates']),'shared_peak_rails':m.peak};print('scale',scale,rec['operations'][f'SUM_{scale}'],flush=True)
    for coord in (False,True):
        st=sample(N-1,0,12,0);initial=st.copy();m=Machine(st,coord);p=[('GEN',),('READ',),('FREE',),('DIST',),('SUM',),('SWAP',),('SUM',),('MOVE',),('SCALE',1),('GEN',),('XOR','length',12^N),('SUM',),('INV',('MOVE',)),('SWAP',),('READ',)]
        for ins in p:st=check_step(m,st,ins)
        final=st.copy()
        for ins in reversed(p):st=check_step(m,st,ins,True)
        assert st==initial;rec['programs']+=1;rec.setdefault('program_receipts',[]).append({'coordinate_codes':coord,'instructions':len(p),'gates_forward_and_reverse':m.gates,'peak_rails':m.peak,'initial_sha256':digest(initial),'forward_sha256':digest(final),'restored_sha256':digest(st)})
    rec['elapsed_seconds']=time.perf_counter()-t;rec['persistent_bits']=sum(REGS.values());rec['persistent_rails']=2+2*rec['persistent_bits'];Path(__file__).with_name('receipt.json').write_text(json.dumps(rec,indent=2));print(json.dumps(rec,indent=2),flush=True)
if __name__=='__main__':main()
