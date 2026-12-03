"""Export Phase 7 schedule into portable, fixed-width global Fredkin triples."""
import argparse,hashlib,json,sys
from array import array
from pathlib import Path
from machine import *
from verify import sample
P=argparse.ArgumentParser();P.add_argument('--profile',choices=['smoke','full'],default='full');P.add_argument('--output',default='trace');args=P.parse_args();root=Path(args.output);root.mkdir(exist_ok=True,parents=True)
assert sys.byteorder=='little'
class ExportMachine(Machine):
    def __init__(self,*a,**kw):super().__init__(*a,**kw);self.parts=[]
    def execute_spec(self,spec,aliases=None,back=False):
        aliases=aliases or {};localbase=2+2*sum(map(len,spec['registers'].values()));mapping=[0,1]+[0]*(localbase-2)
        for k,rs in spec['registers'].items():
            dest=self.regs[aliases.get(k,k)];assert len(rs)==len(dest)
            for a,z in zip(rs,dest):mapping[a]=z;mapping[a+1]=z+1
        need=self.base+spec['wires']-localbase;mapping.extend(range(self.base,need));g=spec['gates']
        self.write_part((tuple(mapping[x] for x in gate) for gate in (reversed(g) if back else g)))
        super().execute_spec(spec,aliases,back)
    def write_part(self,triples):
        data=array('I',(x for t in triples for x in t));name=f'{len(self.parts):03d}.bin';p=root/name;p.write_bytes(data.tobytes());self.parts.append({'file':name,'gates':len(data)//3,'sha256':hashlib.sha256(data.tobytes()).hexdigest()})
    def xor(self,k,mask):
        self.write_part((1,a,a+1) for j,a in enumerate(self.regs[k]) if mask>>j&1);super().xor(k,mask)

def digest(s):return hashlib.sha256(s).hexdigest()
initial=sample(N-1,0,12,0);m=ExportMachine(initial);orig=m.s[:];st=initial.copy();checks=[]
p=[('GEN',),('READ',),('FREE',),('DIST',),('SUM',),('SWAP',),('SUM',),('MOVE',),('SCALE',1),('GEN',),('XOR','length',12^N),('SUM',),('INV',('MOVE',)),('SWAP',),('READ',)] if args.profile=='full' else [('MOVE',),('DIST',),('GEN',)]
# Each expected state includes currently allocated scratch. Pad later with clean scratch for portable fixed state.
for ins in p:
    st=reference(st,ins);m.step(ins);m.assert_clean();assert m.snapshot()==st;checks.append((len(m.parts),m.s[:],ins));print(ins,m.gates,flush=True)
peak=m.peak
def pad(s):return s+bytearray([0,1])*((peak-len(s))//2)
(root/'initial.bin').write_bytes(pad(orig));(root/'final.bin').write_bytes(pad(m.s));meta={'profile':args.profile,'wires':peak,'gates':m.gates,'parts':m.parts,'initial_sha256':digest(pad(orig)),'final_sha256':digest(pad(m.s)),'checkpoints':[{'after_parts':n,'instruction':ins,'sha256':digest(pad(s))} for n,s,ins in checks]};(root/'manifest.json').write_text(json.dumps(meta,indent=2));print('exported',len(p),m.gates,peak,flush=True)
