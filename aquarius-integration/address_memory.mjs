import {resolve,join} from 'node:path';
import {pathToFileURL} from 'node:url';
import {readFileSync,writeFileSync} from 'node:fs';
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
const root=resolve(process.argv[2]);
const runtime=join(root,'engine/runtime');
const {loadFixturesFromDir,createPassDWordCodec,createPassHWordCodec}=await import(pathToFileURL(join(runtime,'kernels/ts/geometry_runtime.mjs')));
const {ParticleMemory}=await import(pathToFileURL(join(runtime,'src/memory.ts')));
const f=loadFixturesFromDir(join(runtime,'fixtures/geometry'));
const N=BigInt('3214875667906916125641509632201046058228737366015061217983983920246877929326519894576899925573182793842871050828019790428585302081399091596950210288136868939054086328158462417873968828550257355242766283808100139079401257180153144961045400908125384474167700862815788747696603992256423593384464606037041453619875976950740622387267774436549226661157803552111719602088095165706375543040');
const mask=0xffffffffn;
const words=x=>Array.from({length:40},(_,j)=>Number((x>>BigInt(32*j))&mask));
const joinWords=a=>a.reduce((x,w,j)=>x+(BigInt(w)<<BigInt(32*j)),0n);
const addresses=[0n,1n,N-1n,N-2n,N/2n,1n<<1267n];
for(let j=0;j<256;j++){let x=0n;for(let k=0;k<5;k++)x=(x<<256n)|BigInt('0x'+createHash('sha256').update(`fey9:${j}:${k}`).digest('hex'));addresses.push(x%N);}
const receipts=[];
for(const codec of [createPassDWordCodec(f.passD,{mode:'coordinate'}),createPassHWordCodec(f.passH,{bp:18,bl:20,ks:65536,useVessel:true,mode:'coordinate'})]){
 let directWords=0;
 for(let j=0;j<addresses.length;j++){
  const a=addresses[j], ws=words(a), step=(j*137)%900, base=j*40;
  const cs=ws.map((w,k)=>codec.encodeWord32(w,base+k,step));
  const restored=cs.map((p,k)=>codec.decodeWord32(p,base+k,step)>>>0);
  assert.deepEqual(restored,ws); assert.equal(joinWords(restored),a); directWords+=40;
 }
 // Native upstream RAM: logical undo uses retained history; coordinates and metadata are not asserted identical.
 const m=new ParticleMemory({codec,addrBits:8,pageWords:64,erasureMode:'reversible-log'});
 const load=()=>Array.from({length:40},(_,k)=>m.readWord(k));
 assert.equal(joinWords(load()),0n);
 let writes=0;
 for(const a of addresses){const mark=m.reversibleMark();for(const [k,w] of words(a).entries()){m.writeWordMasked(k,w,15);writes++;}assert.equal(joinWords(load()),a);assert.equal(m.uncomputeTo(mark),40);assert.equal(joinWords(load()),0n);}
 const s=m.stats();assert.equal(s.retainedAncillaBits,0n);assert.equal(s.discardedBits,0n);
 receipts.push({family:codec.family,address_roundtrips:addresses.length,direct_word_roundtrips:directWords,native_memory_write_undo_cycles:addresses.length,native_word_writes:writes,reported_retained_ancilla_bits:s.retainedAncillaBits.toString(),reported_discarded_bits:s.discardedBits.toString(),native_memory_mode:s.actualMode,allocated_particles:s.allocatedParticles,logical_state_only_restored:true});
}
console.log(JSON.stringify(receipts,null,2));writeFileSync('receipt_address_memory.json',JSON.stringify(receipts,null,2));
