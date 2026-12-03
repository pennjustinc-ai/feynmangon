import {readFileSync,writeFileSync} from 'node:fs';
import {resolve,join} from 'node:path';
import {pathToFileURL} from 'node:url';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';
import {performance} from 'node:perf_hooks';
const [trace='trace_full',kind='upstream-gate',checkout]=process.argv.slice(2);
assert(['upstream-gate','pass-d','pass-h'].includes(kind));
const hash=b=>createHash('sha256').update(b).digest('hex');
const gitHash=b=>createHash('sha1').update(`blob ${b.length}\0`).update(b).digest('hex');
const gatePath=checkout?resolve(checkout,'engine/src/reversible.ts'):resolve('reversible.ts');
const source=readFileSync(gatePath),gateBlob=gitHash(source);
assert.equal(gateBlob,'72ff627f4968be8f33c7c5806cadc918f4ba3172','Upstream source changed; audit before running');
const {cswap}=await import(pathToFileURL(gatePath));
const meta=JSON.parse(readFileSync(join(trace,'manifest.json'))),orig=readFileSync(join(trace,'initial.bin'));
assert.equal(hash(orig),meta.initial_sha256);assert.equal(orig.length,meta.wires);
let codec=null,codecBlob=null,coords=null,state=null,encodes=0,decodes=0;
if(kind!=='upstream-gate'){
  assert(checkout,'Provide Aquarius checkout path; no fallback');
  const r=resolve(checkout,'engine/runtime');const cp=join(r,'kernels/ts/geometry_runtime.mjs');
  codecBlob=gitHash(readFileSync(cp));assert.equal(codecBlob,'c06c60ddf861c48f498005db2907321b59646447','Codec source changed; audit before running');
  const mod=await import(pathToFileURL(cp));const f=mod.loadFixturesFromDir(join(r,'fixtures/geometry'));
  codec=kind==='pass-d'?mod.createPassDWordCodec(f.passD,{mode:'coordinate'}):mod.createPassHWordCodec(f.passH,{bp:18,bl:20,ks:65536,useVessel:true,mode:'coordinate'});
  assert.equal(codec.mode,'coordinate');
  coords=[];for(let w=0;w<Math.ceil(orig.length/32);w++){let x=0;for(let j=0;j<32;j++)x|=(orig[w*32+j]??0)<<j;coords.push(codec.encodeWord32(x>>>0,w,0));encodes++;assert.equal(codec.decodeWord32(coords[w],w,0)>>>0,x>>>0);decodes++;}
}else state=Uint8Array.from(orig);
function decode(){if(!codec)return state;const s=new Uint8Array(meta.wires);for(let w=0;w<coords.length;w++){const x=codec.decodeWord32(coords[w],w,0)>>>0;decodes++;for(let j=0;j<32&&w*32+j<s.length;j++)s[w*32+j]=(x>>>j)&1;}return s;}
function step(c,a,b){if(!codec){const [cc,aa,bb]=cswap(state[c],state[a],state[b]);state[c]=cc;state[a]=aa;state[b]=bb;return;}
  const ids=[c,a,b],words=new Map();for(const id of ids){const w=id>>>5;if(!words.has(w)){words.set(w,codec.decodeWord32(coords[w],w,0)>>>0);decodes++;}}
  const v=ids.map(id=>(words.get(id>>>5)>>>(id&31))&1),out=cswap(...v);
  for(let j=0;j<3;j++){const id=ids[j],w=id>>>5,k=id&31;words.set(w,((words.get(w)&~(1<<k))|(out[j]<<k))>>>0);}
  for(const [w,x] of words){coords[w]=codec.encodeWord32(x,w,0);encodes++;assert.equal(codec.decodeWord32(coords[w],w,0)>>>0,x);decodes++;}
}
const coordDigest=()=>{if(!codec)return null;const h=createHash('sha256');for(const c of coords)h.update(Buffer.from(c.buffer,c.byteOffset,c.byteLength));return h.digest('hex');};
const initialCoord=coordDigest();assert.equal(hash(decode()),meta.initial_sha256);
let calls=0;const t=performance.now();
function part(p,reverse){const data=readFileSync(join(trace,p.file));assert.equal(hash(data),p.sha256);assert.equal(data.length,p.gates*12);const g=new Uint32Array(data.buffer,data.byteOffset,data.length/4);for(let n=0;n<p.gates;n++){const j=3*(reverse?p.gates-1-n:n);step(g[j],g[j+1],g[j+2]);}calls+=p.gates;}
let n=0,checks=0;for(const p of meta.parts){part(p,false);n++;for(const check of meta.checkpoints.filter(q=>q.after_parts===n)){assert.equal(hash(decode()),check.sha256);checks++;}}
assert.equal(hash(decode()),meta.final_sha256);assert.deepEqual(Buffer.from(decode()),readFileSync(join(trace,'final.bin')));const forwardMs=performance.now()-t;
for(const p of [...meta.parts].reverse())part(p,true);assert.equal(hash(decode()),meta.initial_sha256);assert.deepEqual(Buffer.from(decode()),orig);const finalCoord=coordDigest();if(codec)assert.equal(finalCoord,initialCoord,'Coordinate bytes did not restore');
const r={profile:meta.profile,backend:kind,gate_blob:gateBlob,codec_blob:codecBlob,checkpoint_checks:checks,gates_forward_reverse:calls,rails:meta.wires,initial_sha256:meta.initial_sha256,forward_sha256:meta.final_sha256,restored_sha256:hash(decode()),coordinate_bytes:codec?coords.reduce((s,c)=>s+c.byteLength,0):null,coordinate_initial_sha256:initialCoord,coordinate_restored_sha256:finalCoord,codec_encodes:encodes,codec_decodes:decodes,forward_ms:forwardMs,total_ms:performance.now()-t};console.log(JSON.stringify(r,null,2));writeFileSync(`receipt_${meta.profile}_${kind}.json`,JSON.stringify(r,null,2));
