// Custom adapter, not an upstream Aquarius kernel. Fixed slot metadata, step=1.
// Word state is resident in XYZ coordinates between gates; scratch words are local variables.
@group(0) @binding(4) var<storage, read> gate_words: array<u32>;
@group(0) @binding(5) var<storage, read_write> coord: array<vec4<f32>>;
@group(0) @binding(6) var<storage, read_write> io_words: array<u32>;
@group(0) @binding(7) var<storage, read_write> failures: atomic<u32>;
fn pb(w:u32)->u32 { return (w+1u)*2654435761u; }
fn lb(w:u32)->u32 { return (w+1u)*2246822519u; }
fn get_word(w:u32)->u32 {
  let p=coord[w]; let st=decode_pass_h(LocalCoords5DH(p.x,p.y,p.z,0.0,0.0),pb(w),lb(w),u_cfg.dims.y);
  if (st.sh != 0u || st.kp > 65535u || st.kl > 65535u) { atomicAdd(&failures,1u); }
  return (st.kp & 65535u)|((st.kl & 65535u)<<16u);
}
fn put_word(w:u32,x:u32) {
  let p=encode_pass_h(LocalParticleStateH(x&65535u,x>>16u,0u,0u),pb(w),lb(w),u_cfg.dims.y);
  coord[w]=vec4<f32>(p.xv,p.yv,p.zv,0.0);
  if (get_word(w)!=x) { atomicAdd(&failures,1u); }
}
@compute @workgroup_size(64)
fn init(@builtin(global_invocation_id) gid:vec3<u32>) { if(gid.x<u_cfg.dims.x){put_word(gid.x,io_words[gid.x]);} }
@compute @workgroup_size(64)
fn readout(@builtin(global_invocation_id) gid:vec3<u32>) { if(gid.x<u_cfg.dims.x){io_words[gid.x]=get_word(gid.x);} }
@compute @workgroup_size(1)
fn run_chunk() {
  for(var k=0u;k<256u;k++) {
    let c=gate_words[3u*k]; if(c==0xffffffffu){break;}
    let a=gate_words[3u*k+1u]; let b=gate_words[3u*k+2u];
    let wc=c>>5u; let wa=a>>5u; let wb=b>>5u;
    if(wc>=u_cfg.dims.x || wa>=u_cfg.dims.x || wb>=u_cfg.dims.x || c==a || c==b || a==b){atomicAdd(&failures,1u);continue;}
    let cv=get_word(wc); if(((cv>>(c&31u))&1u)==0u){continue;}
    var av=get_word(wa); var bv=av; if(wb!=wa){bv=get_word(wb);}
    if(((av>>(a&31u))&1u)==((bv>>(b&31u))&1u)){continue;}
    if(wa==wb){put_word(wa,av^(1u<<(a&31u))^(1u<<(b&31u)));}
    else {put_word(wa,av^(1u<<(a&31u)));put_word(wb,bv^(1u<<(b&31u)));}
  }
}

// Matched serial packed-u32 baseline: same trace, same batching, no coordinate encoding.
@compute @workgroup_size(1)
fn run_chunk_packed() {
  for(var k=0u;k<256u;k++) {
    let c=gate_words[3u*k]; if(c==0xffffffffu){break;}
    let a=gate_words[3u*k+1u]; let b=gate_words[3u*k+2u];
    let wc=c>>5u; let wa=a>>5u; let wb=b>>5u;
    if(wc>=u_cfg.dims.x || wa>=u_cfg.dims.x || wb>=u_cfg.dims.x || c==a || c==b || a==b){atomicAdd(&failures,1u);continue;}
    let cv=io_words[wc]; if(((cv>>(c&31u))&1u)==0u){continue;}
    let av=io_words[wa]; var bv=av; if(wb!=wa){bv=io_words[wb];}
    if(((av>>(a&31u))&1u)==((bv>>(b&31u))&1u)){continue;}
    if(wa==wb){io_words[wa]=av^(1u<<(a&31u))^(1u<<(b&31u));}
    else {io_words[wa]=av^(1u<<(a&31u));io_words[wb]=bv^(1u<<(b&31u));}
  }
}
