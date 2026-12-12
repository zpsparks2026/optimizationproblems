import {readFileSync} from 'node:fs';
import {join} from 'node:path';
const specs=[
  [
    "conventional/energy.tsv",
    "81846e984b1c2f2a72be554a9899988bc96b775d"
  ],
  [
    "conventional/analytic-results.json",
    "8ed6c8ee21080cc6670bd18af07d62c13dc45c91"
  ],
  [
    "panel-bridge/fresh_all70.tsv",
    "81846e984b1c2f2a72be554a9899988bc96b775d"
  ],
  [
    "panel-bridge/FRESH_ANALYTIC_ALLOWANCE.json",
    "8ed6c8ee21080cc6670bd18af07d62c13dc45c91"
  ],
  [
    "panel-bridge/panel_bridge.mjs",
    "1baaee0f8c0f3409fc25cddc67e439b672824e44"
  ],
  [
    "fresh-panel/gate_input.json",
    "9420e0247d760b1b8afef48d1e40f041417590c6"
  ],
  [
    "direct-panel/direct_replay.mjs",
    "4addd5bd7333a52bf0cf8a7bcd03b20dfa70018e"
  ],
  [
    "fresh-panel/results.json",
    "c551ecc298954b331a662ed82a7ce06c9b974936"
  ]
];
function integrate(specs, files) {
 const req=(v,m)=>{if(!v)throw Error(m)};
 const bytes=s=>{let a=[];for(let c of s){let n=c.codePointAt(0);if(n<128)a.push(n);else if(n<2048)a.push(192|(n>>6),128|(n&63));else if(n<65536)a.push(224|(n>>12),128|((n>>6)&63),128|(n&63));else a.push(240|(n>>18),128|((n>>12)&63),128|((n>>6)&63),128|(n&63))}return a};
 function sha1(a){a=a.slice();let len=BigInt(a.length)*8n;a.push(128);while(a.length%64!==56)a.push(0);for(let i=7;i>=0;i--)a.push(Number((len>>BigInt(i*8))&255n));let h=[0x67452301,0xefcdab89,0x98badcfe,0x10325476,0xc3d2e1f0];const rol=(x,n)=>(x<<n)|(x>>>(32-n));for(let b=0;b<a.length;b+=64){let w=[];for(let j=0;j<16;j++){let k=b+4*j;w.push((a[k]<<24)|(a[k+1]<<16)|(a[k+2]<<8)|a[k+3])}for(let j=16;j<80;j++)w.push(rol(w[j-3]^w[j-8]^w[j-14]^w[j-16],1));let [x,y,z,u,v]=h;for(let j=0;j<80;j++){let f,k;if(j<20){f=(y&z)|(~y&u);k=0x5a827999}else if(j<40){f=y^z^u;k=0x6ed9eba1}else if(j<60){f=(y&z)|(y&u)|(z&u);k=0x8f1bbcdc}else{f=y^z^u;k=0xca62c1d6}let t=(rol(x,5)+f+v+k+w[j])|0;v=u;u=z;z=rol(y,30);y=x;x=t}h=h.map((s,i)=>(s+[x,y,z,u,v][i])|0)}return h.map(s=>(s>>>0).toString(16).padStart(8,"0")).join("")}
 const blob=s=>{let a=bytes(s);return sha1(bytes("blob "+a.length+"\0").concat(a))};
 req(sha1(bytes(""))==="da39a3ee5e6b4b0d3255bfef95601890afd80709","sha1 empty");
 req(sha1(bytes("abc"))==="a9993e364706816aba3e25717850c26c9cd0d89d","sha1 abc");
 function verify(f){for(let [p,h] of specs)req(typeof f[p]==="string"&&blob(f[p])===h,"source identity: "+p);req(f[specs[0][0]]===f[specs[2][0]],"energy link");req(f[specs[1][0]]===f[specs[3][0]],"allowance link")}
 verify(files);
 function createHash(algorithm){req(algorithm==="sha1","algorithm");let a=[];return {update(s){a=a.concat(typeof s==="string"?bytes(s):s.data);return this},digest(fmt){req(fmt==="hex","format");return sha1(a)}}}
 function cli(src,args,fs){let out=[];const readFileSync=(p,enc)=>{req(typeof fs[p]==="string","missing "+p);let s=fs[p];return enc?s:{length:bytes(s).length,data:bytes(s),toString:()=>s}};
 let body=src.replace(/^import[^\n]*\n/gm,"");req(!/^\s*import\s/m.test(body),"unhandled import");
 new Function("readFileSync","createHash","process","console",body)(readFileSync,createHash,{argv:["node","script",...args]},{log:s=>out.push(s)});req(out.length===1,"unexpected stdout");return JSON.parse(out[0])}
 let panel=cli(files[specs[4][0]],[specs[5][0],specs[0][0],specs[1][0]],files);
 let gate=JSON.parse(files[specs[5][0]]);req(panel.fail===0&&panel.passes===768&&panel.rows.length===768,"panel coverage");req(panel.rows.every((r,i)=>r.i===i&&r.cap===gate.caps[i]),"panel identity");
 let tail=cli(files[specs[6][0]],[specs[5][0]],files);
 let old=JSON.parse(files[specs[7][0]]).result;for(let [k,v] of Object.entries(old))if(k!=="scope")req(tail[k]===v,"archived tail mismatch "+k);
 const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a||1n}, Q=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);req(d>0n,"denominator");let g=gcd(n,d);return[n/g,d/g]},add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),parse=s=>Q(...s.split("/")),str=a=>a.map(String).join("/");
 function endpoint(n,f){n=parse(n);f=parse(f);req(n[0]>=0n&&f[0]>=0n,"negative tail");let h=Q(88263349n,10n**8n),k=Q(1779706022902n,10n**12n),pi=Q(3141592653589794n,10n**15n),g=add(add(h,neg(n)),neg(f)),m=add(mul(mul(Q(2n),k),g),neg(pi));req(g[0]>0n&&m[0]>0n,"strict endpoint fails");return {published_head:str(h),gamma:str(g),strict_margin:str(m)}}
 const ep=endpoint(tail.near_out,tail.far_out);
 const controls=[];function reject(label,fn){let err;try{fn()}catch(e){err=String(e)}req(err,"control accepted "+label);controls.push({label,error:err})}
 for(let [p] of specs){reject("byte mutation "+p,()=>verify({...files,[p]:files[p]+" "}));reject("missing "+p,()=>{let f={...files};delete f[p];verify(f)})}
 reject("actual panel CLI pinned gate mutation",()=>cli(files[specs[4][0]],[specs[5][0],specs[0][0],specs[1][0]],{...files,[specs[5][0]]:files[specs[5][0]]+" "}));
 reject("negative tail",()=>endpoint("-1/100000000000000",tail.far_out));reject("inflated near",()=>endpoint("1/1000",tail.far_out));
 return {source_blob_matches:specs.length,producer_bridge_links:2,panel_pass:768,tail_matches:Object.keys(old).length-1,near:tail.near_out,far:tail.far_out,...ep,adverse_controls:controls,sha1_vectors:2,panel_summary:{worstPanel:panel.worstPanel,worstRatioUpper:panel.worstRatioUpper,maxRadiusUpper:panel.maxRadiusUpper},scope:"Actual pinned JS CLI bodies executed with in-memory filesystem and SHA-1 adapter; Python wrapper semantics independently reproduced, not OS Python/Node subprocess execution. Archived outputs only, no primitive or full energy production, independent human review or native receipt."}
}
// invoke integrate(specs, files) with exact UTF-8 file contents keyed by relative paths.

const root=process.argv[2];if(!root)throw Error('usage: node integrated-replay.mjs PATH_TO_PINNED_OFFLINE_BUNDLE');
const files=Object.fromEntries(specs.map(([p])=>[p,readFileSync(join(root,p),'utf8')]));
console.log(JSON.stringify(integrate(specs,files),null,2));
