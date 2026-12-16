// Independent RREF/canonical-lift audit of the original and reversed-complement tables.
// Run: node verify_reader_rref.cjs FlagTable.lean
const fs=require('fs'),crypto=require('crypto');
const check=(x,m)=>{if(!x)throw new Error(m)};
const sha=(a,h)=>crypto.createHash(a).update(h).digest('hex');
const raw=fs.readFileSync(process.argv[2]);
check(sha('sha256',raw)==='735c11d69be4a5001eb8c19f93e4216a599132d0a6e5321cf35bf6804d481b52','source SHA256');
check(sha('sha1',Buffer.concat([Buffer.from("blob "+raw.length+"\0"),raw]))==='57f231d7846da6195f0bce23b5779efb80757313','source blob');
const masks=raw.toString().match(/def outgoing\s*:[^\n]*#\[([\s\S]*?)\]/)[1].match(/\d+/g).map(Number);
const pop=x=>{let s=0;while(x){x&=x-1;s++}return s};
const seq=(n)=>Array.from({length:n},(_,i)=>i);
const members=(p)=>seq(7).filter(i=>p&(1<<i));
const parity=x=>pop(x)%2;
const bin=seq(128).map(x=>1n<<BigInt(x));
const toMask=xs=>xs.reduce((s,v)=>s|bin[v],0n);
const rref=[];
for(let p=0;p<128;p++){
  const piv=members(p),free=members(127^p),rank=piv.length;
  const opts=piv.map(i=>{const f=free.filter(j=>j>i);return seq(1<<f.length).map(m=>(1<<i)|f.reduce((a,j,k)=>a|(((m>>k)&1)<<j),0))});
  function recur(rows,k){if(k===rank){let vec=[0];for(const v of rows)vec=vec.concat(vec.map(w=>w^v));rref.push({p,vec,mask:toMask(vec)});return}for(const v of opts[k])recur([...rows,v],k+1)}
  recur([],0);
}
check(rref.length===29212,'RREF count');const spaces=new Map(rref.map(o=>[o.mask,o]));check(spaces.size===29212,'duplicate space');
const rad=[2,5,5,2,2],wid=[1,2,2,1,1],base=[0,1,4,7,8],sub=[1,3,5,9,15];
const edges=[];for(let i=0;i<200;i++){let n=i,p=rad.map(r=>{let v=n%r;n=Math.floor(n/r);return v});for(let d=0;d<9;d++)if(masks[i]&(1<<d)){let j=base.findLastIndex(b=>b<=d),q=p.slice();q[j]=p[j]===0?d-base[j]+1:4;edges.push([p.map(v=>sub[v]),q.map(v=>sub[v])])}}
check(edges.length===114,'edge count');
function orthReverse(x,w){let z=0;for(let v=0;v<(1<<w);v++){let ok=true;for(let u=0;u<(1<<w);u++)if((x&(1<<u))&&parity(u&v))ok=false;if(ok){let q=0;for(let j=0;j<w;j++)q|=((v>>j)&1)<<(w-1-j);z|=1<<q}}return z}
const key=x=>x.reduce((a,v,i)=>a|(v<<(4*i)),0);
const dual=p=>p.map((x,i)=>orthReverse(x,wid[i])).reverse();
function audit(widths,es){
 let off=0;const bs=widths.map(w=>{let q={off,w,mask:((1<<w)-1)<<off};off+=w;return q});
 const out=new Map,inc=new Map;
 for(const [p,q] of es){const d=p.findIndex((v,i)=>v!==q[i]);const x=key(p),y=key(q);if(!out.has(x))out.set(x,[]);if(!inc.has(y))inc.set(y,[]);out.get(x).push({p:q,d});inc.get(y).push({p,d});}
 for(const t of [out,inc])for(const v of t.values())check(v.length<=2&&v.every(e=>e.d===v[0].d),'degree/common block');
 for(const x of rref){x.prof=bs.map(({off,mask})=>x.vec.reduce((l,v)=>(v&((1<<off)-1))?l:l|(1<<((v&mask)>>off)),0));x.key=key(x.prof)}
 const zero=seq(128).map(n=>toMask(seq(128).filter(v=>parity(n&v)===0)));
 const stats={normal_charts:0,hyperplane_pairs:0,selected_pairs:0,inside_pairs:0,outside_pairs:0,canonical_lift_comparisons:0,constant_reader_counterexamples:0};
 function reader(U,px){const e=px&~U.p,ps=inc.get(U.key),d=ps[0].d,{off,w,mask}=bs[d];if(e&mask){check(w===2&&pop(U.prof[d])===2,'inside line');let p=U.prof.slice();p[d]=1;const choices=out.get(key(p)).map(o=>o.p[d]).sort((a,b)=>a-b);check(choices.includes(U.prof[d]),'inside membership');return {bit:choices.indexOf(U.prof[d]),d,e}}let all=0;for(const e of ps)all|=e.p[d];let avail=U.prof[d]&~all;check(avail,'cover');let local=Math.log2(avail&-avail);let z=(local<<off)&U.p;let vv=U.vec.filter(v=>(v&U.p)===z);check(vv.length===1,'canonical lift');return {bit:Number(Boolean(vv[0]&e)),d,e,z};}
 for(const X of rref){if(pop(X.p)<2)continue;const ns=[];for(let n=X.p;n;n=(n-1)&X.p){const U=spaces.get(X.mask&zero[n]);check((X.p&~U.p)===(1<<(31-Math.clz32(n))),'normal last');ns.push({n,U});}stats.normal_charts+=ns.length;
 for(let i=0;i<ns.length;i++)for(let j=i+1;j<ns.length;j++){stats.hyperplane_pairs++;const {n:a,U}=ns[i],{n:b,U:V}=ns[j],S=spaces.get(U.mask&V.mask),o=out.get(S.key);if(!o)continue;let allowed=o.map(q=>key(q.p));if(!allowed.includes(U.key)||!allowed.includes(V.key))continue;stats.selected_pairs++;let x=reader(U,X.p),y=reader(V,X.p);check(x.bit!==y.bit&&x.d===y.d&&x.d===o[0].d,'collision');let {mask}=bs[x.d];check(Boolean(x.e&mask)===Boolean(y.e&mask),'branch split');if(x.e&mask){stats.inside_pairs++;check(S.prof[x.d]===1&&U.prof[x.d]!==V.prof[x.d],'inside distinct');}else{stats.outside_pairs++;check(x.e===y.e&&x.e>mask&&x.z===y.z,'outside order/chart');check(parity(a&x.z)===x.bit&&parity(b&y.z)===y.bit&&parity((a^b)&x.z)===1,'normal/lift equivalence');stats.canonical_lift_comparisons+=2;stats.constant_reader_counterexamples++;}}}
 return stats;
}
const original=audit(wid,edges),reverse=audit(wid.slice().reverse(),edges.map(([p,q])=>[dual(q),dual(p)]));
console.log(JSON.stringify({actual_subspaces:spaces.size,original,dual:reverse},null,2));
