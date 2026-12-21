// Standalone geometry/interface audit. Original source data are not included.
// node audit.js tables.json c4a_v3_cert.json
const fs=require('node:fs');const crypto=require('node:crypto');
function audit(t,c){
  const ck=(p,m)=>{if(!p)throw Error(m)};
  const bit=i=>1<<i, bits=(m,n=16)=>Array.from({length:n},(_,i)=>i).filter(i=>m&bit(i)), pc=m=>bits(m).length, subset=(a,b)=>(a&b)===a;
  const edges=new Map(), key=(p,d)=>`${p}:${d}`;
  const active=[1,16,18,64,69];
  ck(t.stars.length===187,"stars");
  for(const [s,[side,p,arms]] of t.stars.entries()){
    ck(side===0||side===1,"side");
    for(const d of arms){
      const lower=p-side*bit(d),k=key(lower,d);
      ck(!(lower&bit(d))&&pc(lower)<=4&&!edges.has(k),"old edge");
      edges.set(k,{s,side,d,arms,old:true});
    }
  }
  ck(edges.size===400,"old size");
  const used=new Set;
  for(const [p,d,e,g,j] of c.extra_base){
    ck(Number.isInteger(j)&&j>=2&&e!==g&&!used.has(e)&&!used.has(g)&&!active.includes(e)&&!active.includes(g)&&t.stars[e][2].length===1,"joined width or active star overlap");
    ck(!(p&bit(d))&&pc(p)<=4&&!edges.has(key(p,d)),"extra edge");
    used.add(e);used.add(g);edges.set(key(p,d),{old:false});
  }
  ck(edges.size===423&&used.size===46,"joined graph size");
  const R=[],L=[];
  const PR=[0,1,2,3,4,7], mask=a=>a.reduce((m,i)=>m|bit(i),0), PRm=mask(PR), PLm=mask([0,4,7]), nonP=[1,2,3,5,6,8];
  for(let i=0;i<PR.length;i++)for(let j=i+1;j<PR.length;j++){
    const a=PR[i],b=PR[j],P=PRm^bit(a)^bit(b),first=edges.get(key(P,a)),other=edges.get(key(P,b));
    if(!first)continue;
    ck(!other&&first.old&&first.d===first.arms[0],"R intersection ambiguity");
    R.push([a-6,b-6,first.s]);
  }
  for(let i=0;i<nonP.length;i++)for(let j=i+1;j<nonP.length;j++){
    const a=nonP[i],b=nonP[j],first=edges.get(key(PLm|bit(a),b)),other=edges.get(key(PLm|bit(b),a));
    if(!first)continue;
    ck(!other&&first.old&&first.d===first.arms.at(-1),"L intersection ambiguity");
    L.push([a-3,b-3,first.s]);
  }
  ck(JSON.stringify(R)===JSON.stringify([[-4,-3,18],[-3,-2,16],[-2,1,1]]),"R hit set");
  ck(JSON.stringify(L)===JSON.stringify([[-2,-1,18],[-1,0,64],[0,3,69]]),"L hit set");
  let delayChecks=0,comparisons=0,twoCycles=0,threeCycles=0,highSubset=0,lowUpper=0,scaledSum=0n;
  const maxH=Math.max(...t.layers.flat().map(x=>x[2]));
  const layers=t.layers.map((layer,k)=>{
    ck(layer.length===[67,244][k],"layer count");
    const list=layer.map(([p,d,h])=>{
      const P=(p<<k)|(k?1:0),D=d+k,Q=P|bit(D);
      ck(pc(P)===6+k&&!(P&bit(D)),"guard rank");
      const H=bits(P).reduce((z,x,i)=>z+x-i,0)+D+1-pc(P&(bit(D)-1));
      ck(H===h,"delay mismatch");delayChecks++;scaledSum+=1n<<BigInt(maxH-h);
      return {P,D,Q};
    });
    ck(new Set(list.map(x=>x.P)).size===list.length&&new Set(list.map(x=>x.Q)).size===list.length,"guard endpoint injectivity");
    const adj=list.map((x,i)=>list.flatMap((y,j)=>i!==j&&subset(y.P,x.Q)?[j]:[]));
    for(let i=0;i<list.length;i++)for(const j of adj[i]){
      ck(!adj[j].includes(i),"guard 2-cycle");twoCycles++;
      for(const k of adj[j]){ck(!adj[k].includes(i),"guard 3-cycle");threeCycles++;}
    }
    return list;
  });
  ck(scaledSum*65536n===95437n*(1n<<BigInt(maxH)),"guard mass");
  for(const l of layers[0])for(const h of layers[1]){
    comparisons++;
    ck(l.Q!==h.P,"guard low-high endpoint");lowUpper++;
    if(subset(l.P,h.P)){highSubset++;const [a]=bits(h.P^l.P);ck(h.D<a,"guard high extension");}
  }
  const layouts=[];
  for(const [str,B] of Object.entries(c.jB)){
    const j=+str;ck(Number.isInteger(B)&&B>1&&j>0,"B invalid");
    const N=j*(B-1),m=Math.floor(N/B),h=N%B;
    ck(m>=1&&h>0&&m+1<=j,"balanced sizes");
    const lengths=Array.from({length:B},(_,i)=>Math.floor((N+i)/B));
    ck(lengths.reduce((a,b)=>a+b,0)===N,"length sum");
    ck(lengths.filter(x=>x===m+1).length===h&&lengths.every(x=>x===m||x===m+1),"balanced shape");
    const P=BigInt(m)**BigInt(B-h)*BigInt(m+1)**BigInt(h);
    const W=BigInt(B-h)*(P/BigInt(m))+BigInt(h)*(P/BigInt(m+1));
    const direct=lengths.reduce((a,k)=>a+P/BigInt(k),0n);
    ck(W===direct&&W>0n,"placement count");
    layouts.push({j,B,short:m,short_count:B-h,long:m+1,long_count:h,holes:B-1,placements_digits:W.toString().length});
  }
  return {edges:edges.size,active_unpaired:active,normalized_R_pairs:15,normalized_L_pairs:15,R,L,guard_delay_checks:delayChecks,guard_low_high_comparisons:comparisons,guard_low_upper_checks:lowUpper,guard_high_extension_checks:highSubset,guard_nontrivial_edges_checked_for_2cycles:twoCycles,guard_two_step_paths_checked_for_3cycles:threeCycles,guard_mass:"95437/65536",layouts};
}
const raw=process.argv.slice(2).map(p=>fs.readFileSync(p));
const hashes=raw.map(b=>crypto.createHash('sha256').update(b).digest('hex'));
if(JSON.stringify(hashes)!==JSON.stringify(['d16da24a2cca4162cc6371b3d47009007a584d21e3bf7f8b7e1f9d9999afee8f','7c3db033aef5bfec777d50e45396cf9d45deb0a319d19aa9415174da94bb2b17']))throw Error('source digest mismatch');
console.log(JSON.stringify(audit(...raw.map(b=>JSON.parse(b))),null,2));
