/* Original independent checker; input is not redistributed. */
function audit(t){
 const ck=(v,msg)=>{if(!v)throw Error(msg)};
 const keys=o=>Object.keys(o).map(Number).sort((a,b)=>a-b), set=a=>new Set(a), eq=(a,b)=>a.size===b.size&&[...a].every(x=>b.has(x));
 const negsum=(a,b)=>{let c=0,p=1;for(let i=0;i<7;i++,p*=3){c+=((6-a%3-b%3)%3)*p;a=Math.floor(a/3);b=Math.floor(b/3)}return c};
 const lines=A=>{const a=[...A].sort((x,y)=>x-y),s=set(a),l=[];for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++){let c=negsum(a[i],a[j]);if(c>a[j]&&s.has(c))l.push([a[i],a[j],c])}return l};
 const support=L=>set(L.flat()), fibre=(o,k)=>keys(o).filter(x=>o[x]===k);
 const cols=L=>L.every(row=>row.reduce((s,x)=>s+x,0)%3===0);
 const O=keys(t.ordinary).concat(t.ordinary_isolated), M=keys(t.marked), P=set(t.positive);
 ck(set(O).size===200&&M.length===183&&P.size===100&&[...P].every(x=>O.includes(x)),"alphabet size");
 const OL=lines(O),ML=lines(M);
 ck(eq(support(OL),set(keys(t.ordinary))),"O isolates");
 ck(cols(OL.map(l=>l.map(x=>t.ordinary[x])))&&OL.every(l=>new Set(l.map(x=>t.ordinary[x])).size===3),"O transversal");
 ck(OL.every(l=>l.every(x=>P.has(x)===P.has(l[0]))),"O sign");
 ck(cols(ML.map(l=>l.map(x=>t.marked[x]))),"M colouring");
 const inner=[];
 for(const [sign,table] of [[1,t.plus],[-1,t.minus]]){
  const A=fibre(t.marked,sign),L=lines(A),B=keys(table);
  ck(A.length===83&&B.length===59&&B.every(x=>A.includes(x)),"outer marked");
  ck(eq(support(L),set(B)),"outer marked isolated");
  ck(cols(L.map(l=>l.map(x=>table[x]))),"inner zero-sum colouring");
  const Z=fibre(table,0);ck(Z.length===1,"inner zero");
  const pairs=[];
  for(const s of [-1,1]){const C=fibre(table,s),LC=lines(C), endpoints=set();
   ck(C.length===29,"inner 29");
   const deg=new Map();for(const l of LC)for(const x of l)deg.set(x,(deg.get(x)||0)+1);
   const centers=[...deg].filter(([x,n])=>n===11).map(([x])=>x);
   ck(LC.length===11&&centers.length===1,"11-line centre");
   for(const l of LC){ck(l.includes(centers[0]),"centre missing");const e=l.filter(x=>x!==centers[0]);ck(e.every(x=>!endpoints.has(x)),"repeated endpoint");e.forEach(x=>endpoints.add(x))}
   ck(endpoints.size===22&&C.length-endpoints.size-1===6,"inner pair or isolates");
   pairs.push({sign:s,lines:LC.length,isolated:6})
  }
  inner.push({sign,lines:L.length,isolated:24,pairs})
 }
 const Mid=fibre(t.marked,0), I=set([9,18,81,162]), digit=(a,i)=>Math.floor(a/3**i)%3, lab=a=>(digit(a,1)+digit(a,6))%3;
 const midL=lines(Mid), mf=[0,1,2].map(j=>Mid.filter(x=>lab(x)===j));
 ck(mf.map(x=>x.length).join()==="9,4,4","middle sizes");ck([...I].every(x=>mf[0].includes(x)),"I lies in zero");
 ck(midL.every(l=>!l.some(x=>I.has(x))||l.every(x=>lab(x)===lab(l[0]))),"active support");
 ck(lines(mf[1]).length===0&&lines(mf[2]).length===0,"outer mid caps");
 const zeroL=lines(mf[0]);ck(zeroL.length===4&&zeroL.every(l=>l.includes(0))&&support(zeroL).size===9,"middle zero pairs");
 ck(zeroL.filter(l=>l.filter(x=>x!==0).every(x=>I.has(x))).length===2,"I pair count");
 const forbidden=set();for(const a of M)for(const b of O)forbidden.add(negsum(a,b));
 const U=Array.from({length:2187},(_,i)=>i).filter(x=>!forbidden.has(x)), Us=set(U);
 ck(U.length===229&&M.every(x=>Us.has(x))&&O.every(x=>!Us.has(x)),"U size/interface");
 const OO=set(O);let markedCross=0;for(const a of U)for(const b of U)if(OO.has(negsum(a,b)))markedCross++;
 ck(markedCross===0,"U U O");
 const bad=set();for(const a of O)for(const b of O)if(P.has(a)===P.has(b))bad.add(negsum(a,b));
 const V=U.filter(x=>!bad.has(x));ck(V.length===88&&V.filter(x=>M.includes(x)).length===56,"V size");
 return {ordinary:{points:O.length,proper_lines:OL.length,isolated:64,signs:P.size},marked:{points:M.length,proper_lines:ML.length,outer_fibres:inner,middle:{proper_lines:midL.length,zero_lines:zeroL.length,active_exempt:I.size}},interfaces:{U:U.length,V:V.length,V_intersect_M:56,UUO_pair_checks:U.length**2,OO_sign_pair_checks:O.length**2},original_special:"not in supplied tables; still imported"}
}
if(require.main===module){const fs=require('fs'),crypto=require('crypto');const raw=fs.readFileSync(process.argv[2]);if(crypto.createHash('sha256').update(raw).digest('hex')!=='d16da24a2cca4162cc6371b3d47009007a584d21e3bf7f8b7e1f9d9999afee8f')throw Error('source hash');console.log(JSON.stringify(audit(JSON.parse(raw)),null,2));}
