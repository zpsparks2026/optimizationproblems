// Exact conditional-expectation scalar selection on the actual source node rule.
// Restricted four free physical leaves; finite test library, not a sample-based proof of rates.
function greedyForestTest(makeFiniteNode,source){
 const ck=(v,m)=>{if(!v)throw Error(m)}, mod=x=>(x%3+3)%3;
 let seed=0xb4c127a42e83ed51n,mask=(1n<<64n)-1n;
 function rand(){seed=(seed+0x9e3779b97f4a7c15n)&mask;let z=seed;z=((z^(z>>30n))*0xbf58476d1ce4e5b9n)&mask;z=((z^(z>>27n))*0x94d049bb133111ebn)&mask;return z^(z>>31n)}
 function bits(n){let z=0n;for(let i=0;i<n;i+=64)z|=rand()<<BigInt(i);return z&((1n<<BigInt(n))-1n)}
 function words(k){let w=[[]];while(k--)w=w.flatMap(a=>[0,1,2].map(x=>[...a,x]));return w}
 const W=words(4),idx=a=>a.reduce((x,y)=>3*x+y,0);
 const L=8; // exact uniform finite fixture library size; not the full distribution.
 function topology(name){
  let sites=[],nodes=[],free=[];
  function node(layer,children,types,freeIx){
   let j=nodes.length,ws=children.map(id=>({id})),local=[];
   for(let i=0;i<types.length;i++){let k=sites.length,site={type:types[i],fixed:1+Number(rand()&1n),free:-1};
    if(freeIx.includes(i)){site.free=free.length;local.push(site.free);free.push(site.type)}
    sites.push(site);ws.push({leaf:k});
   }
   nodes.push({layer,children,ws,local});return j;
  }
  if(name==='star-chain'){let a=node(0,[-1],Array(251).fill('s'),[0,17]);node(1,[a],Array(251).fill('s'),[0,29])}
  if(name==='side-chain'){let a=node(0,[-1],Array(640).fill('v'),[0,17]);node(1,[a],Array(640).fill('v'),[0,29])}
  if(name==='first-ray'){let a=node(0,[-1],[...Array(137).fill('x'),...Array(6).fill('y')],[0,137]);node(1,[a],[...Array(137).fill('x'),...Array(6).fill('y')],[1,138])}
  if(name==='second-ray'){let a=[];for(let j=0;j<3;j++)a.push(node(0,[],[...Array(3).fill('x'),...Array(180).fill('y')],[j]));node(1,[...a,-1],Array(178).fill('y'),[0])}
  ck(free.length===4,'fixture free count');return {sites,nodes,free};
 }
 // Arbitrary positive integer test weights; true frozen rational weights checked by scalar_instantiation.cjs.
 const weight={s:[1n,11n,11n],v:[1n,28n,28n],x:[3n,7n,7n],y:[1n,8n,8n]};
 let output=[];
 for(let name of ['star-chain','side-chain','first-ray','second-ray']){
  const t=topology(name),n=t.nodes.length;
  let entries=0,evals=0,table=[];
  for(let [j,node] of t.nodes.entries()){
   let deps=node.children.filter(x=>x>=0),inputs=words(deps.length+node.local.length);
   let maps=[];
   for(let m=0;m<L;m++){
    let b=node.ws.length,sgn=bits(b),r=makeFiniteNode(source,b,Array.from({length:b},()=>bits(2*b+11)),sgn,!!(rand()&1n));ck(r.fullRank,'rank');
    let vals=[];
    for(let a of inputs){
     let values=node.ws.map(e=>{
      if(e.id!==undefined)return e.id<0?1:a[deps.indexOf(e.id)];
      let s=t.sites[e.leaf];return s.free<0?s.fixed:a[deps.length+node.local.indexOf(s.free)];
     });
     let plus=0n,zero=-1,nz=0;for(let i=0;i<b;i++){if(values[i]===0){zero=i;nz++}else if(values[i]===1)plus|=1n<<BigInt(i)}
     if(nz>1){vals.push(null);continue}
     let z=r.evaluate(plus,zero);evals++;if(z){let pi=mod(values.reduce((acc,x,i)=>acc+(((sgn>>BigInt(i))&1n)?-x:x),0));ck(pi===z.pi,'pi mismatch');vals.push([mod(z.colour),pi])}else vals.push(null);
    }
    entries+=vals.length;maps.push(vals);
   }
   table.push({deps,inputs,maps});
  }
  function localMass(a,node){return node.local.reduce((p,j,k)=>p*weight[t.free[j]][a[k]],1n)}
  function dp(sel){
   let masses=[];
   for(let [j,node] of t.nodes.entries()){
    let {deps,inputs,maps}=table[j],u=[0n,0n,0n];
    for(let [q,a] of inputs.entries()){
     let w=localMass(a.slice(deps.length),node);
     for(let k=0;k<deps.length;k++)w*=masses[deps[k]][a[k]];
     if(w===0n)continue;
     let range=sel[j]<0?maps:[maps[sel[j]]];
     for(let m of range){let z=m[q];if(z)u[z[0]]+=w}
    }
    masses.push(u);
   }
   return masses[n-1][1]+masses[n-1][2];
  }
  function direct(sel){
   let points=[],total=0n;
   for(let [k,a] of W.entries()){
    let out=[],pis=[],ok=true;
    for(let [j,node] of t.nodes.entries()){
     let {deps,maps}=table[j],i=idx([...deps.map(d=>out[d]),...node.local.map(f=>a[f])]),r=maps[sel[j]][i];
     if(!r){ok=false;break}out.push(r[0]);pis.push(r[1]);
    }
    if(ok&&out.at(-1)!==0){let mass=a.reduce((p,x,i)=>p*weight[t.free[i]][x],1n);points.push({k,pis,mass});total+=mass}
   }
   return {points,total};
  }
  let sel=Array(n).fill(-1),initial=dp(sel),old=initial,stages=[];
  for(let j=0;j<n;j++){
   let scores=Array.from({length:L},(_,i)=>{let z=sel.slice();z[j]=i;return dp(z)}),sum=scores.reduce((a,b)=>a+b,0n);
   ck(sum===old,'conditional sum identity');let best=scores.reduce((a,b)=>a>b?a:b);
   ck(best*BigInt(L)>=old,'greedy expectation');sel[j]=scores.indexOf(best);stages.push({node:j,choice:sel[j],parentNumerator:String(old),scores:scores.map(String),chosenNumerator:String(best)});old=best;
  }
  const {points,total}=direct(sel);ck(total===old,'direct/DP final disagreement');ck(total*BigInt(L)**BigInt(n)>=initial,'global expectation');
  let exhaustive=0n,optimum=0n,count=0,nonempty=0;
  function all(a){if(a.length===n){let x=direct(a).total;exhaustive+=x;if(x>optimum)optimum=x;if(x>0n)nonempty++;count++;return}for(let i=0;i<L;i++)all([...a,i])}all([]);
  ck(exhaustive===initial,'exhaustive joint sum vs DP');ck(optimum>=total,'optimum vs greedy');
  let rem=points.slice(),translateStages=[],pairChecks=0;
  for(let layer of [0,1]){
   let js=t.nodes.map((a,j)=>a.layer===layer?j:-1).filter(j=>j>=0),vs=words(js.length),scores=vs.map(v=>rem.filter(p=>js.every((j,k)=>p.pis[j]!==v[k])).reduce((a,b)=>a+b.mass,0n));
   let prev=rem.reduce((p,x)=>p+x.mass,0n),sum=scores.reduce((a,b)=>a+b,0n),best=scores.reduce((a,b)=>a>b?a:b);
   ck(sum===prev*2n**BigInt(js.length),'translate averaging identity');ck(best*3n**BigInt(js.length)>=sum,'translate greedy');
   let tr=vs[scores.indexOf(best)];rem=rem.filter(p=>js.every((j,k)=>p.pis[j]!==tr[k]));
   translateStages.push({layer,arity:js.length,translate:tr,mass:String(best)});
  }
  let set=new Set(rem.map(p=>p.k)),final=rem.reduce((a,b)=>a+b.mass,0n);
  for(let i=0;i<rem.length;i++)for(let j=i+1;j<rem.length;j++){let q=idx(W[rem[i].k].map((x,k)=>mod(-x-W[rem[j].k][k])));ck(!set.has(q),'physical forbidden triple');pairChecks++}
  ck(final*3n**BigInt(n)>=total*2n**BigInt(n),'total translation lower bound');
  output.push({name,arity:t.nodes.map(n=>n.ws.length),physicalLeaves:t.sites.length,tableEntries:entries,nodeEvaluations:evals,jointChoices:count,nonemptyChoices:nonempty,exactTotal:String(initial),jointMaximum:String(optimum),greedyPretranslateMass:String(total),greedyPretranslateWords:points.length,greedyChoice:sel,stages,translateStages,finalMass:String(final),finalPoints:rem.map(p=>p.k),pairChecks});
 }
 return {scope:'actual source rule, fixed finite library; conditional expectation identity and restricted caps only; no capacity bound or rate claim',sourceBlob:'57f231d7846da6195f0bce23b5779efb80757313',ruleBlob:'0b0bc14710e711df0da8d5b98d786ec6261d75a7',librarySize:L,output};
}
if(typeof module!=='undefined')module.exports={greedyForestTest};
