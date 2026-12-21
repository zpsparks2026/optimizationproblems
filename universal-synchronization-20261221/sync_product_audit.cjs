"use strict";
const audit=function audit(){
 const masks=[682,312,267,294,248,187,213,218,183,681,159,189,277,205,659,647,111,123,613,618,617,300,125,227,626,604,692,628,95,214,291,583,677,654,230,175,236,278,269,601,595,282,668,665,241,590,119,203,690,305,126,190,896,832,448];
 const pop=n=>{let s=0;for(;n;n>>=1)s+=n&1;return s};
 const exactly2=(a,b,c)=>((a&b)|(b&c)|(c&a))&~(a&b&c);
 function maskGraph(ms,p,q,complement=true){
  const edges=Array.from({length:16},()=>new Map());
  const erased=1023^((1<<p)|(1<<q));
  let admitted=0;
  for(const a of ms)for(const b of ms)for(const c of ms){
   if(exactly2(a,b,c)&erased)continue;
   const v=[a,b,c],state=i=>v.reduce((s,m,k)=>s|(((m>>i)&1)<<k),0);
   const from=state(p),to=state(q)^(complement?7:0),diff=!(a===b&&b===c);
   for(const d of [0,1]){const u=from+8*d,t=to+8*(d||diff?1:0);if(!edges[u].has(t))edges[u].set(t,v)}
   admitted++;
  }
  return {edges,admitted};
 }
 function check(g,start,terminal){
  const queue=[start],seen=new Map([[start,null]]);
  for(let i=0;i<queue.length;i++){let u=queue[i];for(const [v,rows] of g.edges[u])if(!seen.has(v)){seen.set(v,{u,rows});queue.push(v)}}
  const bad=queue.find(terminal);let witness=null;if(bad!==undefined){witness=[];let x=bad;while(seen.get(x)){const {u,rows}=seen.get(x);witness.push({from:u,to:x,rows});x=u}witness.reverse()}
  return {admitted:g.admitted,distinctEdges:g.edges.reduce((s,e)=>s+e.size,0),reachable:queue.sort((a,b)=>a-b),badPath:witness,edges:g.edges.flatMap((e,u)=>Array.from(e.keys(),v=>[u,v]))};
 }
 function ordinary(extra=[]){
  const e=Array.from({length:16},()=>new Map());let admitted=0;
  const good=new Set(["ABC","ACC","BCC",...extra]);const rows=["A","B","C"];
  for(let u=0;u<8;u++)for(let d=0;d<2;d++)for(const a of rows)for(const b of rows)for(const c of rows){
   const x=[a,b,c],typ=x.slice().sort().join(""),diff=!(a===b&&b===c);
   if(diff&&!good.has(typ))continue;
   let v=0,ok=true;
   for(let i=0;i<3;i++){let s=(u>>i)&1,r=x[i];if((r==="A"&&s!==0)||(r==="C"&&s!==1)){ok=false;break}v|=((r==="A"?1:r==="C"?0:s)<<i)}
   if(!ok)continue;let from=u+8*d,to=v+8*(d||diff?1:0);if(!e[from].has(to))e[from].set(to,x);admitted++;
  }
  return {edges:e,admitted};
 }
 const reject=t=>t===8;
 let port67=check(maskGraph(masks,6,7),0,reject),port01=check(maskGraph(masks,0,1),0,reject);
 let ordinaryCode=check(ordinary(),0,reject);
 let controls={zeroMask:check(maskGraph([...masks,0],0,1),0,reject).badPath,uncomplemented:check(maskGraph(masks,0,1,false),0,reject).badPath,ordinaryAAC:check(ordinary(["AAC"]),0,reject).badPath,ordinaryABB:check(ordinary(["ABB"]),0,reject).badPath};
 // A weaker mutation need not create a counterexample; search all single added ordinary types.
 let controlSearch={};for(const x of ["AAB","AAC","ABB","BBC","CCC","ABC","ACC","BCC"]) {let w=check(ordinary([x]),0,reject).badPath;if(w)controlSearch[x]=w}
 // independent physical row table: exact local compatibility, scalar zero and signed row recovery
 const U=[7,14,19,25,28,37,41,42,50,52],rows=[];
 const add=(type,m,s,marked)=>rows.push({type,m,s,marked});
 add("A",0,0,0);for(const m of U)for(const s of [-1,1])add("B",m,s,0);for(const s of [-1,1])add("C",0,s,0);
 for(let i=0;i<6;i++)for(const s of [-1,1])add("D",63^(1<<i),s,1);for(const m of U)add("E",63^m,0,1);for(const m of [55,47,31])add("Z",m,0,1);
 let rowAdmitted=0,types={},bad=[];
 for(let i=0;i<rows.length;i++)for(let j=i;j<rows.length;j++)for(let k=j;k<rows.length;k++){
   let a=rows[i],b=rows[j],c=rows[k],v=[a,b,c];if(exactly2(a.m,b.m,c.m)||(a.s+b.s+c.s)%3)continue;
   rowAdmitted++;let n=a.marked+b.marked+c.marked,t=v.map(x=>x.type).sort().join("");types[n+":"+t]=(types[n+":"+t]||0)+1;
   if(n===2)bad.push([i,j,k,"two-marked"]);
   if(n===0&&i!==k&&!["ABC","ACC","BCC"].includes(t))bad.push([i,j,k,"ordinary"]);
   if(n===3&&i!==k){
    if(!["DDZ","EEZ"].includes(t))bad.push([i,j,k,"marked"]);
    else{let non=v.filter(x=>x.type!=="Z");if(non[0].m!==non[1].m)bad.push([i,j,k,"nonZ masks"])}
   }
 }
 if([port67,port01,ordinaryCode].some(x=>x.badPath)||bad.length||rowAdmitted!==312)throw Error("baseline fails "+JSON.stringify({bad,rowAdmitted}));
 return {scope:"complete product-state reachability, not bounded path samples; source signed-row compatibility independently reconstructed",port67,port01,ordinaryCode,controls,controlSearch,physical:{rows:rows.length,unorderedTriples:rows.length*(rows.length+1)*(rows.length+2)/6,admitted:rowAdmitted,types,bad}};
};
console.log(JSON.stringify(audit(),null,2));
