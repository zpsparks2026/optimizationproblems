'use strict';
function checkChain() {
 const A=(b,m)=>{if(!b)throw Error(m)};
 const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a};
 const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);A(b!==0n,"zero denominator");if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]};
 const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),sum=a=>a.reduce(add,F(0)),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],str=a=>a.join("/");
 const one=F(1),two=F(2),J=3327,B=2300,W=207;
 const [x,y,p,u,v,r]=[5226272,4970677,51047286,16779382,33515325,116058277].map(a=>F(a,100000000));
 const z=F(1,J),d=div(sub(one,z),add(one,r)),e=mul(r,d),bR=sub(one,mul(two,x)),bH=sub(one,mul(two,y));
 const H0=add(mul(d,u),mul(z,v));
 const R0=div(add(mul(e,sub(one,p)),mul(H0,sub(one,mul(bH,p)))),mul(bR,p));
 const N0=sum([one,H0,R0]),pi=[div(R0,N0),div(H0,N0),div(one,N0)];
 const tags=[mul(mul(pi[1],bH),sub(one,p)),F(0)];tags[1]=mul(mul(tags[0],bR),sub(one,p));
 const tagR=sub(pi[0],sum(tags));A(tagR[0]>0n,"positive residual R");
 const U=[7,14,19,25,28,37,41,42,50,52],rows=[];
 for(const st of ["R","H","M"]){
  const make=(type,mask,scalars)=>{for(const s of scalars){const out=mask&32?"M":type==="D"||type==="Z"?"H":"R";let a=0,sp=0,ma=0;for(let i=0;i<5;i++)if(!(mask&(1<<i)))a++;else if(type==="Z"&&i<3)sp++;else ma++;rows.push({st,type,mask,s,out,leaf:[a,ma,sp]})}};
  if(st!=="M"){make("A",0,[0]);make("C",0,[-1,1]);for(const q of U)make("B",q,[-1,1])}
  else {for(let i=0;i<6;i++)make("D",63-(1<<i),[-1,1]);for(const q of U)make("E",63-q,[0]);for(const q of [55,47,31])make("Z",q,[0])}
 }
 const want={"R:A:R":1,"R:C:R":2,"R:B:R":10,"R:B:M":10,"H:A:R":1,"H:C:R":2,"H:B:R":10,"H:B:M":10,"M:D:H":2,"M:D:M":10,"M:E:R":5,"M:E:M":5,"M:Z:H":1,"M:Z:M":2};
 const observed={};for(const row of rows){const key=[row.st,row.type,row.out].join(":");observed[key]=(observed[key]??0)+1;A(row.leaf.reduce((a,b)=>a+b,0)===5,"leaf count")};for(const [k,n] of Object.entries(want))A(observed[k]===n,"row multiplicity "+k);A(Object.keys(want).length===Object.keys(observed).length,"extra row");
 const distributions=(st)=>st==="M"?{D:d,E:e,Z:z}:{A:st==="R"?x:y,C:st==="R"?x:y,B:st==="R"?bR:bH};
 const destination=(st,t,out)=>t==="B"||t==="E"?(out==="M"?p:sub(one,p)):t==="D"?(out==="H"?u:sub(one,u)):t==="Z"?(out==="H"?v:sub(one,v)):one;
 let leaves=[F(0),F(0),F(0)],next=[F(0),F(0),F(0)],scores=Array.from({length:5},()=>F(0)),allMass=[];
 for(const row of rows){
  const {st,type,out,s,leaf}=row,idx=["R","H","M"].indexOf(st);
  const mass=div(mul(mul(pi[idx],distributions(st)[type]),destination(st,type,out)),F(observed[[st,type,out].join(":")]));
  allMass.push(mass);next[["R","H","M"].indexOf(out)]=add(next[["R","H","M"].indexOf(out)],mass);leaf.forEach((l,i)=>leaves[i]=add(leaves[i],mul(F(l),mass)));
  const sc=eps=>6*s*eps-2+(st==="R"&&type==="B"&&s*eps===-1?9:0)+(type==="C"&&s*eps===-1?18:0)+(type==="Z"?18:0);
  const pair=[sc(1),sc(-1)].sort((a,b)=>a-b).join(",");
  const si=["-2,-2","1,4","4,10","-8,4","16,16"].indexOf(pair);A(si>=0,"score class");scores[si]=add(scores[si],mass);
 }
 A(eq(sum(allMass),one)&&next.every((n,i)=>eq(n,pi[i])),"stationary");
 const bStar=add(mul(pi[0],bR),mul(pi[1],bH)),lo=sum([mul(F(5),sub(sub(one,pi[2]),bStar)),mul(bStar,add(two,p)),mul(pi[2],sum([mul(e,add(two,p)),mul(d,sub(one,u)),mul(z,sub(one,v))]))]),lt=mul(F(3),mul(pi[2],z));
 A(eq(lo,leaves[0])&&eq(lt,leaves[2])&&eq(leaves[1],sub(sub(F(5),lo),lt)),"leaf formula");
 const ac=add(mul(pi[0],x),mul(pi[1],y)),expected=[add(ac,mul(pi[2],e)),mul(pi[0],bR),ac,add(mul(pi[2],d),mul(pi[1],bH)),mul(pi[2],z)];
 A(scores.every((v,i)=>eq(v,expected[i]))&&eq(sum(scores),one),"packet class frequencies");
 // One common denominator for all levels, including root, level-2, and steady-state R partitions.
 const groups=[[pi[0]],[tags[0],sub(pi[0],tags[0])],[tags[0],tags[1],tagR]];
 const constraints=[F(1,W),...pi,...allMass,div(pi[2],F(J*(B-1)))];
 for(const gl of groups)for(const g of gl)for(const f of [one,x,bR,mul(bR,p),mul(bR,sub(one,p))])constraints.push(mul(g,f));
 for(const f of [one,y,bH,mul(bH,p),mul(bH,sub(one,p))])constraints.push(mul(pi[1],f));
 for(const f of [one,z,d,e,mul(e,p),mul(e,sub(one,p)),mul(d,u),mul(d,sub(one,u)),mul(z,v),mul(z,sub(one,v))])constraints.push(mul(pi[2],f));
 let N=1n;for(const q of constraints)N=N/gcd(N,q[1])*q[1];
 A(constraints.every(q=>N*q[0]%q[1]===0n),"finite denominator");
 const tagConditional=tags.map(t=>div(t,pi[0]));
 // The per-RB tag masses equal tag input fractions times b_R; no sign conditioning used.
 A(tagConditional.every((t,i)=>eq(mul(t,scores[1]),mul(tags[i],bR))),"tag law");
 const count=q=>String(N*q[0]/q[1]);
 const marked=BigInt(count(pi[2])),macros=marked/BigInt(J*(B-1));
 A(macros*BigInt(J*(B-1))===marked,"macro partition");
 const lengths=Array.from({length:B},(_,i)=>Math.floor((J*(B-1)+i)/B));A(lengths.every(l=>l>0&&l<=J)&&lengths.reduce((a,b)=>a+b,0)===J*(B-1),"mixed lengths");
 return {signed_rows_with_R_H_split:rows.length,row_multiplicities:observed,stationary:pi.map(str),leaf_rates:leaves.map(str),packet_classes:scores.map(str),tag_conditional:tagConditional.map(str),R_group_fractions:groups.map(g=>g.map(str)),integer_constraints:constraints.length,common_denominator:String(N),denominator_digits:String(N).length,macro_groups:String(macros),macro_length:J*(B-1),balanced_lengths:[...new Set(lengths)].map(l=>[l,lengths.filter(x=>x===l).length]),note:"symbolic count witness; no physical cap of this huge dimension materialized"};
}
console.log(JSON.stringify(checkChain(),null,2));
