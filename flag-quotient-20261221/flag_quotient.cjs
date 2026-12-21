// Exact finite adversarial regression for the flag quotient lemmas, not a proof by finite cutoff.
// Run node flag_quotient.cjs. No external data or dependencies.
const check=(p,m)=>{if(!p)throw Error(m)};
const lead=x=>x===0?-1:31-Math.clz32(x&-x);
const parity=x=>{let p=0;while(x){x&=x-1;p^=1}return p};
const key=w=>w.join(",");
const span=(w,x)=>[...new Set([...w,...w.map(y=>y^x)])].sort((a,b)=>a-b);
const piv=w=>w.reduce((p,x)=>x?p|(1<<lead(x)):p,0);
const subset=(a,b)=>(a&b)===a;
const dim=w=>Math.log2(w.length);
function quotient(w){const P=piv(w),map=new Map(w.map(x=>[x&P,x]));check(map.size===w.length,"pivot restriction not injective");return {P,rep:x=>{const y=map.get(x&P);check(y!==undefined,"pivot restriction not onto");return x^y}}}
function dual(w,x,Q){const a=[];for(let l=Q;;l=(l-1)&Q){if(parity(l&x)&&w.every(y=>!parity(l&y)))a.push(l);if(!l)break}check(a.length===1,"dual not unique");return a[0]}
let counts={subspaces:0,prefix_rank:0,representatives:0,prefix_representatives:0,extensions:0,pairs_same_lead:0,common_upper_duals:0,lower_triples:0,upper_triples:0,guard_cycles:0,controls:0};
for(let n=1;n<=5;n++){
 const N=1<<n,all=Array.from({length:N},(_,i)=>i),spaces=[[0]],seen=new Set(["0"]);
 for(let i=0;i<spaces.length;i++)for(const x of all){const w=span(spaces[i],x),k=key(w);if(!seen.has(k)){seen.add(k);spaces.push(w)}}
 check(spaces.length===[0,2,5,16,67,374][n],"lattice size");
 for(const W of spaces){counts.subspaces++;const {P,rep}=quotient(W);
  const prefixes=Array.from({length:n+1},(_,k)=>{const M=(1<<k)-1,w=[...new Set(W.map(x=>x&M))];const q=quotient(w);check(q.P===(P&M)&&dim(w)===Array.from({length:k},(_,i)=>(P>>i)&1).reduce((a,b)=>a+b,0),"direct prefix rank mismatch");counts.prefix_rank++;return {M,...q}});
  for(const x of all){const r=rep(x);check((r&P)===0&&W.includes(r^x),"bad representative");counts.representatives++;
   for(const {M,rep:pr} of prefixes){check((r&M)===pr(x&M),"truncation mismatch");counts.prefix_representatives++}
   const Q=piv(span(W,x));check(Q===(r?P|(1<<lead(r)):P),"new pivot mismatch");counts.extensions++;
   if(r){const l=dual(W,x,Q);check((31-Math.clz32(l))===lead(r),"dual last pivot mismatch")}
  }
  const R=all.filter(x=>x&&!(x&P)),ext=new Map(R.map(x=>[x,span(W,x)])),qext=new Map(R.map(x=>[x,quotient(ext.get(x))]));
  for(const x of R)for(const y of R){if(x===y)continue;const U=span(ext.get(x),y),Q=piv(U);check(subset(P,Q),"inclusion");
   if(lead(x)===lead(y)){const a=lead(x),b=lead(x^y);check(a<b&&Q===(P|(1<<a)|(1<<b)),"two-column extension");
    const vx=qext.get(x).rep(y),vy=qext.get(y).rep(x);check(vx===vy&&vx===(x^y),"L common residual");
    const lx=dual(ext.get(x),y,Q),ly=dual(ext.get(y),x,Q);check(((lx^ly)&(1<<a))!==0,"L sign");
    const q=P|(1<<a);check(dual(W,x,q)===dual(W,y,q)&&((x^y)&(1<<b))!==0,"R common dual/sign");counts.pairs_same_lead++;
   }
   const Qx=piv(ext.get(x)),Qy=piv(ext.get(y));if(Qx===Qy){check(dual(W,x,Qx)===dual(W,y,Qy),"common upper basis relation");counts.common_upper_duals++}
  }
  for(const x of R)for(const y of R)for(const z of R){if(x===y||y===z||x===z)continue;
   if(lead(x)===lead(y)&&lead(y)===lead(z)){const r=qext.get(x).rep(y),s=qext.get(y).rep(z),t=qext.get(z).rep(x);check((r^s^t)===0,"lower sum");counts.lower_triples++;check(!(lead(r)===lead(s)&&lead(s)===lead(t)),"constant guard cycle");counts.guard_cycles++}
   const Q1=piv(span(ext.get(x),y)),Q2=piv(span(ext.get(y),z)),Q3=piv(span(ext.get(z),x));
   if(Q1===Q2&&Q2===Q3){const l=dual(ext.get(x),y,Q1),m=dual(ext.get(y),z,Q1),k=dual(ext.get(z),x,Q1);check((l^m^k)===0,"upper sum");counts.upper_triples++}
  }
 }
}
// Deliberate false alternatives: raw leading row, unconstrained representative,
// equal-leading sum remaining at same pivot, and last nonzero dual at old pivot.
const rejected=[lead(3)!==lead(quotient([0,1]).rep(3)),(3&1)!==0,lead(1^3)!==lead(1),31-Math.clz32(dual([0,1],2,3))!==0];
check(rejected.every(Boolean),"negative control");counts.controls=rejected.length;
console.log(JSON.stringify(counts,null,2));
