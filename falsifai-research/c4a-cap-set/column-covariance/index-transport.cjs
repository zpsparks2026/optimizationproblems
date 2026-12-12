function indexTransport(api){
const ok=(p,m)=>{if(!p)throw Error(m)}, eq=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]), range=n=>Array.from({length:n},(_,i)=>i);
const permute=(a,p)=>p.map(i=>a[i]), inverse=p=>{const q=Array(p.length);p.forEach((x,i)=>q[x]=i);return q};
const result={small:[],large:[],scope:"Exact codec relabeling transport regression, not exhaustive GL at actual arities"};
for(let n=1;n<=4;n++){
const Q=api.count(n);for(let s=0;s<n-1;s++){const p=range(n);[p[s],p[s+1]]=[p[s+1],p[s]];const seen=new Set();
for(let i=0n;i<Q;i++){const a=api.unrank(n,i),v=permute(a,p),j=api.rank(n,v);ok(j>=0n&&j<Q,"range");ok(eq(api.unrank(n,j),v),"transport decode");ok(api.rank(n,permute(api.unrank(n,j),p))===i,"involution");ok(!seen.has(j),"collision");seen.add(j)}ok(BigInt(seen.size)===Q,"surjectivity");result.small.push({n,adjacent:s,indices:seen.size})}
}
for(const n of [144,182,183,252,641]){const Q=api.count(n);let checks=0;for(const i of [0n,Q-1n]){const a=api.unrank(n,i);for(const p of [range(n).reverse(),range(n).map(x=>(x+1)%n)]){const v=permute(a,p),j=api.rank(n,v);ok(j>=0n&&j<Q,"large range");const w=api.unrank(n,j);ok(eq(v,w),"large transport");ok(api.rank(n,permute(w,inverse(p)))===i,"large inverse");checks++}}result.large.push({n,checks})}
return result;
}
module.exports={indexTransport};
