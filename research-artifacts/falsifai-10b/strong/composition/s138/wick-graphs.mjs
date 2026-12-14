// Exact graph identity audit for real symmetric rank-three Wick tensors.
// Independent labelled multigraph enumeration, not numerical tensor sampling.
function audit(){
 const req=(v,m)=>{if(!v)throw Error(m)};
 const fact=[1n,1n,2n,6n];
 const perms=n=>{const a=[];function f(p,left){if(!left.length){a.push(p);return}for(let i=0;i<left.length;i++)f([...p,left[i]],[...left.slice(0,i),...left.slice(i+1)])}f([],Array.from({length:n},(_,i)=>i));return a};
 const pair=n=>{const a=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)a.push([i,j]);return a};
 const maps=new Map;
 function canon(A){let n=A.length;if(!maps.has(n))maps.set(n,{p:perms(n),e:pair(n)});let {p,e}=maps.get(n),best=null;for(const q of p){let s=e.map(([i,j])=>A[q[i]][q[j]]).join("");if(best===null||s<best)best=s}return best}
 function connected(A){const seen=new Set([0]);let q=[0];while(q.length){let i=q.pop();for(let j=0;j<A.length;j++)if(A[i][j]&&!seen.has(j)){seen.add(j);q.push(j)}}return seen.size===A.length}
 function enumer(n){let e=pair(n),A=Array.from({length:n},()=>Array(n).fill(0)),deg=Array(n).fill(3),count=0,weight=0n,out={};
 function go(k,den){if(k===e.length){if(deg.some(x=>x)||!connected(A))return;let key=canon(A),w=6n**BigInt(n)/den;req(6n**BigInt(n)%den===0n,"noninteger count");out[key]=(out[key]||0n)+w;count++;weight+=w;return}
 let [i,j]=e[k];for(let a=0;a<=Math.min(deg[i],deg[j]);a++){deg[i]-=a;deg[j]-=a;A[i][j]=A[j][i]=a;
 // no later edge for i when j is last; remaining degree must vanish
 if(j<n-1||deg[i]===0)go(k+1,den*fact[a]);deg[i]+=a;deg[j]+=a;A[i][j]=A[j][i]=0}}
 go(0,1n);return {count,weight,out}}
 let seq=0;const fresh=()=>"$"+seq++;
 const f=(a,b,c)=>[[[a,b,c]]]; // sum of products of f factors
 const mul=(...xs)=>xs.reduce((a,b)=>a.flatMap(u=>b.map(v=>[...u,...v])),[[]]);
 const G=(a,b)=>{let i=fresh(),j=fresh();return mul(f(i,j,a),f(i,j,b))};
 const S=(a,b,c,d)=>[[a,b,c,d],[a,c,b,d],[a,d,b,c]].flatMap(([i,j,k,l])=>{let z=fresh();return mul(f(i,j,z),f(k,l,z))});
 const D=(a,b,c)=>{let z=fresh();return mul(f(a,b,z),G(z,c))};
 const U=(a,b,c)=>{let i=fresh(),j=fresh();return mul(S(a,b,i,j),f(i,j,c))};
 const B=c=>{let i=fresh(),j=fresh();return mul(f(i,j,c),G(i,j))};
 function graph(factors){let n=factors.length,A=Array.from({length:n},()=>Array(n).fill(0)),idx={};factors.forEach((r,i)=>r.forEach(x=>(idx[x]??=[]).push(i)));for(let v of Object.values(idx)){req(v.length===2&&v[0]!==v[1],"invalid contraction");A[v[0]][v[1]]++;A[v[1]][v[0]]++}req(connected(A),"disconnected contraction");return canon(A)}
 function sum(out,terms,n,d){req(n%d===0n,"scale error");for(let t of terms){let k=graph(t);out[k]=(out[k]||0n)+n/d}}
 const lhs4=enumer(4),lhs6=enumer(6),rhs4={},rhs6={};
 // Multiplication by 54 clears all S4 averaging and explicit coefficient denominators.
 const scale=54n;
 sum(rhs4,mul(G("a","b"),G("a","b")),scale*1296n,1n);
 sum(rhs4,mul(S("a","b","c","d"),S("a","b","c","d")),scale*1944n,9n);
 const c6=scale*46656n;
 sum(rhs6,mul(S("a","b","c","d"),S("c","d","e","f"),S("e","f","a","b")),c6*135n,54n);
 sum(rhs6,mul(D("a","b","c"),D("a","b","c")),c6*(-20n),1n);
 sum(rhs6,mul(B("c"),B("c")),c6*45n,2n);
 sum(rhs6,mul(D("a","b","c"),U("a","b","c")),c6*165n,6n);
 sum(rhs6,mul(U("a","b","c"),U("a","b","c")),c6*45n,9n);
 sum(rhs6,mul(f("a","b","c"),f("d","e","c"),G("a","d"),G("b","e")),c6*45n,1n);
 function compare(a,b){return [...new Set([...Object.keys(a),...Object.keys(b)])].every(k=>(a[k]||0n)*scale===(b[k]||0n))}
 req(compare(lhs4.out,rhs4),"fourth graph identity");req(compare(lhs6.out,rhs6),"sixth graph identity");
 const k=Object.keys(rhs6)[0],bad={...rhs6,[k]:rhs6[k]+scale};req(!compare(lhs6.out,bad),"coefficient mutation escaped");
 return {scope:"symbolic connected Wick multigraph coefficient identity for arbitrary dimension symmetric cubic tensor",scale:String(scale),fourth:{labelledGraphs:lhs4.count,totalPairings:String(lhs4.weight),classes:lhs4.out},sixth:{labelledGraphs:lhs6.count,totalPairings:String(lhs6.weight),classes:lhs6.out},rhs4,rhs6,mutationRejected:true,pass:true};
}

export {audit};
