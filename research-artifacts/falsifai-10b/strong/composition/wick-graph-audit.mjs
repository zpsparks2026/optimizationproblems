const audit=function audit(){
 const assert=(a,m)=>{if(!a)throw Error(m)};
 const perm=a=>a.length? a.flatMap((x,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[x,...p])):[[]];
 const facts=[1,1,2,6];
 const pairs=n=>Array.from({length:n},(_,a)=>Array.from({length:n-a-1},(_,k)=>[a,a+k+1])).flat();
 const caches=new Map();
 function canonical(n,arr){if(!caches.has(n)){let E=pairs(n),idx=(a,b)=>E.findIndex(([i,j])=>i===Math.min(a,b)&&j===Math.max(a,b));caches.set(n,perm(Array.from({length:n},(_,i)=>i)).map(p=>E.map(([a,b])=>idx(p[a],p[b]))))}
 let best=null;for(const p of caches.get(n)){const key=p.map(i=>arr[i]).join('');if(best===null||key<best)best=key}return best}
 function cumul(n){let E=pairs(n),out={},rows=0;function rec(i,deg,v){if(i===E.length){if(deg.some(Boolean))return;let seen=new Set([0]);for(let k=0;k<n;k++)for(let j=0;j<E.length;j++)if(v[j]&&(seen.has(E[j][0])||seen.has(E[j][1])))E[j].forEach(x=>seen.add(x));if(seen.size<n)return;rows++;let w=6**n/v.reduce((s,x)=>s*facts[x],1);let k=canonical(n,v);out[k]=(out[k]||0)+w;return}
 let [a,b]=E[i];for(let k=0;k<=Math.min(deg[a],deg[b]);k++){let d=deg.slice();d[a]-=k;d[b]-=k;if(d.some((x,j)=>x>3*E.slice(i+1).filter(e=>e.includes(j)).length))continue;rec(i+1,d,[...v,k])}}rec(0,Array(n).fill(3),[]);return{out,rows}}
 let id=0;const fresh=()=>++id;
 const f=(...ix)=>[[1,[ix]]];const mul=(...ts)=>ts.reduce((a,b)=>a.flatMap(([w,t])=>b.map(([v,u])=>[w*v,[...t,...u]])),[[1,[]]]);
 function G(a,b){let i=fresh(),j=fresh();return mul(f(i,j,a),f(i,j,b))}
 function S(a,b,c,d){let k=fresh();return [[[a,b,k],[c,d,k]],[[a,c,k],[b,d,k]],[[a,d,k],[b,c,k]]].map(t=>[1,t])}
 function D(a,b,c){let i=fresh();return mul(f(a,b,i),G(i,c))}
 function U(a,b,c){let i=fresh(),j=fresh();return mul(S(a,b,i,j),f(i,j,c))}
 function B(a){let i=fresh(),j=fresh();return mul(f(i,j,a),G(i,j))}
 const inner=(fn,gn,...args)=>mul(fn(...args),gn(...args));
 function termKey(t){let n=t.length;let counts=new Map();for(let row of t)for(let x of row)counts.set(x,(counts.get(x)||0)+1);assert([...counts.values()].every(v=>v===2)&&t.every(a=>new Set(a).size===3),"invalid tensor contraction");return canonical(n,pairs(n).map(([i,j])=>t[i].filter(v=>t[j].includes(v)).length))}
 // Coefficients include factor 54 to avoid fractions; S is the UNnormalized sum of three pairings.
 const terms4=()=>[[1296*54,inner(G,G,'a','b')],[1944*6,inner(S,S,'a','b','c','d')]];
 const terms6=()=>[[135*mul(S('a','b','c','d'),S('c','d','e','f'),S('e','f','a','b')).length/27,[]]]; // not used; explicit formula below
 function six(){return [[135,mul(S('a','b','c','d'),S('c','d','e','f'),S('e','f','a','b'))],[-20*54,inner(D,D,'a','b','c')],[45*27,inner(B,B,'a')],[165*9,inner(D,U,'a','b','c')],[45*6,inner(U,U,'a','b','c')],[45*54,mul(f('a','b','c'),f('d','e','c'),G('a','d'),G('b','e'))]]}
 function expand(ts,scale,mutation=-1){let out={};ts.forEach(([w,terms],i)=>{for(let [v,t] of terms){let k=termKey(t);out[k]=(out[k]||0)+scale*(w+(i===mutation?1:0))*v}});return out}
 let results={};for(let n of [4,6]){let {out,rows}=cumul(n);let ts=n===4?terms4():six();let actual=expand(ts,n===4?1:46656);let keys=Object.keys({...out,...actual});assert(keys.every(k=>54*(out[k]||0)===(actual[k]||0)),"coefficient mismatch");for(let i=0;i<ts.length;i++){let mutant=expand(ts,n===4?1:46656,i);assert(keys.some(k=>54*(out[k]||0)!==(mutant[k]||0)),"mutation survived")}results[n]={labeledConnected:rows,classes:out,totalPairings:Object.values(out).reduce((a,b)=>a+b,0),mutationControls:ts.length}}
 // N=(95+165t+90t²+135t³)/2. D=1+3t²/2.
 // derivative sign is 4N'D-6ND' = 330-495t-180t²-270t³, strictly decreasing.
 const den=10n**14n;const deriv=x=>330n*den**3n-495n*x*den**2n-180n*x*x*den-270n*x**3n;
 let l=0n,h=den;while(h-l>1n){let mid=(h+l)/2n;if(deriv(mid)>0n)l=mid;else h=mid}
 assert(deriv(l)>0n&&deriv(h)<0n,"root bracket");
 // ratio squared = (27/50) N(h)^2 / D(l)^3, N(h)=num/(2 den³), D(l)=dd/(2 den²).
 const num=95n*den**3n+165n*h*den**2n+90n*h*h*den+135n*h**3n,dd=2n*den**2n+3n*l*l;
 const c=4942288923n,cd=100000000n;
 const lhs=50n*c*c*dd**3n,rhs=54n*num*num*cd*cd;
 assert(lhs>rhs,"sharp coefficient");
 // A strictly smaller decimal must fail even using a lower bound N(l)/D(h).
 const nlo=95n*den**3n+165n*l*den**2n+90n*l*l*den+135n*l**3n,dhi=2n*den**2n+3n*h*h;
 assert(50n*(c-1n)**2n*dhi**3n<54n*nlo*nlo*cd*cd,"coefficient mutation survived");
 results.coefficient={lowerRoot:l.toString()+"/"+den.toString(),upperRoot:h.toString()+"/"+den.toString(),strictIntegerMargin:(lhs-rhs).toString(),c:"49.42288923",lowerDecimalRejected:"49.42288922"};
 return results;
};
console.log(JSON.stringify(audit(),null,2));
