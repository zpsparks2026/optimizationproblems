function audit(obs){
 const assert=(x,m)=>{if(!x)throw Error(m)};
 const R=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let a of [-1,1])for(let b of [-1,1]){let v=[0,0,0,0,0];v[i]=a;v[j]=b;R.push(v)}
 const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),bit=i=>1n<<BigInt(i),bits=R.map((_,i)=>bit(i)),key=v=>v.join(),idx=new Map(R.map((v,i)=>[key(v),i]));
 function rank(A){A=A.map(v=>v.map(BigInt));let k=0;for(let j=0;j<5;j++){let i=A.findIndex((v,i)=>i>=k&&v[j]!==0n);if(i<0)continue;[A[i],A[k]]=[A[k],A[i]];for(i=k+1;i<A.length;i++){let c=A[i][j],d=A[k][j];if(c)A[i]=A[i].map((x,l)=>d*x-c*A[k][l]);}k++;}return k}
 function* tuples(a=[],lo=0){if(a.length===5){yield a;return}for(let i=lo;i<=8;i++)yield*tuples([...a,i],i)}
 const S=[];for(let i=0;i<5;i++)for(let s of [-1,1])S.push([0,1,2,3,4].filter(j=>j!==i).map(j=>R.reduce((m,r,k)=>r[i]===s&&r[j]!==0?m|bits[k]:m,0n)));
 const T=[],K=[];for(let I=0;I<32;I++){let inds=[0,1,2,3,4].filter(i=>I>>i&1);if(![3,4].includes(inds.length))continue;for(let s=0;s<(1<<inds.length);s++){let v=[0,0,0,0,0];inds.forEach((j,i)=>v[j]=s>>i&1?1:-1);let m=R.reduce((m,r,i)=>dot(r,v)===2?m|bits[i]:m,0n);(inds.length===3?T:K).push({v,m})}}
 const eligible=m=>!S.some(s=>s.every(b=>m&b))&&!K.some(k=>(m&k.m)===k.m),pc=m=>{let n=0;for(;m;m&=m-1n)n++;return n},tc=m=>T.filter(t=>(m&t.m)===t.m);
 let types=[],tu=0;for(let v of tuples()){tu++;let bad=R.reduce((m,r,i)=>dot(v,r)>2?m|bits[i]:m,0n);if(dot(v,v)>=8&&pc(bad)<=10&&eligible(bad)&&rank(R.filter(r=>dot(r,v)===2))===5)types.push(v)}
 assert(JSON.stringify(types)==="[[0,0,0,2,2],[0,0,2,2,2]]","vertex types");
 // Distinct triangle combinations, independently of the expanding-union search.
 let anchor=T.find(t=>key(t.v)===key(obs.firstTriangle));assert(anchor,"anchor");const others=T.filter(t=>t!==anchor);let exact=new Set(),visits=0;
 function search(m,i,k){visits++;if(!k){exact.add(m);return}for(let j=i;j<=others.length-k;j++){let b=m|others[j].m;if(pc(b)<=10&&eligible(b))search(b,j+1,k-1)}}search(anchor.m,0,4);
 let full=new Set();function fill(m,k,s=0){if(!k){full.add(m);return}for(let i=s;i<40;i++)if(!(m&bits[i])&&eligible(m|bits[i]))fill(m|bits[i],k-1,i+1)}for(let m of exact)fill(m,10-pc(m));
 assert(full.size===obs.masks,"independent mask count");
 let hist={},bad=[];for(let m of full){let ts=tc(m),safe=ts.filter(t=>[0,1,2,3,4].filter(i=>!t.v[i]).every(i=>[-1,1].filter(s=>R.some((r,k)=>r[i]===s&&dot(r,t.v)===1&&(m&bits[k]))).length<2)).length;let cap=3*ts.length-safe,k=ts.length+":"+safe+":"+cap;hist[k]=(hist[k]||0)+1;if(cap>12)bad.push(m.toString(16))}
 assert(JSON.stringify(Object.entries(hist).sort())===JSON.stringify(Object.entries(obs.hist).sort()),"hist");assert(JSON.stringify(bad.sort())===JSON.stringify(obs.residual.slice().sort()),"residual");
 function perm(a){return a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(p=>[x,...p])):[[]]}
 const rep=BigInt("0x40130555"),D=R.map((_,i)=>i).filter(i=>rep&bits[i]),orbit=new Set();
 for(let p of perm([0,1,2,3,4]))for(let s=0;s<32;s++){let m=D.reduce((m,k)=>m|bit(idx.get(key(p.map((j,i)=>R[k][j]*(s>>i&1?1:-1))))),0n);orbit.add(m.toString(16))}
 assert(bad.every(x=>orbit.has(x)),"orbit coverage");
 // Last triangle: signed centres -e1,-e3, leaf +e2, outside e0,e4 (0-based).
 const v=[0,-1,1,-1,0];assert(tc(rep).some(t=>key(t.v)===key(v)),"triangle");let required=[];for(let i of [1,3])for(let s of [-1,1]){let r=[0,0,0,0,0];r[i]=-1;r[4]=s;required.push(r)}for(let s of [-1,1])for(let i of [0,4]){let r=[0,0,0,0,0];r[2]=1;r[i]=s;required.push(r)}assert(required.every(r=>!(rep&bit(idx.get(key(r))))),"retained inequalities");
 // Negative controls: alter mask, cap normal and residual list.
 let controls=0;const badRep=rep|bit(idx.get(key(required[0])));if(!required.every(r=>!(badRep&bit(idx.get(key(r))))))controls++;if(!tc(rep).some(t=>key(t.v)===key([0,1,1,-1,0])))controls++;if(!orbit.has("0"))controls++;assert(controls===3,"negative controls");
 return {tuples:tu,types,visits,independentSeeds:exact.size,fullMasks:full.size,hist,bad:bad.length,orbitSize:orbit.size,requiredRetained:required,controls};
}
console.log(JSON.stringify(audit(require('./OBSERVED.json')),null,2));
