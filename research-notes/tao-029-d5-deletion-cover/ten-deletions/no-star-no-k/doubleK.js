function doubleK(o){
 const R=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let a of [-1,1])for(let b of [-1,1]){let v=[0,0,0,0,0];v[i]=a;v[j]=b;R.push(v)}
 const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),key=v=>v.join(),K=R.filter(v=>v[4]===0&&v.every(x=>x>=0)),Kset=new Set(K.map(key));
 function perm(a){return a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(p=>[x,...p])):[[]]}
 let left=new Map(o.badMasks.map(x=>[x.extra.map(key).sort().join(";"),x])),orbits=[];
 while(left.size){let [k,x]=left.entries().next().value;let orbit=new Set();for(let p of perm([0,1,2,3]))for(let s of [-1,1])orbit.add(x.extra.map(v=>[...p.map(i=>v[i]),s*v[4]].join()).sort().join(";"));let hits=[...left.keys()].filter(k=>orbit.has(k));hits.forEach(k=>left.delete(k));orbits.push({n:hits.length,cap:x.cap,extra:x.extra})}
 const rank=A=>{A=A.map(v=>v.slice());let k=0;for(let j=0;j<5;j++){let i=A.findIndex((v,i)=>i>=k&&v[j]);if(i<0)continue;[A[i],A[k]]=[A[k],A[i]];for(i=k+1;i<A.length;i++)if(A[i][j]){let c=A[i][j],d=A[k][j];A[i]=A[i].map((x,l)=>d*x-c*A[k][l]);}k++;}return k};
 function* grid(a=[]){if(a.length===5){yield a;return}for(let i=-2;i<=2;i++)yield*grid([...a,i])}
 const gcd=(a,b)=>{a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a};
 const norm=(n,d)=>{let g=n.reduce((a,b)=>gcd(a,b),d);return {n:n.map(x=>x/g),d:d/g}};
 function clip(vs,rows,row){let out=vs.filter(v=>dot(row.n,v.n)<=row.r*v.d);let map=new Map(out.map(v=>[[...v.n,v.d].join(),v]));let cross=0;for(let a of out)for(let b of vs){let u=row.r*a.d-dot(row.n,a.n),w=dot(row.n,b.n)-row.r*b.d;if(u<=0||w<=0)continue;let common=rows.filter(r=>dot(r.n,a.n)===r.r*a.d&&dot(r.n,b.n)===r.r*b.d);if(rank(common.map(r=>r.n))<4)continue;cross++;let v=norm(a.n.map((x,i)=>w*x+u*b.n[i]),w*a.d+u*b.d);if([...rows,row].some(r=>dot(r.n,v.n)>r.r*v.d))throw Error("clip");map.set([...v.n,v.d].join(),v)}return {vs:[...map.values()],cross}}
 let result=[];for(let o of orbits){let D=[...K,...o.extra],ds=new Set(D.map(key)),rs=R.filter(r=>!ds.has(key(r))),rows=rs.map(n=>({n,r:1}));let vs=[...grid()].filter(n=>rows.every(r=>dot(r.n,n)<=2)&&rank(rows.filter(r=>dot(r.n,n)===2).map(r=>r.n))===5).map(n=>norm(n,2));let initial=vs.length,ks=[];for(let I=0;I<32;I++){let inds=[0,1,2,3,4].filter(i=>I>>i&1);if(inds.length!==4)continue;for(let s=0;s<16;s++){let v=[0,0,0,0,0];inds.forEach((j,i)=>v[j]=s>>i&1?1:-1);if(R.every(r=>dot(r,v)!==2||ds.has(key(r))))ks.push(v)}}
 let steps=[];for(let n of ks){let row={n,r:2},c=clip(vs,rows,row);vs=c.vs;rows.push(row);steps.push({vertices:vs.length,cross:c.cross})}
 let capvs=vs.filter(v=>dot(v.n,v.n)>=2*v.d*v.d&&!R.some(r=>r.every((x,i)=>x*v.d===v.n[i]))),caps=[];for(let v of capvs){let q=dot(v.n,v.n);if(q===2*v.d*v.d&&capvs.some(w=>dot(w.n,w.n)>2*w.d*w.d&&dot(v.n,w.n)>=2*v.d*w.d))continue;let cap=q>=4*v.d*v.d?1000:Math.floor(q/(4*v.d*v.d-q));caps.push({...v,cap})}
 result.push({...o,initial,ks,steps,caps,total:5*ks.length+caps.reduce((a,v)=>a+v.cap,0)})}
 return result
}
console.log(JSON.stringify(doubleK(require('./K4_OBSERVED.json')),null,2));
