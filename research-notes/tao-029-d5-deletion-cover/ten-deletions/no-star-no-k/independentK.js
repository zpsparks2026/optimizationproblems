function independentK(o){
 const R=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let a of [-1,1])for(let b of [-1,1]){let v=[0,0,0,0,0];v[i]=a;v[j]=b;R.push(v)}
 const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),key=v=>v.join(),K=R.filter(v=>v[4]===0&&v.every(x=>x>=0)),gcd=(a,b)=>{a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a},norm=(n,d)=>{if(d<0){d=-d;n=n.map(x=>-x)}let g=n.reduce((a,b)=>gcd(a,b),d);return {n:n.map(x=>x/g),d:d/g}};
 function det(rows){let M=rows.map(r=>r.slice()),sgn=1,prev=1;for(let k=0;k<4;k++){let j=k;while(j<5&&!M[j][k])j++;if(j===5)return 0;if(j!==k){[M[j],M[k]]=[M[k],M[j]];sgn=-sgn}let pivot=M[k][k];for(let i=k+1;i<5;i++){for(let j=k+1;j<5;j++){let z=M[i][j]*pivot-M[i][k]*M[k][j];if(z%prev)throw Error("Bareiss");M[i][j]=z/prev}M[i][k]=0}prev=pivot}return sgn*M[4][4]}
 function* comb(n,k,a=[],s=0){if(!k){yield a;return}for(let i=s;i<=n-k;i++)yield*comb(n,k-1,[...a,i],i+1)}
 function* grid(a=[]){if(a.length===5){yield a;return}for(let i=-2;i<=2;i++)yield*grid([...a,i])}
 function rank(a){a=a.map(r=>r.map(BigInt));let k=0;for(let j=0;j<5;j++){let i=a.findIndex((r,i)=>i>=k&&r[j]);if(i<0)continue;[a[i],a[k]]=[a[k],a[i]];for(i=k+1;i<a.length;i++)if(a[i][j]){let x=a[i][j],y=a[k][j];a[i]=a[i].map((z,l)=>y*z-x*a[k][l]);}k++;}return k}
 const assert=(x,m)=>{if(!x)throw Error(m)};
 let outputs=[],totalBases=0;
 for(let x of o){const D=new Set([...K,...x.extra].map(key)),rs=R.filter(r=>!D.has(key(r))),rows=rs.map(n=>({n,r:1})),cuts=x.ks.map(n=>({n,r:2})),all=[...rows,...cuts],V=new Map(),put=v=>V.set([...v.n,v.d].join(),v);
 for(let n of grid())if(all.every(r=>dot(r.n,n)<=2*r.r)&&rank(rows.filter(r=>dot(r.n,n)===2*r.r).map(r=>r.n))===5)put(norm(n,2));
 let bases=0;
 for(let k=1;k<=cuts.length;k++)for(let J of comb(cuts.length,k))for(let I of comb(rows.length,5-k)){
 bases++;let rr=[...I.map(i=>rows[i]),...J.map(j=>cuts[j])],M=rr.map(r=>r.n),d=det(M);if(!d)continue;let n=Array.from({length:5},(_,j)=>det(M.map((r,i)=>r.map((v,l)=>l===j?rr[i].r:v))));let v=norm(n,d);assert(rr.every(r=>dot(r.n,v.n)===r.r*v.d),"Cramer");if(all.every(r=>dot(r.n,v.n)<=r.r*v.d))put(v);
 }
 assert(V.size===x.steps.at(-1).vertices,"vertex count");
 let capvs=[...V.values()].filter(v=>dot(v.n,v.n)>=2*v.d*v.d&&!R.some(r=>r.every((y,i)=>y*v.d===v.n[i]))),caps=[];
 for(let v of capvs){let q=dot(v.n,v.n);if(q===2*v.d*v.d&&capvs.some(w=>dot(w.n,w.n)>2*w.d*w.d&&dot(v.n,w.n)>=2*v.d*w.d))continue;caps.push({...v,cap:q>=4*v.d*v.d?1000:Math.floor(q/(4*v.d*v.d-q))})}
 let serial=vs=>vs.map(v=>[...v.n,v.d,v.cap].join()).sort().join(";");assert(serial(caps)===serial(x.caps),"capacity list");
 let repaired=x.total,required=[];
 if(x.ks.length===1){for(let t of caps.filter(v=>v.cap===3)){let leaf=t.n[0]===-1?0:3,other=leaf===0?3:0;assert(t.n[leaf]===-1&&t.n[1]===1&&t.n[2]===1&&t.n[other]===0,"triangle orientation");let req=[];for(let i of [1,2])for(let s of [-1,1]){let r=[0,0,0,0,0];r[i]=1;r[4]=s;req.push(r)}for(let i of [other,4])for(let s of [-1,1]){let r=[0,0,0,0,0];r[leaf]=-1;r[i]=s;req.push(r)}assert(req.every(r=>!D.has(key(r))),"exceptional lemma premises");required.push(req);repaired--;}assert(required.length===2,"two caps")}
 assert(repaired<=12,"final bound");totalBases+=bases;outputs.push({n:x.n,bases,vertices:V.size,raw:x.total,repaired,required});
 }
 return {totalBases,outputs};
}
console.log(JSON.stringify(independentK(require('./DOUBLE_K_OBSERVED.json')),null,2));
