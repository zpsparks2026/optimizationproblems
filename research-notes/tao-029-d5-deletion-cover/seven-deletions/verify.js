"use strict";
function verify(){
 const A=(c,m)=>{if(!c)throw Error(m)},R=[];
 for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let s of [-1,1])for(let t of [-1,1]){let v=[0,0,0,0,0];v[i]=s;v[j]=t;R.push(v)}
 const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0), norm=v=>dot(v,v), key=v=>v.join(","), sortabs=v=>key(v.map(Math.abs).sort((a,b)=>a-b)), bit=i=>1n<<BigInt(i), mask=ii=>ii.reduce((m,i)=>m|bit(i),0n), subset=(a,b)=>(a&b)===a;
 const gcd=(a,b)=>{a=Math.abs(a);b=Math.abs(b);while(b){let t=a%b;a=b;b=t}return a||1};
 function rank(rows){let a=rows.map(v=>v.slice()),k=0;for(let j=0;j<5;j++){let p=a.findIndex((v,i)=>i>=k&&v[j]);if(p<0)continue;[a[p],a[k]]=[a[k],a[p]];for(let i=k+1;i<a.length;i++){if(!a[i][j])continue;let d=a[k][j],e=a[i][j];a[i]=a[i].map((x,l)=>d*x-e*a[k][l]);let g=a[i].reduce((g,x)=>gcd(g,x),0);a[i]=a[i].map(x=>x/g);A(a[i].every(Number.isSafeInteger),"rank arithmetic")}k++;if(k===5)break}return k}
 function* comb(n,k,start=0,p=[]){if(!k){yield p;return}for(let i=start;i<=n-k;i++)yield*comb(n,k-1,i+1,[...p,i])}
 function* sorted(n,k,min=0,p=[]){if(!k){yield p;return}for(let i=min;i<n;i++)yield*sorted(n,k-1,i,[...p,i])}
 const viol=v=>mask(R.flatMap((r,i)=>dot(r,v)>2?[i]:[])), active=(v,S)=>R.filter((r,i)=>!(S&bit(i))&&dot(r,v)===2), pc=m=>{let n=0;while(m){m&=m-1n;n++}return n}, E=i=>Array.from({length:5},(_,j)=>+(i===j));
 const types=[];let original=0;
 for(const v of sorted(9,5)){original++;if(norm(v)<8)continue;let S=viol(v);if(pc(S)<=7&&rank(active(v,S))===5)types.push(key(v))}
 const expected=["0,0,0,2,2","0,0,0,2,4","0,0,2,2,2","0,0,2,2,4","0,1,1,2,3","0,2,2,2,2","1,1,1,1,3","1,1,1,3,3"].sort();
 A(JSON.stringify(types.sort())===JSON.stringify(expected),"original classification "+types);
 function orbit(v){let out=new Map;function rec(p,rest){if(!rest.length){out.set(key(p),p);return}for(const x of new Set(rest)){let q=rest.slice();q.splice(q.indexOf(x),1);for(const s of x?[-1,1]:[1])rec([...p,s*x],q)}}rec([],v);return [...out.values()]}
 const high=types.filter(t=>t!=="0,0,0,2,2").flatMap(t=>orbit(t.split(",").map(Number)).map(v=>({v,m:viol(v),t})));
 const T=high.filter(x=>x.t==="0,0,2,2,2"),S=high.filter(x=>x.t==="1,1,1,1,3"),K=high.filter(x=>x.t==="0,2,2,2,2");
 A(T.length===80&&S.length===160&&K.length===80,"orbit counts");
 const center=v=>v.findIndex(x=>Math.abs(x)===3)*2+ +(v.find(x=>Math.abs(x)===3)>0);
 for(const x of high)if(!T.includes(x)&&!S.includes(x)&&!K.includes(x))A(S.some(y=>subset(y.m,x.m)),"new type without star");
 let four=0,close=0;
 for(const c of comb(T.length,4)){four++;let m=c.reduce((s,i)=>s|T[i].m,0n);if(pc(m)<=7){close++;A(K.some(x=>subset(x.m,m)),"four triangles without K")}}
 const b=S.find(x=>key(x.v)==="3,1,1,1,1").m,rem=R.map((_,i)=>i).filter(i=>!(b&bit(i)));
 let grid=0,clip=[];for(let x=-10;x<=10;x++)for(let y=-10;y<=10;y++)for(let z=-10;z<=10;z++)for(let w=-10;w<=10;w++){grid++;let v=[2,x,y,z,w];if(norm(v)<=8)continue;let m=viol(v);if(pc(m&~b)>3||rank([E(0),...active(v,b)])<5)continue;clip.push({v,m})}
 let cases=0,excluded=0,max=0,hist={},checked=0;const relevant=high.filter(x=>pc(x.m&~b)<=3);
 for(const c of comb(rem.length,3)){cases++;let ids=c.map(i=>rem[i]),m=b|mask(ids),stars=S.filter(x=>subset(x.m,m));if(K.some(x=>subset(x.m,m))||new Set(stars.map(x=>center(x.v))).size>1){excluded++;continue}
 let low=new Map;for(const x of relevant)if(x.v[0]<=2&&subset(x.m,m))low.set(key(x.v),x.v);
 for(const x of clip)if(subset(x.m,m)){checked++;if(rank([E(0),...active(x.v,m)])===5)low.set(key(x.v),x.v)}
 A([...low.values()].every(v=>sortabs(v)==="0,0,2,2,2"),"nontriangle single star");
 let q=ids.filter(i=>R[i][0]===1&&R[i].reduce((s,x)=>s+x,0)===0).length,allpos=ids.every(i=>R[i].reduce((s,x)=>s+x,0)===2),bound=[2,3,6,7][q]+(allpos?2:3)*low.size;
 A(bound<=9,"single-star capacity");max=Math.max(max,bound);hist[bound]=(hist[bound]||0)+1}
 const dbl=[];let dblgrid=0;
 for(let k=0;k<4;k++){let ds=[[1,1,0,0,0]];for(let j=2;j<5;j++){let a=E(0);a[j]=1;ds.push(a);let b=E(1);b[j]=j-2<k?1:-1;ds.push(b)}let m=mask(R.flatMap((r,i)=>ds.some(v=>key(v)===key(r))?[i]:[])),vs=new Map;
 for(const x of high)if(x.v[0]<=2&&x.v[1]<=2&&subset(x.m,m))vs.set(key(x.v),x.v);
 for(const anchors of [[0],[1],[0,1]]){let v=[0,0,0,0,0];function walk(i){if(i===5){dblgrid++;if(v[0]>2||v[1]>2||norm(v)<=8||!subset(viol(v),m))return;if(rank([...anchors.map(E),...active(v,m)])===5)vs.set(key(v),v.slice());return}if(anchors.includes(i)){v[i]=2;walk(i+1)}else for(let x=-10;x<=10;x++){v[i]=x;walk(i+1)}}walk(0)}
 let want=[];for(let j=2;j<2+k;j++){let v=[2,2,0,0,0];v[j]=2;want.push(key(v))}if(k===3)want.push("2,2,1,1,1");A(JSON.stringify([...vs.keys()].sort())===JSON.stringify(want.sort()),"double-star classification "+k);dbl.push(vs.size)}
 function det(M){let a=M.map(v=>v.slice()),p=1,s=1;for(let k=0;k<4;k++){let j=k;while(j<5&&!a[j][k])j++;if(j===5)return 0;if(j!==k){[a[j],a[k]]=[a[k],a[j]];s=-s}let d=a[k][k];for(let i=k+1;i<5;i++)for(let j=k+1;j<5;j++){let x=a[i][j]*d-a[i][k]*a[k][j];A(Number.isSafeInteger(x)&&x%p===0,"det exact");a[i][j]=x/p}for(let i=k+1;i<5;i++)a[i][k]=0;p=d}return s*a[4][4]}
 const normal=[1,1,1,1,0],ks=[];let kbases=0;
 for(const extra of [[-1,-1,0,0,0],[1,-1,0,0,0],[1,0,0,0,1],[-1,0,0,0,1]]){let rr=R.filter(r=>dot(r,normal)!==2&&key(r)!==key(extra)),m=mask(R.flatMap((r,i)=>rr.some(t=>key(t)===key(r))?[]:[i]));A(rr.length===33,"K retained");A(!high.some(x=>subset(x.m,m)&&dot(x.v,normal)<=4),"old high K clip");let vals=new Set,nonzero=0,feasible=0;
 for(const c of comb(33,4)){kbases++;let a=[...c.map(i=>rr[i]),normal],d=det(a);if(!d)continue;nonzero++;let n=Array.from({length:5},(_,j)=>det(a.map((r,i)=>r.map((v,k)=>k===j?(i===4?2:1):v))));if(d<0){d=-d;n=n.map(x=>-x)}if(rr.some(r=>dot(r,n)>d))continue;feasible++;if(norm(n)<2*d*d||R.some(r=>r.every((x,i)=>x*d===n[i])))continue;let g=n.reduce(gcd,d);vals.add(key([...n.map(x=>x/g),d/g]))}
 ks.push({extra,nonzero,feasible,nonroots:[...vals].sort()})}
 A(JSON.stringify(ks.map(x=>x.nonroots))===JSON.stringify([[],["3,-1,2,2,0,3"],["5,1,1,1,3,4"],[]]),"K clip classification");
 return {original,types,high:high.length,fourTriangleChecks:four,closeFourTriangleSets:close,singleStarGrid:grid,singleStarClipCandidates:clip.length,singleStarCases:cases,singleStarExcluded:excluded,singleStarRankChecks:checked,singleStarMax:max,singleStarHistogram:hist,doubleStarGrid:dblgrid,doubleStarHighVertices:dbl,KclipBases:kbases,Kclips:ks}
}
console.log(JSON.stringify(verify(),null,2));
