'use strict';
function propagate(data,maxpasses=8){
 const D=10000,Db=10000n,E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],T=[[0,1,3],[0,2,4],[1,2,5],[3,4,5]],ck=(x,s)=>{if(!x)throw Error(s)},sq=x=>x*x;
 const cache=new Map();let roots=0,rootHits=0,rounding=0;
 function ceilroot(a,b){let n=(Db*Db-BigInt(a)**2n)*(Db*Db-BigInt(b)**2n),k=n.toString();if(cache.has(k)){rootHits++;return cache.get(k)}let r=BigInt(Math.ceil(Math.sqrt(Number(n))));while(r*r<n)r++;while(r>0n&&(r-1n)*(r-1n)>=n)r--;ck(r*r>=n&&(r===0n||(r-1n)*(r-1n)<n),"sqrt");roots++;cache.set(k,r);return r}
 function floor(a,b){return a>=0n?a/b:-((-a+b-1n)/b)}
 function ceil(a,b){return -floor(-a,b)}
 function cap(x,y,lower){let p=BigInt(x)*BigInt(y),r=ceilroot(x,y),m=lower?floor(p-r,Db):ceil(p+r,Db),n=(Db*Db-BigInt(x)**2n)*(Db*Db-BigInt(y)**2n),s=lower?p-m*Db:m*Db-p;ck(s>=0n&&s*s>=n,"outward bound");rounding++;return Number(m)}
 function projection(a,b){let l=-D,h=D;if(a.l+b.l>0)l=cap(a.l,b.l,true);else if(a.h+b.h<0)l=cap(a.h,b.h,true);if(a.l>b.h)h=cap(a.l,b.h,false);else if(b.l>a.h)h=cap(a.h,b.l,false);return {l,h}}
 // Independent exact triangle feasibility on arbitrary integer hull.
 function tooSmall(x,y,z){x=BigInt(x);y=BigInt(y);z=BigInt(z);let t=z*Db-x*y;return t<0n&&t*t>(Db*Db-x*x)*(Db*Db-y*y)}
 function tri(a,b,c){let B=[a,b,c];for(let i=0;i<3;i++){let j=(i+1)%3,k=(i+2)%3;if(B[j].l+B[k].l>0&&tooSmall(B[j].l,B[k].l,B[i].h))return false}return !(a.h+b.h<0&&tooSmall(a.h,b.h,c.h))}
 function det3(m){return m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])-m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])+m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0])}
 const minor=(M,i,j)=>det3(M.filter((_,a)=>a!==i).map(row=>row.filter((_,b)=>b!==j))),det4=M=>M[0].reduce((s,x,j)=>s+x*((j%2)?-1n:1n)*minor(M,0,j),0n),gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
 function trace(B,z){let u=Db*z.reduce((s,x)=>s+x*x,0n);for(let i=0;i<6;i++){let [a,b]=E[i],c=2n*z[a]*z[b];u+=c*BigInt(c>=0n?B[i].h:B[i].l)}return u}
 let orthants=0,singular=0;
 function rankone(B){for(let t=0;t<8;t++){let sign=[1n,...[0,1,2].map(i=>t&(1<<i)?-1n:1n)],M=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?Db:0n));for(let k=0;k<6;k++){let [i,j]=E[k];M[i][j]=M[j][i]=sign[i]===sign[j]?BigInt(B[k].h):-BigInt(B[k].l)}let det=det4(M);orthants++;if(!det){singular++;continue}let nums=Array.from({length:4},(_,j)=>det4(M.map(row=>row.map((x,k)=>k===j?-1n:x))));if(!nums.every(n=>n*det>0n))continue;let z=nums.map((n,i)=>sign[i]*(det>0n?n:-n)),g=z.reduce(gcd,0n);z=z.map(x=>x/g);let u=trace(B,z);ck(u<0n,"negative Cramer witness");return {z:z.map(String),upper:String(u)}}return null}
 let changes=0,tightened=0,removed=0,removedLabelled=0,empty=0,nonpsd=0,traceRemoved=0,stable=0,nonstable=0,projectionChecks=0,totalBefore=0,totalAfter=0,remaining=[],witnesses=[];
 function narrow(B){let steps=[],pass=0;for(;pass<maxpasses;pass++){let count=0;for(let tr of T)for(let i=0;i<3;i++){let x=tr[i],y=tr[(i+1)%3],z=tr[(i+2)%3],old=B[x],v=projection(B[y],B[z]);projectionChecks++;let b={l:Math.max(old.l,v.l),h:Math.min(old.h,v.h)};if(b.l!==old.l||b.h!==old.h){steps.push({x,y,z,l:b.l,h:b.h});B[x]=b;count++;if(b.l>b.h)return {reason:"empty",steps,pass:pass+1}}}let t=T.find(t=>!tri(...t.map(i=>B[i])));if(t)return {reason:"triangle",t,steps,pass:pass+1};if(!count)return {reason:null,steps,stable:true,pass:pass+1}}return {reason:null,steps,stable:false,pass}}
 // Independent negative controls: exact opposite contraction and physical identity.
 let p=projection({l:-D,h:-D},{l:1000,h:3000});ck(p.l===-3000&&p.h===-1000,"opposite projection");
 p=projection({l:0,h:0},{l:0,h:0});ck(p.l===-D&&p.h===D,"orthogonal projection");
 let test=[{l:-D,h:-D},{l:0,h:0},{l:0,h:0},{l:100,h:100},{l:0,h:0},{l:0,h:0}];ck(narrow(test).reason,"inconsistent antipode");
 // Every interval projection must contain every actual integral Gram from signed coordinate unit vectors.
 let physicalChecks=0,vs=[...[0,1,2].flatMap(i=>[-1,1].map(s=>[0,1,2].map(j=>i===j?s:0)))];const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0)*D;
 for(let a of vs)for(let b of vs)for(let c of vs){let x=dot(a,b),y=dot(a,c),z=dot(b,c),v=projection({l:x,h:x},{l:y,h:y});ck(v.l<=z&&z<=v.h,"physical triple");physicalChecks++}
 for(let r of data.remaining){let B=r.v.map(i=>({l:data.slots[i].l,h:data.slots[i].h})),before=B.reduce((s,b)=>s+b.h-b.l,0),n=narrow(B);changes+=n.steps.length;totalBefore+=before;if(n.steps.length)tightened++;let q=n.reason?null:n.steps.length?rankone(B):null;
  if(n.reason||q){removed++;removedLabelled+=r.size;if(n.reason==="empty")empty++;else if(n.reason==="triangle")nonpsd++;else traceRemoved++;witnesses.push({...r,...n,...(q||{}),final:B});continue}
  if(n.stable)stable++;else nonstable++;totalAfter+=B.reduce((s,b)=>s+b.h-b.l,0);remaining.push({...r,box:B})}
 let beforeSurvivors=remaining.reduce((s,r)=>s+r.v.reduce((u,i)=>u+data.slots[i].h-data.slots[i].l,0),0);
 ck(removed+remaining.length===data.remaining.length&&removedLabelled+remaining.reduce((s,r)=>s+r.size,0)===data.summary.remainingLabelled,"partition");
 return {summary:{maxpasses,projectionChecks,rounding,roots,rootHits,physicalChecks,changes,tightened,removed,removedLabelled,empty,nonpsd,traceRemoved,orthants,singular,stable,nonstable,remainingOrbits:remaining.length,remainingLabelled:remaining.reduce((s,r)=>s+r.size,0),survivingWidthBefore:beforeSurvivors,survivingWidthAfter:totalAfter,within4096:remaining.length<=4096},witnesses};
}
module.exports={propagate};
if(require.main===module){const fs=require('fs');console.log(JSON.stringify(propagate(JSON.parse(fs.readFileSync(process.argv[2],'utf8'))),null,2));}
