function adversarial(){
const r=(i,j,a=1,b=1)=>{let x=Array(5).fill(0);x[i]=a;x[j]=b;return x},dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),key=x=>x.join(","),assert=(x,m)=>{if(!x)throw Error(m)};
const R=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let a of [-1,1])for(let b of [-1,1])R.push(r(i,j,a,b));
const S0=[1,2,3,4].map(i=>r(0,i)),K=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)K.push(r(i,j));
let specs=[
["adjacent",[...S0,r(1,2),r(1,3)],[[1,1,1,0,0],[1,1,0,1,0]]],
["disjoint",[...S0,r(1,2),r(3,4)],[[1,1,1,0,0],[1,0,0,1,1]]],
["double_incident",[...S0,r(0,1,1,-1),r(1,2)],[[1,1,1,0,0]]],
["double_nonincident",[...S0,r(0,1,1,-1),r(2,3)],[[1,0,1,1,0]]],
["K4",K,[]],["star5",[...S0,r(0,1,1,-1)],[]],["star6",[...S0,r(0,1,1,-1),r(0,2,1,-1)],[]]];
let patterns=specs.map(([name,S,centers])=>{let M=new Set(S.map(key));return {name,A:R.filter(r=>!M.has(key(r))),centers,valid:0,low:0,high:0,seen:new Set()}});
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b){let c=a%b;a=b;b=c}return a}
let reflections=0,normChecks=0;
for(let i=-2;i<=2;i++)for(let j=-2;j<=2;j++)for(let k=-2;k<=2;k++)for(let l=-2;l<=2;l++)for(let m=-2;m<=2;m++){
let n=[i,j,k,l,m],D=dot(n,n);if(!D)continue;for(let z of R){reflections++;let V=z.map((x,h)=>D*x-2*dot(z,n)*n[h]);assert(dot(V,V)===2*D*D,"reflection norm");normChecks++;
if(V.every(x=>x%D===0)&&R.some(r=>r.every((x,h)=>x*D===V[h])))continue;
for(let p of patterns){if(!p.A.every(r=>dot(r,V)<=D))continue;let g=V.reduce(gcd,D),q=key(V.map(x=>x/g))+":"+D/g;if(p.seen.has(q))continue;p.seen.add(q);p.valid++;if(V[0]<D)p.low++;else p.high++;
if(p.name==="K4")assert(V[0]+V[1]+V[2]+V[3]>2*D,"K4 nonroot not strict cap");
else if(p.name.startsWith("star"))assert(V[0]>=D,"star nonroot below center");
else if(V[0]<D)assert(p.centers.some(v=>dot(v,V)>=2*D),"clipped nonroot escaped triangle cover");
else {let leaves=p.name.startsWith("double")?[2,3,4]:[1,2,3,4];assert(leaves.every(h=>V[h]>=V[0]-D),"retained signs")}
}}}
return {reflections,normChecks,patterns:patterns.map(({name,valid,low,high})=>({name,valid,low,high})),note:"Finite exact rational stress checks, not the universal proof."}
}
if(typeof module!=='undefined' && require.main===module) console.log(JSON.stringify(adversarial(),null,2));
