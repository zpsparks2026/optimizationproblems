"use strict";
function audit(){
const triples=[[24n,7n,25n],[60n,11n,61n],[112n,15n,113n]];
const types=["X","Y","Z"], all=[];
for(let n=2;n<=4;n++)for(let mask=0;mask<(1<<(n*(n-1)/2));mask++)all.push([n,mask]);
for(let i=0;i<32;i++)all.push([5,(i*137+31)%1024]);
all.push([5,1023],[6,32767]);
let checks=0, graphs=0, signsRejected=0, forbiddenRejected=0, maxCut=0, maxTerms=0;
const mulI=(re,im,k)=>{switch(k%4){case 0:return[re,im];case 1:return[-im,re];case 2:return[-re,-im];default:return[im,-re]}};
const prod=(xs)=>xs.reduce((a,b)=>a*b,1n);
for(const [n,mask] of all){
const edges=[];let bit=0;
for(let a=0;a<n;a++)for(let b=a+1;b<n;b++,bit++)if(mask>>bit&1){
const [p,q,r]=triples[(a+2*b+mask)%3];edges.push({a,b,p,q,r,c:p*p-q*q,s:2n*p*q,d:r*r,flip:(1<<a)|(1<<b)});
}
let den=prod(edges.map(e=>e.d));let re=Array(1<<n).fill(0n),im=re.slice();re[0]=1n;
for(const e of edges){const nr=re.map((v,i)=>e.p*v-e.q*im[i^e.flip]),ni=im.map((v,i)=>e.p*v+e.q*re[i^e.flip]);re=nr;im=ni;}
if(re.reduce((a,v,i)=>a+v*v+im[i]*im[i],0n)!==den)throw Error("normalization");
const get=(a,b)=>edges.find(e=>e.a===Math.min(a,b)&&e.b===Math.max(a,b))||{c:1n,s:0n,d:1n};
for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(const p of types)for(const q of types){
let direct=0n,imag=0n;
for(let i=0;i<(1<<n);i++){let j=i,k=0;for(const [v,t] of [[a,p],[b,q]]){const z=(i>>v)&1;if(t==="X")j^=1<<v;if(t==="Y"){j^=1<<v;k+=z?3:1;}if(t==="Z"&&z)k+=2;}
const [r,s]=mulI(re[i],im[i],k);direct+=re[j]*r+im[j]*s;imag+=re[j]*s-im[j]*r;
}
if(imag!==0n)throw Error("not real");
const f=(p!=="X"?1<<a:0)|(q!=="X"?1<<b:0),target=(p!=="Z"?1<<a:0)|(q!=="Z"?1<<b:0),ys=Number(p==="Y")+Number(q==="Y");
const cut=edges.filter(e=>Boolean(f>>e.a&1)!==Boolean(f>>e.b&1));const dcut=prod(cut.map(e=>e.d));maxCut=Math.max(maxCut,cut.length);maxTerms=Math.max(maxTerms,1<<cut.length);
let boundary=0n;
for(let m=0;m<(1<<cut.length);m++){let bd=0,k=0,v=1n;for(let j=0;j<cut.length;j++){const e=cut[j];if(m>>j&1){bd^=e.flip;k++;v*=e.s;}else v*=e.c;}
if(bd===target){const phase=((k-ys)%4+4)%4;if(phase%2)throw Error("imaginary term");boundary+=(phase===0?v:-v);}
}
boundary*=den/dcut;
let closed=0n;
if(p==="Z"&&q==="Z"||p==="Y"&&q==="Y"){let plus=1n,minus=1n,ds=1n;for(let k=0;k<n;k++)if(k!==a&&k!==b){const e=get(a,k),f=get(b,k);plus*=e.c*f.c+e.s*f.s;minus*=e.c*f.c-e.s*f.s;ds*=e.d*f.d;}
closed=(plus+(p==="Z"?minus:-minus))*(den/ds)/2n;
}else if(p==="Y"&&q==="X"||p==="X"&&q==="Y"){const center=p==="Y"?a:b;const e=get(a,b);let v=e.s,ds=e.d;for(let k=0;k<n;k++)if(k!==a&&k!==b){const f=get(center,k);v*=f.c;ds*=f.d;}closed=v*(den/ds);if(closed!==0n&&direct!==-closed)signsRejected++;}
if(p==="Y"&&q==="Y"&&closed!==0n&&direct!==0n)forbiddenRejected++;
if(direct!==boundary||direct!==closed)throw Error(`mismatch ${n} ${mask} ${a} ${b} ${p}${q}: ${direct},${boundary},${closed}`);checks++;
}
graphs++;
}
if(!signsRejected||!forbiddenRejected)throw Error("negative controls vacuous");
return {graphs,checks,maxCut,maxTerms,signReversalNegativeControls:signsRejected,dropYYNegativeControls:forbiddenRejected,arithmetic:"BigInt exact; state vector vs cut-boundary expansion vs four closed formulas",scope:"finite diagnostics only; no quantum backend or native receipt"};
}
console.log(JSON.stringify(audit(),null,2));
