'use strict';
// Exact strict-boundary and fixed-singular-principal-submatrix exclusions.
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],T=[[0,1,2],[0,1,3],[0,2,3],[1,2,3]];
function idx(i,j){return E.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j))}
function strictEmpty(box,slots,D=10000){for(let i=0;i<6;i++){let [l,h]=box[i],s=slots[i];if(s.l<s.h&&BigInt(h)*10000n<=BigInt(s.l)*BigInt(D))return {kind:"strict_lower",edge:i,upper:h,threshold:s.l,D};if(BigInt(l)*10000n>BigInt(s.h)*BigInt(D))return {kind:"upper",edge:i,lower:l,threshold:s.h,D}}return null}
function cross(a,b){return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]}
function nullRelations(box,D){const q=BigInt(D),out=[];for(let i=0;i<6;i++)if(box[i][0]===box[i][1]&&box[i][0]===-D){let [a,b]=E[i];for(let k=0;k<4;k++)if(k!==a&&k!==b)out.push({kind:"antipodal",anchor:[a,b],other:k,edges:[idx(a,k),idx(b,k)],w:[1n,1n]})}
for(let t of T){let ids=[idx(t[0],t[1]),idx(t[0],t[2]),idx(t[1],t[2])];if(!ids.every(i=>box[i][0]===box[i][1]))continue;let [a,b,c]=ids.map(i=>BigInt(box[i][0])),M=[[q,a,b],[a,q,c],[b,c,q]];let det=q*q*q-q*(a*a+b*b+c*c)+2n*a*b*c;if(det<0n){out.push({kind:"negative_fixed_triple",anchor:t,det});continue}if(det!==0n)continue;
let w=null;for(let i=0;i<3&&!w;i++)for(let j=i+1;j<3&&!w;j++){let v=cross(M[i],M[j]);if(v.some(x=>x!==0n))w=v}if(!w)throw Error("rank <=1 fixed triple unexpected in kissing domain");if(!M.every(r=>r.reduce((s,x,i)=>s+x*w[i],0n)===0n))throw Error("not null");let k=[0,1,2,3].find(x=>!t.includes(x));out.push({kind:"singular_triple",anchor:t,other:k,edges:t.map(i=>idx(i,k)),w})}return out}
function exclude(box,slots,D=10000){let st=strictEmpty(box,slots,D);if(st)return st;for(let r of nullRelations(box,D)){if(r.kind==="negative_fixed_triple")return {...r,det:String(r.det)};let l=0n,h=0n,loOpen=false,hiOpen=false;for(let j=0;j<r.edges.length;j++){let i=r.edges[j],a=r.w[j],s=slots[i];if(a===0n)continue;let [p,q]=box[i].map(BigInt),open=s.l<s.h&&p*10000n===BigInt(s.l)*BigInt(D);if(a>0n){l+=a*p;h+=a*q;loOpen ||=open}else{l+=a*q;h+=a*p;hiOpen ||=open}}
if(l>0n||h<0n||(l===0n&&loOpen)||(h===0n&&hiOpen))return {...r,w:r.w.map(String),l:String(l),h:String(h),loOpen,hiOpen}}
return null}
module.exports={strictEmpty,nullRelations,exclude,idx,E,T};
