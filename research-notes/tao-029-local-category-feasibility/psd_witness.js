'use strict';
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],T=[[0,1,3],[0,2,4],[1,2,5],[3,4,5]];
function psd(x,D){if(!Number.isSafeInteger(D)||D<=0||x.length!==6||x.some(t=>!Number.isSafeInteger(t)||Math.abs(t)>D))throw Error("invalid");const q=BigInt(D),z=x.map(BigInt),q2=q*q;
const [a,b,c,d,e,f]=z;const tri=T.map(([i,j,k])=>q*q2-q*(z[i]*z[i]+z[j]*z[j]+z[k]*z[k])+2n*z[i]*z[j]*z[k]);
const det=q2*q2-q2*z.reduce((s,v)=>s+v*v,0n)+2n*q*(a*b*d+a*c*e+b*c*f+d*e*f)+a*a*f*f+b*b*e*e+c*c*d*d-2n*(a*d*f*c+a*e*f*b+b*d*e*c);
return {ok:tri.every(x=>x>=0n)&&det>=0n,tri:tri.map(String),det:String(det)}}
function inCategory(x,D,slots){const d=BigInt(D);return x.every((t,i)=>{const v=BigInt(t)*10000n,l=BigInt(slots[i].l)*d,h=BigInt(slots[i].h)*d;return v<=h&&(slots[i].l===slots[i].h?v===l:v>l)})}
function mid(box,scale=2){return box.map(([l,h])=>(l+h)*scale/2)}
module.exports={psd,inCategory,mid,E,T};
