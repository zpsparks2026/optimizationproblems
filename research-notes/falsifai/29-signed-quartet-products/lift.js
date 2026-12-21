'use strict';
// Exact quartet row compiler, independent integer implementation. Run node lift.js.
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]], T=[501,550,600,700,870,950,990];
const C=[[[501,1],[990,-1]],[[550,1],[990,-1]],[[600,1],[990,-1]],[[501,2],[990,1]],[[501,1],[950,1]],[[550,1],[870,1]],[[600,2],[870,1]],[[700,2],[870,1]],[[501,1],[870,1]],[[870,-1]]];
const B=[17,6,3,78,51,40,61,26,51,-21];
const assert=(x)=>{if(!x)throw Error("assertion")};
const dis=(i,j)=>E[i].every(v=>!E[j].includes(v));
function compile(z,d=1000){
 assert(z.length===6&&d>0&&z.every(v=>Number.isSafeInteger(v)&&v>=-d&&2*v<=d&&Number.isSafeInteger(1000*v)&&Number.isSafeInteger(990*d)));
 const a=C.map(w=>z.map(v=>w.reduce((s,[t,c])=>s+(1000*v<=-t*d?c:0),0)));
 const s=a.map(x=>x.reduce((u,v)=>u+v,0)),L=s.map((x,i)=>602*x-4*B[i]);
 function p(i,j){let same=0,D=0;for(let k=0;k<6;k++)for(let l=0;l<6;l++){const v=a[i][k]*a[j][l];if(k===l)same+=v;else if(dis(k,l))D+=v;}const adj=s[i]*s[j]-same-D;return 602*same+12341*adj+493640*D-602*(B[i]*s[j]+B[j]*s[i])+4*B[i]*B[j];}
 const r=[...L];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)r.push(p(i,j));for(let i=0;i<10;i++)r.push(p(i,i)-L[i]);return r;
}
function independent(z){const a=C.map(w=>z.map(v=>w.reduce((s,[t,c])=>s+(v<=-t?c:0),0))),s=a.map(x=>x.reduce((u,v)=>u+v,0)),L=s.map((x,i)=>602*x-4*B[i]);const p=(i,j)=>{let v=4*B[i]*B[j]-602*(B[i]*s[j]+B[j]*s[i]);for(let k=0;k<6;k++)for(let l=0;l<6;l++){const n=new Set([...E[k],...E[l]]).size;v+=[0,0,602,12341,493640][n]*a[i][k]*a[j][l];}return v;};const r=[...L];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)r.push(p(i,j));for(let i=0;i<10;i++)r.push(p(i,i)-L[i]);return r;}
function census(){
 const triangles=[[0,1,3],[0,2,4],[1,2,5],[3,4,5]];
 let count=0,checks=0;
 for(let u=0;u<8**6;u++){let x=u,c=[];for(let j=0;j<6;j++){c.push(x%8);x=Math.floor(x/8);}
 // Necessary geometry only; not all surviving cells need be realizable.
 if(triangles.some(t=>t.every(j=>c[j]>0)))continue;
 if(E.some((_,i)=>c[i]>=5&&E.some((_,j)=>j!==i&&c[j]>=5&&!dis(i,j))))continue;
 const z=c.map(k=>k===0?0:-T[k-1]),r=compile(z),s=independent(z);assert(r.every((v,i)=>v===s[i]));count++;checks+=r.length;}
 const r=compile([-869,0,0,0,0,0]);assert(r.slice(0,10).every(x=>x>0)&&r[10]===-12836);
 return {necessary_labelled_cells:count,exact_coefficient_comparisons:checks,control_first_moments:r.slice(0,10),control_product_0_1:r[10]};
}
if(typeof require!=="undefined"&&require.main===module)console.log(JSON.stringify(census()));
if(typeof module!=="undefined")module.exports={compile,census};
