'use strict';
// Numerical search only. A candidate counts only after exact BigInt PSD and flag tests.
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
function eig(A){let a=A.map(r=>r.slice()),v=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>+(i===j)));
for(let sweep=0;sweep<24;sweep++){let p=0,q=1,max=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)if(Math.abs(a[i][j])>max){p=i;q=j;max=Math.abs(a[i][j])}if(max<1e-13)break;
let tau=(a[q][q]-a[p][p])/(2*a[p][q]),t=(tau>=0?1:-1)/(Math.abs(tau)+Math.sqrt(1+tau*tau)),c=1/Math.sqrt(1+t*t),sn=t*c,ap=a[p][p],aq=a[q][q],z=a[p][q];a[p][p]=ap-t*z;a[q][q]=aq+t*z;a[p][q]=a[q][p]=0;
for(let i=0;i<4;i++)if(i!==p&&i!==q){let x=a[i][p],y=a[i][q];a[i][p]=a[p][i]=c*x-sn*y;a[i][q]=a[q][i]=sn*x+c*y}for(let i=0;i<4;i++){let x=v[i][p],y=v[i][q];v[i][p]=c*x-sn*y;v[i][q]=sn*x+c*y}}
return {values:a.map((r,i)=>r[i]),v}}
function clip(x,a,b){return Math.min(b,Math.max(a,x))}
function search(box,slots,P,steps=100){let D=1000000,lo=box.map(([l],i)=>Math.max(l*100,slots[i].l*100+ +(slots[i].l!==slots[i].h))),hi=box.map(([l,h],i)=>Math.min(h*100,slots[i].h*100));if(lo.some((l,i)=>l>hi[i]))return {reason:"no_grid_inside_contracted_category"};let x=lo.map((l,i)=>(l+hi[i])/(2*D)),best=-Infinity;const m=()=>{let a=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>+(i===j)));for(let i=0;i<6;i++){let [j,k]=E[i];a[j][k]=a[k][j]=x[i]}return a};
for(let step=0;step<=steps;step++){let r=x.map((t,i)=>clip(Math.round(t*D),lo[i],hi[i]));if(P.inCategory(r,D,slots)&&P.psd(r,D).ok)return {x:r,D,step};let e=eig(m()),min=Math.min(...e.values);best=Math.max(best,min);if(step===steps)break;let vv=e.v;for(let i=0;i<6;i++){let [j,k]=E[i],z=0;for(let l=0;l<4;l++)z+=vv[j][l]*vv[k][l]*Math.max(e.values[l],0.000001);x[i]=clip(z,lo[i]/D,hi[i]/D)}}
return {reason:"search_failed",best}}
module.exports={search,eig};
