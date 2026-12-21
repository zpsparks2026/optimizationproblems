function checker(){
const assert=(x,msg)=>{if(!x)throw Error(msg)};
const z=[0n,0n],o=[1n,0n],t=[0n,1n];
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]], sub=(a,b)=>[a[0]-b[0],a[1]-b[1]], mul=(a,b)=>[a[0]*b[0]+a[1]*b[1],a[0]*b[1]+a[1]*b[0]-a[1]*b[1]];
const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
function sign(a){const u=2n*a[0]-a[1],v=a[1];if(!v)return u<0n?-1:u>0n?1:0;if(!u)return v>0n?1:-1;if((u>0n)===(v>0n))return u>0n?1:-1;const d=u*u-5n*v*v;return d===0n?0:d>0n?(u>0n?1:-1):(v>0n?1:-1)}
const powers=new Map([[0,o]]);for(let k=1;k<=1024;k++){powers.set(k,mul(powers.get(k-1),t));powers.set(-k,mul(powers.get(1-k),[1n,1n]))}const pow=k=>powers.get(k);
let right=0,left=0,rank=0,negative=0,free=0,balanced=0,cost=0;
for(let n=3;n<=256;n++){
 const den=sub(o,pow(n));
 for(let K=0;K<=n-3;K++){const num=mul(pow(n-3-K),sub(o,pow(K+1)));assert(sign(sub(den,num))>0,"right cap");right++}
 assert(sign(sub(den,mul(pow(-1),sub(o,pow(n-1)))))<0,"right sharpness");negative++;
 for(let B=0;B<=n-3;B++){
   const form=mul(pow(2*(n-1-B)-3),sub(o,pow(2*(B+1))));
   assert(sign(sub(o,form))>0,"left cap");left++;
   if(n<=96){let direct=z;for(let b=0;b<=B;b++)direct=add(direct,pow(2*(n-1-b)-2));assert(eq(form,direct),"left sum");left++}
 }
 assert(sign(sub(o,mul(pow(-1),sub(o,pow(2*(n-1))))))<0,"left sharpness");negative++;
 for(let m=1;m<=n-2;m++){const u=sub(o,pow(m));const num=mul(pow(n-2-m),mul(u,u));assert(sign(sub(den,num))>0,"finite rank");rank++}
}
const fact=[1n];for(let i=1;i<=20;i++)fact.push(fact[i-1]*BigInt(i));
const bin=(n,k)=>k<0||k>n?0n:fact[n]/fact[k]/fact[n-k];
const put=(map,w,c)=>{const v=(map.get(w)||0n)+c;if(v)map.set(w,v);else map.delete(w)};
for(let m=1;m<=10;m++){
 const actual=new Map(),target=new Map(),weight=Array(m).fill(0n);
 for(let a=0;a<=m;a++)put(target,"D".repeat(m-a)+"X".repeat(m)+"D".repeat(a),(a%2?-1n:1n)*bin(m,a));
 put(target,"",-fact[m]);
 for(let j=0;j<m;j++)for(let l=0;l<=m-1-j;l++)for(let k=1;k<=m-l;k++){
   const p=m-k-l,r=m-1-l;
   const c=fact[m]/(fact[p]*fact[k])*bin(m-1-j,l);
   for(let a=0;a<=p;a++)for(let b=0;b<k;b++){
     const L="D".repeat(p-a)+"X".repeat(j)+"D".repeat(a+k-1-b);
     const W="D".repeat(b)+"X".repeat(m-1-j-l);
     const v=c*bin(p,a)*bin(k-1,b)*( (a+b)%2?-1n:1n);
     assert((L+W).split("D").length-1===r&&(L+W).split("X").length-1===r,"balanced");balanced++;
     weight[r]+=v<0n?-v:v;
     put(actual,L+"DX"+W,v);put(actual,L+"XD"+W,-v);put(actual,L+W,-v);
   }
 }
 assert(actual.size===target.size&&[...actual].every(([w,c])=>target.get(w)===c),"free polynomial");free++;
 for(let r=0;r<m;r++){assert(weight[r]===fact[m]*bin(m,r)*(2n**BigInt(r))*(2n**BigInt(r+1)-1n)/fact[r+1],"cost");cost++}
}
return {right,left,rank,sharpness_controls:negative,free_polynomial:free,balanced_terms:balanced,cost_coefficients:cost,total:right+left+rank+negative+free+balanced+cost};
}
console.log(JSON.stringify(checker(),null,2));
