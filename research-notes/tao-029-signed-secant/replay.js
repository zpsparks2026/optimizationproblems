"use strict";
function replay(){
 const ok=(b,m)=>{if(!b)throw Error(m)};
 const zero=()=>new Map(), cn=(k)=>new Map([["0,0,0,0",BigInt(k)]]), v=i=>new Map([[Array.from({length:4},(_,j)=>+(j===i)).join(","),1n]]);
 function add(...ps){const z=zero();for(const p of ps)for(const [m,k]of p)z.set(m,(z.get(m)||0n)+k);for(const[m,k]of z)if(k===0n)z.delete(m);return z}
 const scale=(p,c)=>new Map([...p].map(([m,k])=>[m,k*BigInt(c)]).filter(x=>x[1]!==0n));
 function mul(p,q){const z=zero();for(const [m,k] of p)for(const [n,l]of q){const a=m.split(",").map(Number),b=n.split(",").map(Number),s=a.map((u,i)=>u+b[i]).join(",");z.set(s,(z.get(s)||0n)+k*l)}return add(z)}
 function pow(p,n){let z=cn(1);while(n--)z=mul(z,p);return z}
 const [e,b,c,d]=[0,1,2,3].map(v),g=[add(d,e),b,c,d];
 const x=Array.from({length:5},(_,i)=>add(...g.map((p,j)=>scale(p,5*+(j<i)-(4-j)))));const mom=k=>add(...x.map(p=>pow(p,k)));ok(mom(1).size===0,"trace");const Q=mom(2),R=mom(3),T=mom(4);
 const residual=add(scale(pow(Q,3),3),scale(pow(R,2),2),scale(mul(Q,T),-6),scale(mul(pow(d,4),pow(add(e,scale(c,-1)),2)),-3750));
 ok(residual.size===75,"coefficient count");ok([...residual.values()].every(k=>k>0n&&k%3750n===0n),"positive coefficient");
 for(const m of ["0,6,0,0","0,0,6,0","2,0,0,4"])ok(residual.get(m)>0n,"equality force");
 let grids=0,eq=0,negative=0;
 for(let a=0;a<=8;a++)for(let b=0;b<=8;b++)for(let c=0;c<=8;c++)for(let d=0;d<=8;d++){
  const g=[a,b,c,d].map(BigInt),x=Array.from({length:5},(_,i)=>g.reduce((s,t,j)=>s+BigInt(5*+(j<i)-(4-j))*t,0n)),m=k=>x.reduce((s,t)=>s+t**BigInt(k),0n),q=m(2),r=m(3),t=m(4),p=3n*q**3n+2n*r*r-6n*q*t;ok(p>=0n,"grid");ok((p===0n)===(b===0&&c===0&&(a===0||d===0||a===d)),"equality");grids++;if(p===0n)eq++;if(3n*q**3n+r*r-6n*q*t<0n)negative++;
 }
 ok(negative>0,"stronger false control");let cells=0;
 for(let l=-8;l<=8;l++)for(let h=l;h<=8;h++)for(let r=l;r<=h;r++)for(let q=1;q<=10;q++){const L=BigInt(l),H=BigInt(h),Q=BigInt(q),R=BigInt(r)*Q;const D=(L+H)*R-L*H*Q;ok(Q*D-R*R===(R-L*Q)*(H*Q-R),"secant");ok(4n*(Q*D-R*R)<=(H-L)**2n*Q*Q,"error");cells++}
 // pseudo spectrum (4,0,9) passes old scalar blocks, both joint lower and rank PSD, but upper fails.
 ok(7n*16n<=30n*9n&&20n*9n<=13n*16n&&4n*9n>=16n,"old quartic/lower");
 ok(5n*9n>=16n&&4n*16n>=5n*9n,"PSD diagonal conditions");ok(6n*9n>3n*16n,"upper violated");
 return {residual_coefficients:residual.size,minimum_coefficient:String([...residual.values()].reduce((a,b)=>a<b?a:b)),grids,equality_cases:eq,stronger_false_controls:negative,secant_tests:cells,coefficients:Object.fromEntries([...residual].sort().map(([m,k])=>[m,String(k/3750n)]))}
}
console.log(JSON.stringify(replay(),null,2));
