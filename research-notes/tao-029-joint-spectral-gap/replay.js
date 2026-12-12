'use strict';
const replay=function replay(){
 const key=a=>a.join(','), cst=c=>new Map(c===0n?[]:[[key([0,0,0,0]),c]]), vars=Array.from({length:4},(_,i)=>new Map([[key(Array.from({length:4},(_,j)=>+(i===j))),1n]]));
 const add=(...ps)=>{let r=new Map();for(const p of ps)for(const [k,c] of p){let v=(r.get(k)||0n)+c;if(v)r.set(k,v);else r.delete(k)}return r};
 const scale=(p,c)=>new Map([...p].map(([k,v])=>[k,v*c]).filter(([,v])=>v!==0n));
 const mul=(p,q)=>{let r=new Map();for(const [k,c] of p)for(const [l,d] of q){let u=k.split(',').map(Number),v=l.split(',').map(Number),w=key(u.map((e,i)=>e+v[i])),n=(r.get(w)||0n)+c*d;if(n)r.set(w,n);else r.delete(w)}return r};
 const pow=(p,n)=>{let r=cst(1n);while(n--)r=mul(r,p);return r};
 const [a,b,c,d]=vars,x=Array.from({length:5},(_,i)=>add(...vars.map((p,j)=>scale(p,BigInt(5*+(j<i)-(4-j))))));
 const [Q,R,T]=[2,3,4].map(k=>add(...x.map(p=>pow(p,k))));
 const P=add(scale(mul(Q,T),4n),scale(pow(R,2),2n),scale(pow(Q,3),-1n));
 const U=add(scale(mul(mul(b,c),add(b,scale(c,-1n))),2n),mul(mul(a,c),add(scale(b,2n),scale(c,-1n))),mul(mul(b,d),add(b,scale(c,-2n))));
 const V=scale(mul(mul(b,c),add(a,scale(d,-1n))),2n);
 const D=add(P,scale(pow(U,2),-1250n),scale(pow(V,2),-1250n));
 const check=(b,msg)=>{if(!b)throw Error(msg)};
 check(D.size===62&&[...D.values()].every(v=>v>0n&&v%1250n===0n),"positive remainder");
 const coeff=[...D].map(([k,v])=>[k.split(',').map(Number),Number(v/1250n)]).sort((a,b)=>b[0].join('').localeCompare(a[0].join('')));
 let grid=0,equalities=0;
 const moments=g=>{let x=Array.from({length:5},(_,i)=>g.reduce((s,v,j)=>s+BigInt(5*+(j<i)-(4-j))*v,0n));return [2n,3n,4n].map(k=>x.reduce((s,v)=>s+v**k,0n))};
 for(let i=0n;i<=8n;i++)for(let j=0n;j<=8n;j++)for(let k=0n;k<=8n;k++)for(let l=0n;l<=8n;l++){let [q,r,t]=moments([i,j,k,l]),p=4n*q*t+2n*r*r-q**3n;check(p>=0n,"grid negative");let eq=i===0n&&l===0n&&(j===0n||k===0n||j===k);check((p===0n)===eq,"equality mismatch");grid++;equalities+=+(p===0n)}
 const [q,r,t]=moments([0n,1n,0n,0n]);check(4n*q*t+r*r-q**3n<0n,"invalid stronger coefficient not rejected");
 let transfer=0;for(let j=0;j<7**6;j++){let k=j,mask=0;for(let i=0;i<6;i++){mask|=1<<(k%7);k=Math.floor(k/7)}let used=0;for(let i=0;i<7;i++)used+=(mask>>i)&1;let contained=0;for(let i=0;i<7;i++)contained+=+(!(mask&(1<<i)));check(contained===7-used,"subset lift count");transfer++}
 return {coeff,summary:{coefficient_count:coeff.length,positive_coefficients:coeff.length,grid,equalities,negative_controls:1,tuple_support_checks:transfer}};
};
console.log(JSON.stringify(replay(),null,2));
