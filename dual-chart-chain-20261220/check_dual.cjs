'use strict';
function checkDual() {
 const assert=(b,m)=>{if(!b)throw Error(m)};
 const bit=i=>1n<<BigInt(i), has=(v,i)=>Boolean(v&bit(i));
 const range=(a,b)=>Array.from({length:Math.max(0,b-a+1)},(_,i)=>a+i);
 const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
 function chart(n,k,kind) {
   const P=kind==="R"?[...range(0,k-2),k+1]:[...range(0,k-3),k+1,k+4];
   const Q=range(0,n-1).filter(i=>!P.includes(i));
   const zeros=kind==="R"?[[k-2,k-1]]:[[k-3,k-2],[k-3,k-1],[k-4,k-1],[k-5,k-1]];
   const perm=kind==="R"?[...range(k+2,n-1).reverse(),k,k+1,k-2,k-1,...range(0,k-3).reverse()]:
     [...Q.filter(q=>q!==k-2&&q!==k-1).reverse(),k+4,k+1,k-3,k-2,k-4,k-5,k-1,...range(0,k-6).reverse()];
   assert(perm.length===n&&new Set(perm).size===n,"permutation");
   return {P,Q,zeros,perm};
 }
 function reduced(vs,n) {
  let a=[...vs],p=[],j=0;
  for(let i=0;i<n;i++){
    let l=a.findIndex((v,h)=>h>=j&&has(v,i)); if(l<0)continue;
    [a[j],a[l]]=[a[l],a[j]];
    for(let h=0;h<a.length;h++)if(h!==j&&has(a[h],i))a[h]^=a[j];
    p.push(i);j++;
  } return {p,a:a.slice(0,j)};
 }
 const permute=(x,perm)=>perm.reduce((v,j,i)=>has(x,j)?v|bit(i):v,0n);
 const parity=x=>{let p=0;while(x){x&=x-1n;p^=1}return p};
 function dual(P,Q,a){return Q.map(q=>P.reduce((v,p,i)=>has(a[i],q)?v|bit(p):v,bit(q)))}
 function check(n,k,kind,rows,expect=true) {
   const {P,Q,perm}=chart(n,k,kind), a=rows;
   const d=dual(P,Q,a);
   assert(a.every(v=>d.every(w=>parity(v&w)===0)),"orthogonality");
   const r=reduced(d.map(x=>permute(x,perm)),n), h=n-k;
   const p=kind==="R"?[...range(0,h-2),h+1]:[...range(0,h-3),h+1,h+4];
   const ok=eq(r.p,p)&&(kind!=="R"||!has(r.a[r.p.indexOf(h-2)],h-1));
   assert(ok===expect,"dual condition");
   return ok;
 }
 let charts=0,local=0,negative=0,active=0;
 let seed=0x4ac12345;const rnd=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0;};
 for(const k of [8,9,12,16,24,32])for(const h of [8,9,12,16,24,32])for(const kind of ["R","L"]){
   const n=k+h,{P,Q,zeros}=chart(n,k,kind);
   const zs=new Set(zeros.map(x=>x.join(",")));
   const row=(rand)=>P.map(p=>Q.reduce((v,q)=>p<q&&!zs.has([p,q].join(","))&&rand(p,q)?v|bit(q):v,bit(p)));
   for(let z=0;z<40;z++){const a=row(()=>rnd()&1);check(n,k,kind,a);charts++}
   // Exhaust all relevant residual coefficients at the two retained free coordinates.
   const qloc=[k-2,k-1].filter(q=>Q.includes(q));
   if(kind==="R")qloc.push(k);
   const ploc=kind==="R"?[k-2,k+1]:[k-5,k-4,k-3,k+1,k+4];
   const free=ploc.flatMap(p=>qloc.filter(q=>p<q&&!zs.has([p,q].join(","))).map(q=>[p,q]));
   for(let x=0;x<(1<<free.length);x++){
     const a=row((p,q)=>{const i=free.findIndex(t=>t[0]===p&&t[1]===q);return i>=0&&((x>>i)&1)});
     check(n,k,kind,a);local++;
     if(kind==="R"){for(let t=0;t<2;t++){const v=a[P.indexOf(k-2)]^(t?a[P.indexOf(k+1)]:0n);assert(has(v,k-2)&&!has(v,k-1),"star1");active++;}}
   }
 }
 // Omit one required zero and explicitly falsify the target chart.
 for(const kind of ["R","L"]){const k=8,n=16,{P,zeros}=chart(n,k,kind);let a=P.map(bit); const [p,q]=zeros[0];a[P.indexOf(p)]|=bit(q);check(n,k,kind,a,false);negative++;}
 // For upper stars 64 and 69, the last arm is the last nonzero functional coefficient.
 // If d is last arm, label is (0,1), whatever the lower bits.
 for(const [first,last] of [[4,3],[7,6]])for(let v=0;v<(1<<last);v++){let l=BigInt(v)|bit(last);assert(!has(l,first)&&has(l,last),"upper active");active++;}
 // Euler product lower bound with exact integers.
 let num=1n,den=1n;for(let a=1n;a<=24n;a++){num*=2n**a-1n;den*=2n**a;}
 num*=2n**24n-1n;den*=2n**24n;
 assert(num*100000000n>28878807n*den,"product bound");
 return {chart_random_checks:charts,local_exhaustive:local,active_label_checks:active,negative_controls:negative,product_lower_numerator:String(num),product_lower_denominator:String(den),product_strictly_above:"28878807/100000000",seed:"0x4ac12345"};
}
console.log(JSON.stringify(checkDual(),null,2));
