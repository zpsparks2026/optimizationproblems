function check(){
 const bits=n=>Array.from({length:2**n},(_,i)=>i.toString(2).padStart(n,"0")).map(s=>n?s:"");
 const z=s=>[...s].filter(c=>c==="0").length, o=s=>s.length-z(s);
 let local=0, compositions=0, paths=0, residuals=0, controls=0;
 const words=Array.from({length:5},(_,n)=>bits(n)).flat();
 for(const a of words)for(const b of words){
   const loss=z(b)-z(a), gain=o(a)-o(b), d=Math.min(loss,gain);
   if(d<=0)continue;
   for(let M=b.length;M<=5;M++){
     const need=M-b.length+Math.max(0,b.length-a.length);
     for(const tail of bits(need)){
       if(z((b+tail).slice(0,M))-z((a+tail).slice(0,M))<d)throw Error("prefix loss");
       local++;
     }
   }
 }
 for(const a of words)for(const b of words)for(const c of words)for(const d of words){
   let A,B;
   if(c.startsWith(b)){A=a+c.slice(b.length);B=d}
   else if(b.startsWith(c)){A=a;B=d+b.slice(c.length)}
   else continue;
   if(B.length>b.length+d.length||z(A)-z(B)!==z(a)-z(b)+z(c)-z(d)||o(A)-o(B)!==o(a)-o(b)+o(c)-o(d))throw Error("composition");
   compositions++;
 }
 for(let n=3;n<=8;n++){
   for(let len=0;len<=6;len++){
     for(const w of bits(len)){
       let states=new Set(["1,0,0,0"]),D=0,X=0;
       for(const sym of w){
         let next=new Set(); if(sym==="0")D++;else X++;
         for(const key of states){
           const [i,u,v,t]=key.split(",").map(Number);
           const add=(j,du,dv,dt)=>{if(j<1||j>n)return;const U=u+du,V=v+dv,T=t+dt;if(U!==j-1+T-X||V!==D+X-(j-1)-2*T)throw Error("path charge");paths++;next.add([j,U,V,T].join(","))};
           if(sym==="0"){add(i+1,1,0,0);add(i,0,1,0);add(i-1,0,0,1)}
           else add(i+1,0,0,0);
           if(i===n)for(let j=1;j<=n;j++)for(let k=0;k<=3;k++)add(j,j-n+k+(sym==="0"?1:0),n-j-1-2*k,k+1);
         }
         states=next;
       }
       for(const key of states){
         const [i,u,v,t]=key.split(",").map(Number);if(i!==n)continue;
         for(let k=0;k<=3;k++){
           const T=t+k;
           if(u+1-n+k!==T-X||v+n-1-2*k!==D+X-2*T)throw Error("return charge");
           residuals++;
         }
       }
     }
   }
 }
 // u* has zero gain, v has zero loss: both must be rejected as strictly depleting.
 for(const [a,b] of [["","0"],["1",""],["0","1"]]){if(Math.min(z(b)-z(a),o(a)-o(b))>0)throw Error("negative control");controls++}
 // A shortening example removes two zeros and inserts one one, giving one unit of loss in every fixed prefix.
 if(Math.min(z("00")-z("1"),o("1")-o("00"))!==1)throw Error("shortening");controls++;
 // Both directions cannot be pooled: (W0 W1*)(W1 W0*)=W0 W0*.
 if(z("0")-z("1")!==1||z("1")-z("0")!==-1)throw Error("direction");controls++;
 return {local,compositions,paths,residuals,controls};
}
console.log(JSON.stringify(check(),null,2));
