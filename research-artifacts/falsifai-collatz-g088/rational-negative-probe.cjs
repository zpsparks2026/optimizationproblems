function probeRational(){
 const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return Math.abs(a)};
 const counts={denominators:0,seeds:0,steps:0,cycles:0,primitiveClocks:0,binaryLifts:0,shifts:0,positiveIntegerSecond:0,nonpositiveIntegerSecond:0};
 let witness=null,nonpositive=null;
 const keys=new Set();
 for(let q=5;q<=101;q+=2){if(q%3===0)continue;counts.denominators++;
  for(let start=1;start<=1999;start+=2){if(gcd(start,q)!==1)continue;counts.seeds++;
   let n=start,vals=[],seen=new Map(),vs=[];
   for(let iter=0;iter<200&&n<10000000;iter++){
    counts.steps++;
    if(seen.has(n)){
     let a=seen.get(n),cyc=vals.slice(a),v=vs.slice(a),m=cyc.length;
     let min=Math.min(...cyc),rot=cyc.indexOf(min);cyc=cyc.slice(rot).concat(cyc.slice(0,rot));v=v.slice(rot).concat(v.slice(0,rot));
     const key=q+":"+cyc.join(",");if(keys.has(key))break;keys.add(key);counts.cycles++;
     let k=v.reduce((u,w)=>u+w,0),s=2*m-k;if(m<2||s<=0||s>=m||gcd(m,s)!==1||Math.pow(2,k)<=Math.pow(3,m))break;counts.primitiveClocks++;
     let rho=Array.from({length:m},(_,j)=>(j+s)%m),d=rho.map((r,j)=>(k+r-j)/m);
     for(let phase=0;phase<m;phase++)for(let e0=0;e0<=1;e0++){
      let e=Array(m),Y=Array(m),j=phase,ee=e0,ok=true;
      for(let i=0;i<m;i++){if(ee<0||ee>1){ok=false;break}e[j]=ee;Y[j]=BigInt(cyc[i])*(2n**BigInt(ee));ee+=v[i]-d[j];j=rho[j]}
      if(!ok||ee!==e0||j!==phase)continue;counts.binaryLifts++;
      const V=(x,l)=>x.map((_,j)=>(j<l?2n:1n)*x[(j-l+m)%m]);const de=(x,l)=>V(x,l).map((w,j)=>w-x[j]);const f=e.map(w=>1n+BigInt(w));
      if(Y.some((w,j)=>2n**BigInt(d[j])*Y[rho[j]]!==3n*w+BigInt(q)*f[j]))throw Error("physical rank");
      for(let l=1;l<m;l++){counts.shifts++;let h=de(de(Y,l),l);if(!h.every(w=>w%BigInt(q)===0n))continue;let rec={q,m,k,s,ell:l,phase,e,Y:Y.map(String),h:h.map(w=>String(w/BigInt(q))),cyc,v};
       if(h.every(w=>w>0n)){counts.positiveIntegerSecond++;if(!witness)witness=rec}else{counts.nonpositiveIntegerSecond++;if(!nonpositive)nonpositive=rec}
      }
     }
     break;
    }
    seen.set(n,vals.length);vals.push(n);let t=3*n+q,w=0;while(t%2===0){t/=2;w++}vs.push(w);n=t;
   }
  }
 }
 return {counts,witness,nonpositive,scope:"Finite toy rational-map countercontrol search only. Missing a witness does not establish impossibility."};
}
console.log(JSON.stringify(probeRational(),null,2));
