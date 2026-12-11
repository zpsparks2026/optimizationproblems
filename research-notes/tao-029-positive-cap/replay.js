function run(w){
 const B=BigInt, N=B(w.N), den=B(w.den), W=B(w.weights_den), es=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]], hs=[[2n,5n,9n],[4331n,10000n,8n],[1231n,2500n,7n]];
 let ans={};
 for(const [a,b,m] of hs){let u=0n,v=0n,x=0n,y=0n,total=0n;
 for(const row of w.support){const wt=B(row[6]);total+=wt;const D=Array.from({length:4},()=>Array(4).fill(den));es.forEach(([i,j],k)=>D[i][j]=D[j][i]=B(row[k]));
 const test=(i,j,k)=>D[i][k]*b>=a*den&&D[j][k]*b>=a*den?1n:0n;
 for(const [i,j] of es){if(2n*D[i][j]!==den)continue;const [k,l]=[0,1,2,3].filter(z=>z!==i&&z!==j),p=test(i,j,k),q=test(i,j,l);
 u+=wt*(2n*m-(N-2n)*(p+q));v+=wt*((m-1n)*(p+q)-2n*(N-3n)*p*q);}
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(i!==j&&2n*D[i][j]===den)for(let k=0;k<4;k++)if(k!==i&&k!==j){const l=6-i-j-k,p=test(i,j,k),q=test(i,j,l);x+=wt*(m-(N-2n)*p);y+=wt*((m-1n)*p-(N-3n)*p*q);}
 }if(total!==W||x!==2n*u||y!==2n*v)throw Error("normalization or ordered replay");ans[`${a}/${b}`]={cap:String(m),first:String(u),second:String(v),den:String(W)};
 }return ans;
}
function controls(){const dot=(x,y)=>x.reduce((s,a,i)=>s+a*y[i],0),R=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let a of [-1,1])for(let b of [-1,1]){let v=[0,0,0,0,0];v[i]=a;v[j]=b;R.push(v)}
 let max=0,pairs=0,contactPairs=0;for(let i=0;i<R.length;i++)for(let j=i+1;j<R.length;j++){pairs++;let t=dot(R[i],R[j]);if(t>1)throw Error("D5 invalid");let k=R.filter((z,l)=>l!==i&&l!==j&&dot(R[i],z)>=1&&dot(R[j],z)>=1).length;max=Math.max(max,k);if(t===1)contactPairs++;if(k>7)throw Error("D5 cap");}
 const e=(a,b)=>{const n=3n*b*b-8n*a*a,d=6n*b*b-8n*a*a;return {n,d,eight:(7n*n+d)**2n<8n*d*d,nine:3n*n<d,ten:5n*n<2n*d}};
 const e7=e(1231n,2500n),bad=e(4923n,10000n),e8=e(4331n,10000n),e9=e(2n,5n);if(!e7.eight||bad.eight||!e8.nine||!e9.ten)throw Error("endpoint control");
 return {D5:{points:R.length,pairs,contactPairs,max},endpoint:[e7,bad,e8,e9].map(o=>({n:String(o.n),d:String(o.d),eight:o.eight,nine:o.nine,ten:o.ten}))};
}
const fs=require('fs');const args=process.argv.slice(2);if(args.length!==2)throw Error('give L48 and L49 JSON paths');console.log(JSON.stringify({witnesses:Object.fromEntries(args.map((f,i)=>[['L48','L49'][i],run(JSON.parse(fs.readFileSync(f,'utf8')))])),controls:controls()},null,2));
