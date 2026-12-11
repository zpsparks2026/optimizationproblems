function occupancyAudit(histogram,rates,mutate=false){
 const D=1n<<176n, P=1n<<256n, M=1n<<80n, A=(x,m)=>{if(!x)throw Error(m)}, ceil=(x,y)=>(x+y-1n)/y;
 const key=s=>s.slice().sort((a,b)=>a[0]-b[0]).map(x=>x.join(",")).join(";");
 const bins=Object.fromEntries(Object.entries(histogram.histograms).map(([mode,hh])=>[mode,Object.entries(hh).map(([k,w])=>{let a=k?k.split(";").map(x=>x.split(",").map(Number)):[];return [a.filter(x=>x[0]===0).map(x=>x.slice(1)),a.filter(x=>x[0]===1).map(x=>x.slice(1)),BigInt(w)]})]));
 const specs=new Map();
 function register(s){if(s.length){specs.set(key(s),s);for(const z of s)specs.set(key([z]),[z]);}}
 for(const hh of Object.values(bins))for(const [a,b] of hh){register(a);register(b)}
 function setup(s){let H=Math.max(...s.map(x=>x[1])),m=s.map(([j,l])=>2**(l-j-1)),u=s.map(([j,l])=>2**(H-l));
  if(m.length===1){m.push(0);u.push(0)}
  const [m1,m2]=m,[s1,s2]=u, outside=2**H-2*(m1*s1+m2*s2),stride=m2+1,len=(m1+1)*stride, stay=[],new1=[],new2=[];
  A(outside>=0&&s.length<=2&&(s.length===1||s[0][0]!==s[1][0]),"invalid spec");
  for(let i=0;i<=m1;i++)for(let j=0;j<=m2;j++){stay.push(BigInt(outside+i*s1+j*s2));new1.push(BigInt((m1-i+1)*(mutate?1:2)*s1));new2.push(BigInt((m2-j+1)*(mutate?1:2)*s2))}
  return {H,m1,m2,stride,len,stay,new1,new2};
 }
 function count(s,limit,onCount){
  const {H,m1,m2,stride,len,stay,new1,new2}=setup(s);let a=Array(len).fill(0n);a[0]=1n;
  for(let n=1;n<=limit;n++){const b=Array(len).fill(0n);let sum=0n;
   for(let i=0;i<=Math.min(m1,n);i++)for(let j=0;j<=Math.min(m2,n-i);j++){const t=i*stride+j;let x=a[t]*stay[t];if(i)x+=a[t-stride]*new1[t];if(j)x+=a[t-1]*new2[t];b[t]=x;sum+=x;}
   a=b;onCount(n,H,sum);
  }
 }
 // Explicit independent ordered-column enumeration for H<=3. Check both unconditioned counts and full-rank lower bound.
 let tinyTests=0,tinyTuples=0;
 function safe(arr,s,H){for(let i=0;i<arr.length;i++)for(let j=i+1;j<arr.length;j++){let x=arr[i],y=arr[j];if(!x||!y||x===y)continue;
   // Bits read in order, MSB first.
   for(const [a,b] of s){const top=1<<(H-a);if(x>=2*top||y>=2*top||!(x&top)||!(y&top))continue;
    let diff=x^y;if(diff>=(1<<(H-b))&&diff<(1<<(H-b+1)))return false;
   }}return true;}
 function rank(arr,H){const piv=Array(H).fill(0);let r=0;for(let x of arr){for(let i=H-1;i>=0&&x;i--)if(x&(1<<i)){if(piv[i])x^=piv[i];else{piv[i]=x;r++;break}}}return r;}
 function full(H,n){let q=1n<<BigInt(n),z=1n;for(let i=0;i<H;i++)z*=q-(1n<<BigInt(i));return z;}
 for(const s of [[[1,2]],[[1,3]],[[2,3]],[[1,3],[2,3]],[[1,2],[2,3]]]){
  count(s,4,(n,H,g)=>{let N=2**H, total=N**n,good=0n,fullGood=0n,fullCount=0n;for(let a=0;a<total;a++){let arr=[],v=a;for(let i=0;i<n;i++){arr.push(v%N);v=Math.floor(v/N)}let ok=safe(arr,s,H),r=rank(arr,H);if(ok)good++;if(r===H){fullCount++;if(ok)fullGood++;}}
   tinyTests++;tinyTuples+=total;A(g===good,"tiny safe count mismatch "+key(s)+"/"+n);
   if(n>=H){let R=full(H,n);A(R===fullCount&&fullGood>=g-BigInt(total)+R,"conditioning mismatch");}
  });
 }
 const av=new Map(),limits=625;let evals=0,maxStates=0;
 const fullCache=new Map();
 for(const [k,s] of specs){maxStates=Math.max(maxStates,setup(s).len);count(s,limits,(n,H,g)=>{if(n<16)return;let hkey=H+","+n,R=fullCache.get(hkey);if(R===undefined){R=full(H,n);fullCache.set(hkey,R)}let lo=g-(1n<<BigInt(H*n))+R;A(g<=(1n<<BigInt(H*n)),"overcount");av.set(n+"|"+k,lo<=0n?0n:lo*D/R);evals++;});}
 function avoid(n,s){if(!s.length)return D;let v=av.get(n+"|"+key(s));A(v!==undefined,"missing avoid");if(s.length===2){let u=av.get(n+"|"+key([s[0]]))+av.get(n+"|"+key([s[1]]))-D;if(u>v)v=u;}return v;}
 const G=Array.from({length:642},()=>[]);for(let a=0;a<=641;a++)for(let d=0;d<=641-a;d++)G[a][d]=a===0||d===0?P:G[a-1][d]+ceil(G[a][d-1],1n<<BigInt(a));
 function mass(mode,n,m){let v=0n;for(const [x,y,w] of bins[mode])v+=(avoid(n,x)*avoid(m,y)/D)*w;return v*P/(M*G[n][m]);}
 let results=[],edges=0;
 for(const rr of rates.results){let b=rr.b,B=0n,choose=1n;for(let k=0;k<=b;k++){let d=b-k;if(Math.min(k,d)>=9){const h=k-2,h2=k+1,e=+rr.paths[h%3][Math.floor(h/3)],f=+rr.paths[h2%3][Math.floor(h2/3)];A((e===0||e===1)&&(f===0||f===1),"path");let w;if(Math.min(k,d)<16)w=D*P/G[k][d];else w=e===0?(f===0?mass("same",k,d):mass("upper",k,d)):(f===0?mass("lower",d,k):mass("same",d,k));B+=choose*w;edges++;}
   if(k<b)choose=choose*BigInt(b-k)/BigInt(k+1);
  }
  let den=D<<BigInt(b);A(B*BigInt(rr.BDen)>=BigInt(rr.BNum)*den,"archived exact B not dominated");let floor=B*1000000000000n/den;A(floor>=BigInt(rr.BFloor),"B floor");results.push({b,lowerNum:String(B),den:String(den),floor:String(floor),priorFloor:rr.BFloor,priorBoundDominated:true});
 }
 return {specs:specs.size,evals,maxStates,tinyTests,tinyTuples,edges,results,scope:"positive occupancy recurrence on exact archived syndrome bins; fixed original orientation paths; independent counting of safe ordered columns; not a new histogram or native proof"};
}
const fs=require('fs'); console.log(JSON.stringify(occupancyAudit(JSON.parse(fs.readFileSync(process.argv[2],'utf8')),JSON.parse(fs.readFileSync(process.argv[3],'utf8')),process.argv.includes('--bad-class')),null,2));
