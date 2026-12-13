function run(){
 const gcd=(a,b)=>{if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a||1n};
 const frac=(n,d)=>{let g=gcd(n,d);return[n/g,d/g]};
 const str=x=>x.join("/");
 const key=(a,b,c,d)=>[a,b,c,d].join(",");
 const mon=(i)=>{let v=[0,0,0,0];v[i]=1;return new Map([[v.join(","),1n]])};
 const scale=(p,c)=>new Map([...p].map(([k,v])=>[k,v*BigInt(c)]));
 const add=(...ps)=>{let r=new Map;for(const p of ps)for(const [k,v] of p)r.set(k,(r.get(k)||0n)+v);return r};
 const sub=(p,q)=>add(p,scale(q,-1));
 const mul=(p,q)=>{let r=new Map;for(const [k,v] of p)for(const [l,w] of q){let a=k.split(",").map(Number),b=l.split(",").map(Number),j=a.map((x,i)=>x+b[i]).join(",");r.set(j,(r.get(j)||0n)+v*w)}return r};
 const sq=p=>mul(p,p);
 const [x,y,z,w]=[0,1,2,3].map(mon),S=add(x,y,z,w);
 const fact=n=>{let a=1n;for(let i=2;i<=n;i++)a*=BigInt(i);return a};
 const checks=[];
 function polys(e,split=true,threshold=309){
   e=BigInt(e);let F=scale(x,2n*e),A=split?add(scale(y,2n*e),scale(z,e)):scale(y,2n*e),B=scale(z,split?e:2n*e);
   let H=add(F,A,B),D=sub(scale(S,600),scale(F,3));
   let T=a=>add(scale(a,3),F);
   let norm=a=>sub(mul(add(scale(S,1200),scale(F,-1),scale(a,3)),D),sq(T(a)));
   let Da=norm(A),Db=norm(B),N=add(mul(add(scale(S,600),scale(add(A,B),3),scale(F,-2)),D),scale(mul(T(A),T(B)),2));
   let lower=sub(scale(mul(add(scale(S,600n-18n*e),scale(H,7)),D),2),scale(sq(H),9));
   let P=sub(scale(mul(Da,Db),4n*BigInt(threshold)**2n),scale(sq(N),1000000));
   return {turn:[P,4,1000000n*45000n**2n],Da:[Da,2,22500n],Db:[Db,2,22500n],N:[N,2,45000n],dot_lower:[lower,2,90000n]};
 }
 function coefficients(p,n,d){
  let min=null,at=null,nonpositive=0,count=0;
  for(let i=0;i<=n;i++)for(let j=0;j<=n-i;j++)for(let k=0;k<=n-i-j;k++){
    let l=n-i-j-k,a=[i,j,k,l],v=p.get(key(...a))||0n;
    let f=frac(v*a.reduce((u,j)=>u*fact(j),1n),d*fact(n));
    count++;if(f[0]<=0n)nonpositive++;
    if(min===null||f[0]*min[1]<min[0]*f[1]){min=f;at=a}
  }
  if([...p].some(([k,v])=>v!==0n&&k.split(",").map(Number).reduce((a,b)=>a+b,0)!==n))throw Error("nonhomogeneous");
  return {degree:n,coefficients:count,min:str(min),at,nonpositive};
 }
 const out=Object.fromEntries(Object.entries(polys(27)).map(([k,v])=>[k,coefficients(...v)]));
 for(const [k,v] of Object.entries(out))if(v.nonpositive!==0)throw Error(k);
 const unsplit=coefficients(...polys(27,false).turn);
 if(unsplit.nonpositive!==1)throw Error("unsplit control");
 const lower=coefficients(...polys(27,true,308).turn);
 const expanded=coefficients(...polys(28).turn);
 const vertex=p=>p[0].get("0,0,4,0")||0n;
 if(vertex(polys(27,true,308).turn)>=0n||vertex(polys(28).turn)>=0n)throw Error("vertex controls");
 if((1000n+4n*309n)**2n>=5n*1000n**2n)throw Error("cos72");
 const r=polys(27),Da=r.Da[0].get("0,0,2,0"),N=r.N[0].get("0,0,2,0"),ratio=frac(N,2n*Da);
 if(str(ratio)!=="26129/84671")throw Error("vertex ratio");
 return {scope:"Exact continuous Bernstein positivity for projected-normal envelope on f,A,B>=0,f+A+B<=27/25, using A/B symmetry. No density or native certification.",rows:out,totalCoefficients:Object.values(out).reduce((a,b)=>a+b.coefficients,0),unsplitControl:unsplit,lowerThresholdControl:lower,expandedDomainControl:expanded,vertexRatio:str(ratio),controls:3};
}
console.log(JSON.stringify(run(),null,2));
