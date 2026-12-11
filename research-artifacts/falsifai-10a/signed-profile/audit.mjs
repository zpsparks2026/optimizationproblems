// Zach Sparks / falsIF.ai / GPT-6.2 assisted. Independent exact symbolic check; not a full energy or native proof replay.
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
function audit(cpp,table,analytic,receipt){
 const req=(v,m)=>{if(!v)throw Error(m)},z=n=>Array(n).fill(0),up=(a,b)=>a.map((x,i)=>x+b[i]),un=s=>s.split(",").map(Number);
 const [keys,bell,groups]=table.trim().split("\n").map(s=>JSON.parse(s.split("=")[1].replace(/;\s*$/,"").replaceAll("{","[").replaceAll("}","]")));
 req(cpp.includes("vector<vector<I>> js={{},{I(1)},{I(),-I(1)/v},{-I(1)/v,I(),I(1)/sq(v)},{I(),I(3)/sq(v),I(),-I(1)/powi(v,3)}};"),"C++ J source");
 req(cpp.includes("ms[i][k]=mu*ms[i][k-1]+I(k-1)*var*ms[i][k-2]"),"C++ moment source");
 req(cpp.includes("z=z+c[i][j]*d[i][h]*ms[i][j+h]"),"C++ cross terms");
 req(cpp.includes("mu=v*y/ar")&&cpp.includes("var=r*v/ar"),"C++ tilted normalization");
 req(analytic.includes("moment(i.t+j.t)")&&analytic.includes("j.c,i.c,m.c"),"analytic term source");
 const J=[null,[[0,0,1]],[[1,1,-1]],[[0,1,-1],[2,2,1]],[[1,2,3],[3,3,-1]]];
 const sorted=b=>Array.from({length:4},(_,i)=>b.slice(4*i,4*i+4)).sort((x,y)=>x.join(",").localeCompare(y.join(","))).flat();
 const key=(h,v,u,b)=>[h,v,...u,...sorted(b)].join(",");
 const put=(m,k,c)=>{if(!c)return;let n=(m.get(k)||0n)+c;if(n)m.set(k,n);else m.delete(k)};
 const rawput=(m,h,v,u,b,c)=>put(m,[h,v,...u,...b].join(","),c);
 const eq=(a,b)=>a.size===b.size&&[...a].every(([k,v])=>b.get(k)===v);
 const abs=c=>c<0n?-c:c, fact=n=>{let x=1n;for(let i=2;i<=n;i++)x*=BigInt(i);return x};
 function primitive(p){let m=new Map([["0,0",1n]]);for(let j=1;j<p;j++){let n=new Map();for(let [s,c] of m){let [h,v]=un(s);if(h)put(n,[h-1,v].join(","),c*BigInt(h));put(n,[h+1,v+1].join(","),-c)}m=n}return m}
 // Direct differentiation of exp(-t^2/(2v))*t^h/v^a times all jet factors.
 function direct(p,w){
  let m=new Map();
  if(!p){req(w.length>0,"zero order");let u=z(4),b=z(16);u[0]=1;b[4*w[0]]=1;rawput(m,0,0,u,b,1n);w=w.slice(1)}
  else for(let [s,c] of primitive(p)){let [h,v]=un(s);rawput(m,h,v,z(4),z(16),c)}
  for(let i of w){let n=new Map();for(let [s,c] of m){let [h,v,...rest]=un(s),u=rest.slice(0,4),b=rest.slice(4);let U=u.slice(),B=b.slice();U[0]++;B[4*i]++;
   if(h)rawput(n,h-1,v,U,B,c*BigInt(h));rawput(n,h+1,v+1,U,B,-c);
   for(let j=0;j<3;j++)if(u[j]){U=u.slice();B=b.slice();U[j]--;U[j+1]++;B[4*i]++;rawput(n,h,v,U,B,c*BigInt(u[j]))}
   for(let j=0;j<3;j++)if(b[4*i+j]){B=b.slice();B[4*i+j]--;B[4*i+j+1]++;rawput(n,h,v,u,B,c*BigInt(b[4*i+j]))}
  }m=n}return m;
 }
 function ds(p,q){let out=new Map(),pairs=0;for(let k=0;k<4**q;k++){let w=Array.from({length:q},(_,i)=>Math.floor(k/4**i)%4),d=direct(p,w);for(let [s,c] of d)for(let [t,e] of d){let a=up(un(s),un(t));put(out,key(a[0],a[1],a.slice(2,6),a.slice(6)),c*e);pairs++}}return [out,pairs]}
 function cs(p,q,bl,gs,js){let m=new Map(),raw=[];for(let [k,l,n,local] of gs[q])for(let [j,c,u] of bl[k])for(let [i,d,w] of bl[l])for(let [h,v,a] of js[p+j])for(let [H,V,b] of js[p+i]){
  let s=key(h+H,v+V,up(u,w),local),coef=BigInt(n*c*d*a*b);put(m,s,coef);raw.push([s,coef])}
  return [m,raw];
 }
 // Execute only the pure combinatorial generators extracted from our pinned allowance source.
 const start=analytic.indexOf("const plus=(a,b)"),stop=analytic.indexOf("const loc=new Map()",start),j0=analytic.indexOf("let jj="),j1=analytic.indexOf("const J=[null",j0);
 req(start>=0&&stop>start&&j0>=0&&j1>j0,"generator spans");
 const G=new Function(analytic.slice(start,stop)+"return {gg,bell}")(),JJ=new Function(analytic.slice(j0,j1)+"return jj")();
 const abell=G.bell.map(row=>row.map(x=>[x.k,x.c,x.e])),agroups=G.gg.map(row=>row.map(x=>[x.k,x.l,x.c,x.es.flat()])),aJ=[null,...JJ.map(row=>row.map(x=>[x.t,x.v,x.c]))];
 const cgroups=groups.map(row=>row.map(([k,l,n,ids])=>[k,l,n,ids.flatMap(i=>keys[i])]));
 // Independent moment recurrence on the direct side.
 const moments=[new Map([["0,0",1n]]),new Map([["1,0",1n]])];
 for(let n=2;n<=6;n++){let m=new Map();for(let [s,c] of moments[n-1]){let [h,v]=un(s);put(m,[h+1,v].join(","),c)}for(let [s,c] of moments[n-2]){let [h,v]=un(s);put(m,[h,v+1].join(","),c*BigInt(n-1))}moments.push(m)}
 function md(m){let out=new Map();for(let [s,c] of m){let [h,v,...rest]=un(s);for(let [t,e] of moments[h]){let [a,b]=un(t);put(out,[a,v,b,...rest].join(","),c*e)}}return out}
 function mc(raw,dropVariance=false){let signed=new Map(),absolute=new Map(),n=0;for(let [s,c] of raw){let [h,v,...rest]=un(s);for(let b=0;b<=Math.floor(h/2);b++){if(dropVariance&&b)continue;let a=h-2*b,m=fact(h)/(fact(a)*2n**BigInt(b)*fact(b)),k=[a,v,b,...rest].join(",");put(signed,k,c*m);put(absolute,k,abs(c)*m);n++}}return [signed,absolute,n]}
 const gcd=(a,b)=>{a=abs(a);while(b)[a,b]=[b,a%b];return a||1n},rat=(n,d=1n)=>{let g=gcd(n,d);return [n/g,d/g]},add=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>rat(a[0]*b[0],a[1]*b[1]),pow=(a,n)=>rat(a[0]**BigInt(n),a[1]**BigInt(n));
 function evaluate(m,r){let out=new Map();const v=rat(100n-BigInt(r),100n),a=rat(100n+BigInt(r),100n),mean=mul(v,[a[1],a[0]]),variance=mul(rat(BigInt(r),100n),mean);
  for(let [s,c] of m){let [h,j,k,...rest]=un(s),e=mul(rat(c),mul(pow([v[1],v[0]],j),mul(pow(mean,h),pow(variance,k)))),t=[h,...rest].join(",");out.set(t,add(out.get(t)||[0n,1n],e))}
  return new Map([...out].filter(([s,c])=>c[0]).map(([s,c])=>[s,c.join("/")]));
 }
 const receiptMap=new Map(receipt.rows.map(x=>[[x.r,x.p,x.q].join(","),x]));req(receiptMap.size===70,"receipt coverage");
 let out={orders:0,checks:0,analyticTerms:0,rationalProfiles:0,wordPairs:0,absoluteCoverageKeys:0,signControls:0,varianceControls:0,allowanceControls:0,parityKeys:0,zeroFrequencyKeys:0,detail:[]};
 for(let p=0;p<=4;p++)for(let q=0;p+q<=4;q++){if(!p&&!q)continue;
  const [d,n]=ds(p,q),[c,raw]=cs(p,q,bell,cgroups,J),[a,araw]=cs(p,q,abell,agroups,aJ);out.orders++;out.wordPairs+=n;
  req(eq(d,c)&&eq(c,a),"pre-moment signed map "+p+","+q);
  let D=md(d),[C,A,ct]=mc(raw),[AA,B,at]=mc(araw);
  req(eq(D,C)&&eq(C,AA),"post-moment signed map "+p+","+q);
  req(eq(A,B)&&ct===at,"absolute allowance map "+p+","+q);
  for(let [s,x] of C){req(B.has(s)&&B.get(s)>=abs(x),"allowance undercoverage");const [h,j,k,...rest]=un(s),l=rest.slice(4);let parity=l.reduce((s,x,i)=>s+(i%4===1||i%4===3?x:0),h+rest[1]+rest[3])%2;req(!parity,"odd complete integrand");out.parityKeys++;if(Array.from({length:4},(_,i)=>(l[4*i+1]+l[4*i+3])%2).some(Boolean))out.zeroFrequencyKeys++}
  out.absoluteCoverageKeys+=B.size;
  for(let r of [81,83,85,87,89]){let x=evaluate(D,r),y=evaluate(C,r);req(eq(x,y),"rational map");let rr=receiptMap.get([r,p,q].join(","));req(rr&&rr.terms===at,"archived terms");out.checks++;out.analyticTerms+=at;out.rationalProfiles+=x.size;}
  if(raw.some(([s,x])=>x<0n)){req(!eq(D,mc(raw.map(([s,x])=>[s,abs(x)]))[0]),"sign mutation");out.signControls++}
  if(raw.some(([s])=>un(s)[0]>=2)){req(!eq(D,mc(raw,true)[0]),"variance mutation");out.varianceControls++}
  let broken=new Map(B);let k=broken.keys().next().value;broken.delete(k);req(!eq(A,broken),"omitted allowance mutation");out.allowanceControls++;
  out.detail.push({p,q,orderedPairs:n,signedPre:d.size,signedPost:D.size,absoluteTerms:at,absoluteKeys:B.size});
 }
 return out;
}
const names=["integer_p4.cpp","profiles.inc","analytic_allowance.cjs","analytic-results.json"];
const expected=["3915ddcb8e9b116e43f86b2458b52ff791e0620a","07c2e2f9e516786f821223895fb7db1c1e0f2e86","dc53a0161ad979b9dcfced6b8a0fa331494bfb6f","8ed6c8ee21080cc6670bd18af07d62c13dc45c91"];
const dir=process.argv[2];
if(!dir)throw Error('usage: node audit.mjs PATH_TO_PINNED_CONVENTIONAL_DIRECTORY');
const input=names.map((n,i)=>{const b=readFileSync(dir+'/'+n);if(createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==expected[i])throw Error('wrong pinned file '+n);return b.toString('utf8')});
console.log(JSON.stringify(audit(input[0],input[1],input[2],JSON.parse(input[3])),null,2));
