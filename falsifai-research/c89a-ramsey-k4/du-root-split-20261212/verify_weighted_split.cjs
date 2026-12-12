/* Independent exact arithmetic replay of a single weighted root split. 
   No upstream source matrix or upstream verifier is included. The base density
   is the published exact Du theorem, not recounted here. */
function verify(x,c){
 const need=(a,m)=>{if(!a)throw Error(m)};
 const n=x.n,q=x.q,m=x.m,D=x.D,d=BigInt(D),K=x.K,W=x.W_sum;
 need(x.schema==="C89a_K4_RAMSEY_WEIGHTED_GRAPHON_V1"&&n===192&&q===40&&m===7680&&K===13&&D===16777216&&W===503316504,"schema");
 need(c.schema==="falsifai.c89a.single_weighted_root_split.v1"&&c.base.sha256==="e4d5bdc7354c459ba86031847f290802dabd7769ef77b91ee63004b6ac0e8222","candidate identity");
 const maps=[],weights=[];let ws=0n,checks=0;
 for(let a=0;a<n;a++){
  need(x.nb[a].length===K&&x.Cc_r[a].length===n&&x.F_q[a].length===K&&x.W_q[a].length===q,"shape");
  const map=new Map;for(let e=0;e<K;e++){let b=x.nb[a][e];need(Number.isInteger(b)&&b>=0&&b<n&&b!==a&&!map.has(b),"neighbor");map.set(b,e)}maps.push(map);
  for(let b=0;b<n;b++)need((x.Cc_r[a][b]===0||x.Cc_r[a][b]===1)&&x.Cc_r[a][b]===x.Cc_r[b][a],"coarse");
  for(let w of x.W_q[a]){need(Number.isSafeInteger(w)&&w>0,"weight");weights.push(BigInt(w));ws+=BigInt(w)}
 }
 need(ws===BigInt(W),"weight sum");
 for(let a=0;a<n;a++)for(let [b,k]of maps[a]){
  let rk=maps[b].get(a);need(rk!==undefined,"reciprocal");let F=x.F_q[a][k];need(F.length===q,"block");for(let s=0;s<q;s++){need(F[s].length===q,"row");for(let t=0;t<q;t++){let v=F[s][t];need(Number.isInteger(v)&&v>=0&&v<=D&&v===x.F_q[b][rk][t][s],"entry");checks++}}
 }
 function at(i,j){let a=Math.floor(i/q),b=Math.floor(j/q),k=maps[a].get(b);return k===undefined?D*x.Cc_r[a][b]:x.F_q[a][k][i%q][j%q]}
 const i=c.root;need(Number.isInteger(i)&&i>=0&&i<m,"root");let wi=weights[i],J=[],seen=new Set;
 for(let pair of c.amplitudes){need(Array.isArray(pair)&&pair.length===2,"amplitude");let [j,a]=pair;need(Number.isInteger(j)&&j>=0&&j<m&&j!==i&&!seen.has(j)&&Number.isSafeInteger(a)&&a!==0,"amplitude id");seen.add(j);let v=at(i,j);need(Math.abs(a)<=Math.min(v,D-v),"capacity");J.push({j,a:BigInt(a),w:weights[j]})}
 need(J.length>0,"empty amplitude");
 let rows=new Map;for(let u of [{j:i},...J])rows.set(u.j,Uint32Array.from({length:m},(_,l)=>at(u.j,l)));
 const ri=rows.get(i),d3=d*d*d,ii=BigInt(at(i,i));let L=0n,M=0n,literalTerms=0,nonbinaryProducts=0,pairs=0;
 for(let u=0;u<J.length;u++)for(let v=u;v<J.length;v++){
  let j=J[u],k=J[v],rj=rows.get(j.j),rk=rows.get(k.j),jk=BigInt(at(j.j,k.j)),red=0n,blue=0n,rb=0n,bb=0n;
  // Literal scan over all 7680 labels. No grouping, modular arithmetic or limb arithmetic.
  // Binary all-full products are collected by adding their exact weights.
  for(let l=0;l<m;l++){
   let a=ri[l],b=rj[l],z=rk[l],w=weights[l];
   if(a===D&&b===D&&z===D)rb+=w;else if(a!==0&&b!==0&&z!==0){red+=w*BigInt(a)*BigInt(b)*BigInt(z);nonbinaryProducts++}
   if(a===0&&b===0&&z===0)bb+=w;else if(a!==D&&b!==D&&z!==D){blue+=w*BigInt(D-a)*BigInt(D-b)*BigInt(D-z);nonbinaryProducts++}
   literalTerms++;
  }
  red+=rb*d3;blue+=bb*d3;
  let Q=jk*red+(d-jk)*blue,F=ii*jk+(d-ii)*(d-jk),mult=u===v?1n:2n;
  L+=12n*wi*mult*j.w*k.w*j.a*k.a*Q;
  M+=6n*wi*wi*mult*j.w*k.w*j.a*j.a*k.a*k.a*F;pairs++;
 }
 const DN=1347908690412308066654391025445228768846182874475220525538088850924656102407n,DD=44723324857499088630017415751205910180002103085636290898536363352672413155328n;
 need(BigInt(x.claimed_c4_num)===DN&&BigInt(x.claimed_c4_den)===DD&&BigInt(c.base.exactNumerator)===DN&&BigInt(c.base.exactDenominator)===DD,"published base pin");
 let H=ws**4n*d**6n;need(DN*H%DD===0n,"base scaling");let B=DN*H/DD,N=B+L+M;
 const gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t}return a},g=gcd(N,H),s=10n**16n,up=(N*s+H-1n)/H;
 need(B===BigInt(c.base.rawB)&&H===BigInt(c.base.rawH),"base metadata");
 need(L===BigInt(c.correction.L)&&M===BigInt(c.correction.M)&&L+M===BigInt(c.correction.delta),"correction mismatch");
 need(N===BigInt(c.newRawNumerator)&&H===BigInt(c.newRawDenominator)&&N/g===BigInt(c.reducedNumerator)&&H/g===BigInt(c.reducedDenominator),"endpoint mismatch");
 need(N*DD<DN*H&&M>=0n&&N*s<=up*H&&(up-1n)*H<N*s,"strict improvement/rounding");
 need(up===BigInt(c.outwardNumerator)&&s===BigInt(c.outwardDenominator),"rounded claim");
 return {matrixChecks:checks,root:i,amplitudes:J.length,pairs,literalTerms,nonbinaryProducts,L:String(L),M:String(M),delta:String(L+M),rawNumerator:String(N),rawDenominator:String(H),reducedNumerator:String(N/g),reducedDenominator:String(H/g),outwardNumerator:String(up),outwardDenominator:String(s),exactImprovementNumerator:String(DN*H-N*DD),exactImprovementDenominator:String(DD*H),sourceBaseRecount:false,strictImprovement:true};
}
function weightedControl(){
 const d=11n,edges=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];let seed=267,rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n},tested=0,tuples=0,strict=0;
 for(let t=0;t<40;t++){
  const n=4,w=Array.from({length:n},()=>BigInt(rand(7)+1)),R=Array.from({length:n},()=>Array(n).fill(0n)),A=Array(n).fill(0n);
  for(let i=0;i<n;i++)for(let j=i;j<n;j++){let v=i===j?BigInt(rand(2))*d:BigInt(rand(12));R[i][j]=R[j][i]=v}
  const root=t%n;for(let j=0;j<n;j++)if(j!==root){let r=R[root][j],c=Number(r<d-r?r:d-r);A[j]=BigInt(rand(2*c+1)-c)}
  let old=0n,ref=0n;for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(let k=0;k<n;k++)for(let l=0;l<n;l++){
   let ix=[i,j,k,l],weight=w[i]*w[j]*w[k]*w[l];
   function p(mask){let a=1n,b=1n;for(let [s,t]of edges){let i=ix[s],j=ix[t],z=R[i][j];if(mask>=0){if(i===root&&j!==root)z+=A[j]*(((mask>>s)&1)?1n:-1n);else if(j===root&&i!==root)z+=A[i]*(((mask>>t)&1)?1n:-1n)}if(z<0n||z>d)throw Error("control capacity");a*=z;b*=d-z}return a+b}
   old+=weight*p(-1);for(let mask=0;mask<16;mask++){ref+=weight*p(mask);tuples++}
  }
  let L=0n,M=0n;for(let j=0;j<n;j++)for(let k=0;k<n;k++){let Q=0n;for(let l=0;l<n;l++)Q+=w[l]*(R[j][k]*R[root][l]*R[j][l]*R[k][l]+(d-R[j][k])*(d-R[root][l])*(d-R[j][l])*(d-R[k][l]));L+=12n*w[root]*w[j]*w[k]*A[j]*A[k]*Q;M+=6n*w[root]*w[root]*w[j]*w[k]*A[j]*A[j]*A[k]*A[k]*(R[root][root]*R[j][k]+(d-R[root][root])*(d-R[j][k]))}
  if(ref-16n*old!==16n*(L+M))throw Error("weighted control "+t);
  if(L+M!==0n)strict++;tested++;
 }
 return {tested,tuples,nonzero:strict};
}
module.exports={verify,weightedControl};
if(typeof require!=="undefined"&&require.main===module){
 const fs=require("fs"),crypto=require("crypto"),zlib=require("zlib");const [source,cert]=process.argv.slice(2);if(!source||!cert)throw Error("usage: node verify_weighted_split.cjs DU_CERTIFICATE.json.gz DU_FROZEN_WITNESS.json");
 const bytes=fs.readFileSync(source);if(bytes.length!==4929767||crypto.createHash("sha256").update(bytes).digest("hex")!=="e4d5bdc7354c459ba86031847f290802dabd7769ef77b91ee63004b6ac0e8222")throw Error("source pin");
 const x=JSON.parse(zlib.gunzipSync(bytes)),c=JSON.parse(fs.readFileSync(cert,"utf8"));console.log(JSON.stringify({weightedControl:weightedControl(),result:verify(x,c)},null,2));
}
