// Node.js >=18; run: node verify_refinement.cjs BASE_GZ S001_DIR
// BASE_GZ is the pinned external witness; S001_DIR contains 8 witness shards and expected JSONs.
const fs=require('node:fs'),zlib=require('node:zlib'),crypto=require('node:crypto'),path=require('node:path');
function checkBooks(W,books,expected,S){
 const n=W.block_weights.length,R=W.red_probability_numerators,d=W.edge_probability_denominator,D=BigInt(d),D3=D**3n;
 const assert=(v,m)=>{if(!v)throw Error(m)};
 assert(n===3840&&d===1048576&&W.block_weights.every(v=>v===1),"base shape or weights");
 assert(R.length===n,"row count");
 for(let i=0;i<n;i++){assert(R[i].length===n,"row length");for(let j=0;j<n;j++)assert(Number.isSafeInteger(R[i][j])&&R[i][j]>=0&&R[i][j]<=d&&R[i][j]===R[j][i],"base entry invalid");}
 const caps=new Map(), bits=new Uint16Array(n), centers=new Set(), centerVertices=new Set();
 let q3=0n,q4=0n,checked=0,edgeAmps=0,triangles=0,triangleBaseTerms=0,quarticTerms=0;
 const key=(i,j)=>Math.min(i,j)*n+Math.max(i,j);
 const C=(i,j,k,l)=>{const a=BigInt(R[i][j]),b=BigInt(R[k][l]);return a*b+(D-a)*(D-b);};
 function Q(i,j,k){
  const I=R[i],J=R[j],K=R[k];let count=0,v=0n;
  for(let l=0;l<n;l++){const a=I[l],b=J[l],c=K[l];
   if((a===0||a===d)&&(b===0||b===d)&&(c===0||c===d)){if(a===b&&b===c)count+=a===0?-1:1;}
   else {const A=BigInt(a),B=BigInt(b),C=BigInt(c);v+=A*B*C-(D-A)*(D-B)*(D-C);}
  }
  triangleBaseTerms+=n;return v+BigInt(count)*D3;
 }
 let minDelta=null,maxDelta=null;
 for(let mi=0;mi<books.length;mi++){
  const B=books[mi],a=B.a,b=B.b;assert(Number.isInteger(a)&&Number.isInteger(b)&&0<=a&&a<b&&b<n&&!centers.has(key(a,b)),"center invalid");
  assert(!centerVertices.has(a)&&!centerVertices.has(b),"centers not matching");centerVertices.add(a);centerVertices.add(b);centers.add(key(a,b));
  const edges=[],adj=new Map(),tips=[],seen=new Set();
  function edge(i,j,v){
   assert(Number.isSafeInteger(v),"non-integer amplitude");if(v===0)return;
   const k=key(i,j),used=(caps.get(k)||0)+Math.abs(v);assert(used<=Math.min(R[i][j],d-R[i][j]),"capacity exceeded");
   caps.set(k,used);const z=BigInt(v);edges.push([i,j,z]);edgeAmps++;
   if(!adj.has(i))adj.set(i,[]);if(!adj.has(j))adj.set(j,[]);
   adj.get(i).push([j,z]);adj.get(j).push([i,z]);
  }
  edge(a,b,B.x);
  for(const t of B.tips){assert(t.length===3&&Number.isInteger(t[0])&&t[0]>=0&&t[0]<n&&t[0]!==a&&t[0]!==b&&!seen.has(t[0]),"tip invalid");seen.add(t[0]);edge(a,t[0],t[1]);edge(b,t[0],t[2]);tips.push([t[0],BigInt(t[1]),BigInt(t[2])]);}
  for(const i of adj.keys())bits[i]++;
  const x=BigInt(B.x);let u3=0n,u4=0n;
  for(const [i,u,v] of tips)if(x*u*v!==0n){u3+=24n*x*u*v*Q(a,b,i);triangles++;}
  for(const [i,j,z] of edges){u4+=6n*z**4n*C(i,i,j,j);quarticTerms++;}
  for(const [i,neighbors] of adj){for(let j=0;j<neighbors.length;j++)for(let k=j+1;k<neighbors.length;k++){const [v,z]=neighbors[j],[w,y]=neighbors[k];u4+=12n*z*z*y*y*C(i,i,v,w);quarticTerms++;}}
  for(let j=0;j<tips.length;j++)for(let k=j+1;k<tips.length;k++){const [i,u,v]=tips[j],[l,w,z]=tips[k];if(u*v*w*z!==0n){u4+=24n*u*v*w*z*C(a,b,i,l);quarticTerms++;}}
  const ref=expected[mi];assert(ref.a===a&&ref.b===b&&BigInt(ref.cubic)===u3&&BigInt(ref.quartic)===u4&&BigInt(ref.delta)===u3+u4,"mode mismatch "+mi);
  const delta=u3+u4;if(minDelta===null||delta<minDelta)minDelta=delta;if(maxDelta===null||delta>maxDelta)maxDelta=delta;
  q3+=u3;q4+=u4;checked++;
 }
 assert(checked===expected.length,"missing mode");
 const den=BigInt(n)**4n*D**6n,baseN=3402599865074642607619208992710681433031188189n,baseD=112897522567561279654024573755282330124025856000n;
 assert(den%baseD===0n,"incompatible normalization");const baseRaw=baseN*(den/baseD),delta=q3+q4,candidate=baseRaw+delta;
 assert(q3===BigInt(S.cubic)&&q4===BigInt(S.quartic)&&delta===BigInt(S.delta)&&candidate===BigInt(S.candidateRaw),"summary mismatch");
 let children=0n,hist={};for(const b of bits){children+=2n**BigInt(b);hist[b]=(hist[b]||0)+1;}
 assert(children===BigInt(S.childClassCount),"child count mismatch");
 const gcd=(a,b)=>{a=a<0n?-a:a;while(b){[a,b]=[b,a%b];}return a;};const frac=(a,b)=>{const g=gcd(a,b);return [String(a/g),String(b/g)]};
 const staN=544416702963479534354424655876570459894446711323n,staD=18063603610809804744643931800845172819844136960000n;
 const floor=(a,b,k)=>{let s=(a*10n**BigInt(k)/b).toString().padStart(k+1,"0");return s.slice(0,-k)+"."+s.slice(-k);};
 return {mode_checks:checked,center_matching_vertices:centerVertices.size,nonzero_amplitudes:edgeAmps,capacity_edges:caps.size,triangles,triangleBaseTerms,quarticTerms,child_classes:String(children),bit_histogram:hist,cubic:String(q3),quartic:String(q4),delta:String(delta),min_mode_delta:String(minDelta),max_mode_delta:String(maxDelta),den:String(den),base_raw:String(baseRaw),candidate_raw:String(candidate),candidate_fraction:frac(candidate,den),candidate_floor30:floor(candidate,den,30),strict_rounded_upper:candidate*10n**17n<=3013883499930435n*den,exact_improvement_vs_Iqbal:frac(-delta,den),improvement_floor30:floor(-delta,den,30),improvement_vs_Sta:frac(staN*den-candidate*staD,staD*den),base_scope:"External base numerator remains conditional; no base full K4 recount here."};
}
// Inputs: decoded base graphon W; concatenate all eight JSON book_witness parts in numeric order; prior book_mode_totals and summary; output checkBooks(W,books,expected,S).

function exactControls(){
 const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]], assert=(b,m)=>{if(!b)throw Error(m)};
 const masks=[];for(let m=1;m<64;m++){let par=0;for(let e=0;e<6;e++)if(m>>e&1)par^=(1<<E[e][0])|(1<<E[e][1]);if(!par)masks.push(m);}
 assert(masks.length===7,"seven even masks");let disjoint=0;for(let a of masks)for(let b of masks){assert((a&b)!==0,"disjoint even subgraphs");disjoint++;}
 let survivors=0;for(let t=0;t<4**6;t++){let z=t,p=[0,0,0,0],seen=new Set();for(let e=0;e<6;e++){let k=z%4;z=Math.floor(z/4);if(k){p[k]^=(1<<E[e][0])|(1<<E[e][1]);seen.add(k);}}if(p.every(x=>x===0)){survivors++;assert(seen.size<=1,"multiple surviving modes");}}
 assert(survivors===22,"survivor count");
 let state=0x1309;const rnd=n=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state%n;};
 let comparisons=0,weightedChecks=0,repeated=0,signAssignments=0,sharedBad=0,capacityReject=0;
 const den=12n;
 function prod(arr){return arr.reduce((x,y)=>x*y,1n)}
 function mono(arr){return prod(arr)+prod(arr.map(x=>den-x))}
 function formula(R,A,labels){let orig=E.map(([i,j])=>R[labels[i]][labels[j]]),ans=mono(orig);for(let m=0;m<A.length;m++)for(const mask of masks){let a=1n,red=1n,blue=1n,k=0;for(let e=0;e<6;e++){if(mask>>e&1){let [i,j]=E[e];a*=A[m][labels[i]][labels[j]];k++;}else{red*=orig[e];blue*=den-orig[e];}}ans+=a*(red+(k%2?-blue:blue));}return ans;}
 function direct(R,A,labels,shared=false){let sum=0n,m=shared?1:A.length;for(let mask=0;mask<2**(4*m);mask++){let arr=E.map(([i,j])=>{let x=R[labels[i]][labels[j]];for(let r=0;r<A.length;r++){let bit=shared?0:r;let si=(mask>>(bit*4+i))&1,sj=(mask>>(bit*4+j))&1;x+=(si===sj?1n:-1n)*A[r][labels[i]][labels[j]];}if(x<0n||x>den)throw Error("inadmissible");return x;});sum+=mono(arr);signAssignments++;}return sum;}
 for(let trial=0;trial<14;trial++){let n=3,R=Array.from({length:n},()=>Array(n).fill(0n)),A=[0,1].map(()=>Array.from({length:n},()=>Array(n).fill(0n)));for(let i=0;i<n;i++)for(let j=i;j<n;j++){let a=BigInt(4+rnd(5)),v=BigInt(rnd(5)-2),w=BigInt(rnd(5)-2);R[i][j]=R[j][i]=a;A[0][i][j]=A[0][j][i]=v;A[1][i][j]=A[1][j][i]=w;}
 let total1=0n,total2=0n,weights=[1n,2n,3n];
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(let k=0;k<n;k++)for(let l=0;l<n;l++){let lab=[i,j,k,l],want=formula(R,A,lab),got=direct(R,A,lab);assert(got===256n*want,"sign expectation mismatch");comparisons++;if(new Set(lab).size<4)repeated++;const w=prod(lab.map(x=>weights[x]));total1+=w*got;total2+=w*want;
 if(trial===0&&direct(R,A,lab,true)!==16n*want)sharedBad++;
 }
 assert(total1===256n*total2,"weighted aggregation mismatch");weightedChecks++;
 }
 const R=[[6n]],A=[[[4n]],[[4n]]];try{direct(R,A,[0,0,0,0]);}catch(e){assert(e.message==="inadmissible","unexpected error");capacityReject++}
 assert(sharedBad>0&&capacityReject===1,"adversarial controls did not reject");
 return {even_masks:masks,pairwise_intersections:disjoint,mode_label_assignments:4**6,survivors,ordered_label_cases:comparisons,repeated_label_cases:repeated,unequal_weight_graphons:weightedChecks,direct_sign_assignments:signAssignments,shared_sign_counterexamples:sharedBad,inadmissible_capacity_rejected:capacityReject,scope:"Exact finite controls support but do not substitute for universal analytic proof."};
}
const [base,dir]=process.argv.slice(2);if(!base||!dir)throw Error('usage: node verify_refinement.cjs BASE_GZ S001_DIR');
const raw=fs.readFileSync(base);if(crypto.createHash('sha256').update(raw).digest('hex')!=='c343f8e85b8d6619e93d3a7320f89339619c7d56b2226ee35b69f17aacf8ff4e')throw Error('base hash mismatch');
const manifest={"base_commit":"7bcba0f1b9a4c98c0a6dc98ffeec8c28388d8d98","base_blob":"76a649c113c3ea4dffb4eed46eac2ab4e37a6f04","base_crc":"f1e029de","base_compressed_bytes":1277790,"base_uncompressed_bytes":74586845,"decoder_blob":"18bec3cb45dd341b7fb3fa8f054f02cd4824cc42","refinement_commit":"37a1a86a61d054775d1f9bb2ddca9802d93f0d7b","witness_parts":[{"file":"book_witness_0.json","blob":"167e2796be511bd83ab33c692a3ff8f5c2f5ac71"},{"file":"book_witness_1.json","blob":"9a624f60902f264420228e68f7890706f41f60d8"},{"file":"book_witness_2.json","blob":"18008991680a71eaa4b013a2b1dd3906565fd7db"},{"file":"book_witness_3.json","blob":"ebf7241c84355cd219d209c9fe78359dcb49eb40"},{"file":"book_witness_4.json","blob":"5cc73f6060e82be44563165426ef68b7905ee763"},{"file":"book_witness_5.json","blob":"bef9feccca5b0c972668fc1dd7a3ab2ed3b0a04e"},{"file":"book_witness_6.json","blob":"fe69f2ca73ebb2f8ae565a515ba9c25a001ff731"},{"file":"book_witness_7.json","blob":"3add27d21366b9217f16e779a46bcdcaf2e66c9f"}],"prior_mode_totals_blob":"21e0568105f4df851916316cdca24edcebec69de","prior_summary_blob":"4abdd7ba8ecb8c153b6fa18ab3164d2ad4c8624b"};
function input(name,sha){const x=fs.readFileSync(path.join(dir,name));const h=crypto.createHash('sha1').update('blob '+x.length+'\0').update(x).digest('hex');if(h!==sha)throw Error('blob hash mismatch: '+name);return JSON.parse(x);}
const W=JSON.parse(zlib.gunzipSync(raw)), books=manifest.witness_parts.flatMap(p=>input(p.file,p.blob)), totals=input('book_mode_totals.json',manifest.prior_mode_totals_blob),summary=input('book_independent_summary.json',manifest.prior_summary_blob);
console.log(JSON.stringify({replay:checkBooks(W,books,totals,summary),controls:exactControls()},null,2));
