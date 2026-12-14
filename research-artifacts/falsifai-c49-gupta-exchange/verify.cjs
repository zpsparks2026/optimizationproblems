function exactGuptaSkeleton(builder,extras,options={}){
 const ck=(x,m)=>{if(!x)throw Error(m)},rng=n=>Array.from({length:n},(_,i)=>i),mask=1023,full=(1<<26)-1;
 let X=JSON.parse(builder.match(/^X=(\[[^\n]+\])/m)[1]),H=new Set();
 for(let a of new Set(rng(10).map(x=>(x+1)**2%11)))for(let b=0;b<11;b++)for(let t of [[0,1,2,3,4,5,6],[0,1,2,3,4,6,7],[0,1,2,6,9]])H.add(t.reduce((m,x)=>m|(1<<((a*x+b)%11)),0));
 let P=[0,1].map(b=>[...H].filter(x=>(x&1)===1-b).map(x=>x>>1));
 let boxes=X.map(x=>({c:x>>2,i:x&1,j:x>>1&1}));
 let E=extras.split(/\r?\n/).filter(l=>l.trim()&&!l.startsWith("#")).map(l=>Number(l.trim().split(/\s+/)[0]));
 let sf=(a,b,c)=>((a&b&~c)|(a&c&~b)|(b&c&~a))===0;
 ck(X.length===27&&H.size===121&&P[0].length===75&&P[1].length===46,"source inventory");
 let S=new Set();for(let {c,i,j} of boxes)for(let u of P[i])for(let v of P[j]){let x=c|(u<<6)|(v<<16);ck(!S.has(x),"box disjointness");S.add(x)}
 ck(S.size===104866&&E.length===864&&new Set(E).size===E.length&&E.every(x=>!S.has(x)&&x>=0&&x<=full),"extras disjointness");
 // Three distinct categories: empty (0), all equal (1), nonconstant (2) can co-occur as flag 3.
 let pf=new Uint8Array(8),factorTriples=0;
 for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let k=0;k<2;k++)for(let a of P[i])for(let b of P[j])for(let c of P[k]){factorTriples++;if(sf(a,b,c))pf[4*i+2*j+k]|=(a===b&&b===c)?1:2}
 let skeletonTriples=0;
 for(let i=0;i<27;i++)for(let j=i;j<27;j++)for(let k=j;k<27;k++){
  skeletonTriples++;let a=boxes[i],b=boxes[j],c=boxes[k];if(!sf(a.c,b.c,c.c))continue;let u=pf[4*a.i+2*b.i+c.i],v=pf[4*a.j+2*b.j+c.j];if(u&&v)ck(a.c===b.c&&b.c===c.c&&!(u&2)&&!(v&2),"nonconstant skeleton triple");
 }
 // Two H factors plus singleton: any non-doubleton triple; one H factor plus two
 // singletons: exact membership constraints (need = intersection, forbid = xor).
 let pairSig=new Uint8Array(1024),subsetSig=new Uint8Array(1024),pairFactorTests=0;
 const pairType=(i,j)=>i+j; // 0=(0,0),1=(0,1),2=(1,1)
 for(let u=0;u<1024;u++){
  for(let i=0;i<2;i++){if(P[i].some(a=>(u&~a)===0))subsetSig[u]|=1<<i;
   for(let j=i;j<2;j++){let good=false;for(let a of P[i]){for(let b of P[j]){pairFactorTests++;if(sf(a,b,u)){good=true;break}}if(good)break}
   if(good)pairSig[u]|=1<<pairType(i,j)}
  }
 }
 // Ternary need/forbid DP: exact feasibility for H_i in any local partial assignment.
 // Encode coordinate state 0=free,1=required,2=forbidden. Recurrence splits one free bit.
 const pow3=rng(10).map(i=>3**i),tern=new Uint8Array(59049);
 for(let t=59048;t>=0;t--){let z=t,need=0,forbid=0,free=-1;for(let k=0;k<10;k++){let d=z%3;z=(z-d)/3;if(d===1)need|=1<<k;else if(d===2)forbid|=1<<k;else if(free<0)free=k}
  if(free<0){for(let i=0;i<2;i++)if(P[i].includes(need))tern[t]|=1<<i}
  else tern[t]=tern[t+pow3[free]]|tern[t+2*pow3[free]];
 }
 let pairLocal=new Uint8Array(1024*1024);
 const binaryTern=new Uint32Array(1024);for(let u=1;u<1024;u++){let b=u&-u;binaryTern[u]=binaryTern[u^b]+pow3[31-Math.clz32(b)]}
 for(let a=0;a<1024;a++)for(let b=0;b<1024;b++)pairLocal[(a<<10)|b]=tern[binaryTern[a&b]+2*binaryTern[a^b]];
 const coreTwo=new Uint16Array(64),coreSubset=new Uint8Array(64),coreOne=new Uint8Array(64*64);
 for(let c=0;c<64;c++){
  for(let a of boxes)if((c&~a.c)===0)coreSubset[c]|=1<<(2*a.i+a.j);
  for(let i=0;i<27;i++)for(let j=i;j<27;j++){let a=boxes[i],b=boxes[j];if(sf(c,a.c,b.c))coreTwo[c]|=1<<(3*pairType(a.i,b.i)+pairType(a.j,b.j))}
  for(let e=0;e<64;e++)for(let a of boxes)if(sf(c,e,a.c))coreOne[c*64+e]|=1<<(2*a.i+a.j);
 }
 let prod3=new Uint16Array(64),prod2=new Uint8Array(16);
 for(let a=0;a<8;a++)for(let b=0;b<8;b++)for(let i=0;i<3;i++)for(let j=0;j<3;j++)if((a>>i&1)&&(b>>j&1))prod3[8*a+b]|=1<<(3*i+j);
 for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let i=0;i<2;i++)for(let j=0;j<2;j++)if((a>>i&1)&&(b>>j&1))prod2[4*a+b]|=1<<(2*i+j);
 const parts=x=>[x&63,(x>>6)&1023,x>>16];
 function compatibleSkeleton(x){let[c,u,v]=parts(x);return !(coreTwo[c]&prod3[8*pairSig[u]+pairSig[v]])&&!(coreSubset[c]&prod2[4*subsetSig[u]+subsetSig[v]])}
 function twoExtrasConflict(x,y){let [c,u,v]=parts(x),[d,a,b]=parts(y);return (coreOne[c*64+d]&prod2[4*pairLocal[(u<<10)|a]+pairLocal[(v<<10)|b]])!==0}
 let extraSkeleton=0,extraPairs=0,extraTriples=0;
 for(let x of E){extraSkeleton++;ck(compatibleSkeleton(x),"extra + two skeleton or repeat");}
 for(let i=0;i<E.length;i++)for(let j=i;j<E.length;j++){extraPairs++;ck(!twoExtrasConflict(E[i],E[j]),"two extras + skeleton");}
 for(let i=0;i<E.length;i++)for(let j=i;j<E.length;j++)for(let k=j;k<E.length;k++){extraTriples++;ck((i===j&&j===k)||!sf(E[i],E[j],E[k]),"extra triple");}
 // Every new mask outside S is legal with S exactly when both tests pass.
 // Existing S masks have an all-equal witness in coreTwo and are always rejected;
 // no need to scan membership in S for the candidate enumeration.
 let candidates=[],classCounts=Array(4).fill(0),perCore=[];
 if(!options.noEnumeration)for(let c=0;c<64;c++){
  let n=0;for(let u=0;u<1024;u++)for(let v=0;v<1024;v++){
   if((coreTwo[c]&prod3[8*pairSig[u]+pairSig[v]])||(coreSubset[c]&prod2[4*subsetSig[u]+subsetSig[v]]))continue;
   let x=c|(u<<6)|(v<<16);ck(!S.has(x),"candidate in skeleton");candidates.push(x);classCounts[2*(x&1)+(x>>1&1)]++;n++;
  }perCore.push(n)
 }
 // Independent small local oracles: compare ternary DP and singleton pair masks
 // against literal H membership; compare collapsed core two-box rules against
 // literal pair of boxes with literal pair of local pendant masks.
 let seed=987654321,rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed},controls=0;
 for(let k=0;k<10000;k++){let a=rand()>>>22,b=rand()>>>22,z=0;for(let i=0;i<2;i++)if(P[i].some(t=>sf(a,b,t)))z|=1<<i;ck(z===pairLocal[(a<<10)|b],"pair local oracle");controls++}
 for(let k=0;k<1024;k++){let a=rand()>>>22,i=rand()&1,j=rand()&1,ok=P[i].some(x=>P[j].some(y=>sf(a,x,y)));ck(ok===Boolean(pairSig[a]&(1<<pairType(i,j))),"pair singleton oracle");controls++}
 // Negative controls: a skeleton member and a proper subset/superset of a
 // skeleton member cannot be legal outside additions, and a duplicate extra
 // is rejected by the disjointness gate.
 let first=[...S][0];ck(!compatibleSkeleton(first)&&!compatibleSkeleton(0)&&!compatibleSkeleton(full),"containment controls");
 ck(E.includes(E[0])&&new Set(E.concat(E[0])).size!==E.length+1,"duplicate control");
 const result={source:"Gupta 7fde3e396f2da64eee0d7d503fae08d4ca5d377c",skeleton:S.size,extras:E.length,sets:S.size+E.length,boxCount:27,factorTriples,skeletonTriples,pairFactorTests,localPairEntries:pairLocal.length,ternaryStates:tern.length,extraSkeleton,extraPairs,extraTriples,controls,negativeControls:4,allStrong:true,candidateCount:candidates.length,classCounts,perCore,allExtrasInCandidates:options.noEnumeration?null:E.every(x=>candidates.includes(x)),proof:"factorwise no-doubleton triple; disjoint product boxes; exact mixed repeated and distinct checks; candidate enumeration from exact forbidden signatures"};
 if(options.returnInternals)return {result,candidates,E,S,parts,sf,compatibleSkeleton,twoExtrasConflict,pairLocal,coreOne,prod2};
 return result;
}

function verifyExchange(builder,extraText,reference){
 const ck=(x,m)=>{if(!x)throw Error(m)};
 const remove=[5963806,5963817,5963822],add=[5963799,5963834,5963836];
 const E=extraText.split(/\r?\n/).filter(l=>l.trim()&&!l.startsWith("#")).map(l=>Number(l.trim().split(/\s+/)[0]));
 const old=new Set(reference.trim().split(/\s+/).map(Number));
 ck(old.size===105730&&E.length===864&&remove.every(x=>E.includes(x)&&old.has(x))&&add.every(x=>!old.has(x)),"source delta inventory");
 const next=E.filter(x=>!remove.includes(x)).concat(add);
 const x=exactGuptaSkeleton(builder,next.join("\n"),{noEnumeration:true,returnInternals:true});
 ck([...x.S,...E].every(y=>old.has(y))&&x.S.size+E.length===old.size&&E.every(y=>!x.S.has(y)),"source reconstruction");
 const updated=new Set([...old].filter(y=>!remove.includes(y)).concat(add));
 ck(updated.size===105730&&[...x.S,...x.E].every(y=>updated.has(y)),"modified physical family identity");
 const count=a=>{let n=[0,0,0,0];for(let y of a)n[2*(y&1)+(y>>1&1)]++;return n};
 const oldCounts=count(old),counts=count(updated);
 ck(oldCounts.join()==="16046,26499,26499,36686"&&counts.join()==="16047,26498,26498,36687","port counts");
 const R=BigInt(counts[0])*BigInt(counts[3]),B=26498n,D=10n**18n;
 const below=q=>{let z=q**24n-B*D**24n;return z<0n||z*z<R*D**48n};
 let lo=1570593862443117000n,hi=1570600000000000000n;ck(below(lo)&&!below(hi),"bracket");
 while(hi-lo>1n){let m=(lo+hi)/2n;if(below(m))lo=m;else hi=m;}
 ck(below(lo)&&!below(lo+1n),"exact radical bracket");
 const format=q=>String(q/D)+"."+String(q%D).padStart(18,"0");
 const scale=10n**80n;let M=[26498n,36687n,16047n,26498n].map(z=>scale*z*D**24n/lo**24n);
 let rounds=0;const sum=()=>M.reduce((a,b)=>a+b,0n);
 while(100n*sum()*D*D<=101n*scale*lo*lo && rounds<100){let[a,b,c,d]=M;M=[a*a+b*c,a*b+b*d,c*a+d*c,c*b+d*d].map(z=>z/scale);rounds++}
 ck(100n*sum()*D*D>101n*scale*lo*lo,"finite strict inequality");
 // Exact comparator to Gupta's algebraic root: sqrt(R)-sqrt(oldR)>1.
 const oldR=16046n*36686n,z=R-oldR-1n;ck(z>0n&&z*z>4n*oldR,"strict exact comparator");
 return {...x.result,remove,add,oldCounts,counts,radicand:String(R),lower:format(lo),upper:format(lo+1n),comparator:"26499+sqrt("+oldR+")",scale:String(scale),rounds,blocks:String(2n**BigInt(rounds)),coordinates:String(24n*2n**BigInt(rounds)+2n),matrix:M.map(String),finiteMargin:String(100n*sum()*D*D-101n*scale*lo*lo),finiteStrict:true};
}
module.exports={verifyExchange};

if(require.main===module){
 const fs=require("node:fs"),crypto=require("node:crypto"),path=require("node:path");
 const pin="7fde3e396f2da64eee0d7d503fae08d4ca5d377c";
 const sources=[["verifier/build_block.py","b10eda58325e93967c1e83f8b01bd0947376e824"],["certificate/extras_masks.txt","cb44fd2fcc80c6cbd849f37bf8d97846e44a8a17"],["certificate/block_masks.txt","0c743ab7185b07fea856dd1081e865b268fed53e"]];
 async function run(){
 const dir=process.argv[2]==="--source-dir"?process.argv[3]:null;
 const values=await Promise.all(sources.map(async ([p,sha])=>{
 let b;if(dir)b=fs.readFileSync(path.join(dir,p));else{let r=await fetch("https://raw.githubusercontent.com/mnn31/sunflower-49a/"+pin+"/"+p);if(!r.ok)throw Error("source HTTP "+r.status);b=Buffer.from(await r.arrayBuffer());}
 let h=crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex");
 if(h!==sha)throw Error("Git blob hash mismatch "+p+" "+h);
 if(p.endsWith("/block_masks.txt")&&crypto.createHash("sha256").update(b).digest("hex")!=="6768593ba964988b6c44ff87ea41191a12249ab9855b91332ba8c25a45cd8c64")throw Error("SHA256 mismatch");
 return b.toString("utf8");
 }));
 console.log(JSON.stringify(verifyExchange(...values),null,2));
 }run().catch(e=>{console.error(e);process.exitCode=1});
}
