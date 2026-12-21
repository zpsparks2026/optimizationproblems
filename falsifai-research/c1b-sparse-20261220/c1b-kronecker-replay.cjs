'use strict';
// Input: original pinned uncompressed witness bytes. Executed replayRaw in V8 on connector-retrieved bytes using the SHA256 routine of the pinned published verifier.
function replayRaw(raw,sha256){
 const n=219136,D=2n**53n;
 function check(b,m){if(!b)throw Error(m)}
 function read(raw){check(raw.length===8*n,"raw length");const v=new DataView(raw.buffer,raw.byteOffset,raw.byteLength),q=[];let sum=0n;for(let i=0;i<n;i++){let x=v.getBigInt64(8*i,true);check(x>=0n&&x<=D,"height range");q.push(x);sum+=x}check(2n*sum===BigInt(n)*D,"mass");return q}
 function profile(q,d){const n=q.length,A=[],B=[];let mass=0n;for(let i=0;i<n;i++){check(q[i]>=0n&&q[i]<=d,"range");mass+=q[i];A[n-1-i]=q[i].toString(16).padStart(32,"0");B[i]=(d-q[i]).toString(16).padStart(32,"0")}
 const ceiling=mass*d;check(ceiling<2n**128n,"carry-free condition");const X=BigInt("0x"+A.join("")),Y=BigInt("0x"+B.join("")),z=(X*Y).toString(16).padStart(32*(2*n-1),"0");
 check(z.length===32*(2*n-1),"packed length");let max=-1n,runner=-1n,peak=0,ties=0,total=0n,T=[];for(let j=0;j<2*n-1;j++){const t=BigInt("0x"+z.slice(z.length-32*(j+1),z.length-32*j));check(t<=ceiling,"coefficient ceiling");T.push(t);total+=t;if(t>max){runner=max;max=t;peak=j-n+1;ties=1}else if(t===max){ties++;runner=max}else if(t>runner)runner=t}check(total===mass*(BigInt(n)*d-mass),"mass product");return{T,max,runner,peak,ties,total,ceiling,mass}}
 function direct(q,d,k){let x=0n;for(let i=Math.max(0,k);i<Math.min(q.length,q.length+k);i++)x+=q[i]*(d-q[i-k]);return x}
 const srcHash=sha256(raw);check(srcHash==="fbdabc2de36de44a896987e2be948242271499f9be8ee92aef5c40afc6c0a615","source raw digest");
 const q=read(raw);check(q[215976]===0n&&q[48299]===6153189175375067n,"prepatch");
 const old=profile(q,D);check(old.max===3385499465470244961797830882387828228n&&old.peak===-47600&&old.ties===1&&direct(q,D,old.peak)===old.max,"old profile");
 const patched=raw.slice(),v=new DataView(patched.buffer,patched.byteOffset,patched.byteLength);v.setBigInt64(8*215976,189n,true);v.setBigInt64(8*48299,6153189175374878n,true);
 const candHash=sha256(patched);check(candHash==="bf7f65d8e1fcea4ea84cd24361ff3a044d592406c8f5c3d003da647bd2265459","candidate digest");
 const candidate=read(patched),result=profile(candidate,D);check(result.max===3385499465470244958419211169194852949n&&result.peak===-47600&&result.ties===1&&direct(candidate,D,result.peak)===result.max,"candidate profile");
 const den=BigInt(n)*D*D/2n,compNum=846374866367561240449457720596957057n,compDen=2222303055452906225011052428906201088n;
 check(old.max*compDen===compNum*den,"exact original competitor fraction");
 check(result.max*compDen<compNum*den,"strict comparator");
 check(result.max*10n**19n<3808548362883250923n*den,"strict endpoint");
 const controls=[];function reject(name,fn){try{fn()}catch(e){controls.push({name,error:String(e)});return}throw Error("negative control accepted "+name)}
 const wrong=patched.slice(),wv=new DataView(wrong.buffer);wv.setBigInt64(8*215976,190n,true);reject("one-unit mass error",()=>read(wrong));wv.setBigInt64(8*215976,-1n,true);reject("negative height",()=>read(wrong));reject("overclaim by one exact numerator unit",()=>check(result.max<=result.max-1n,"overclaim"));reject("wrong peak",()=>check(direct(candidate,D,result.peak+1)===result.max,"wrong peak"));
 let toys=0;for(const [arr,d] of [[[0n,2n,4n,2n],4n],[[10n,0n,0n,10n],10n],[[1n,1n,3n,3n],4n],[[2n,2n],4n]]){let t=profile(arr,d);for(let k=1-arr.length;k<arr.length;k++)check(t.T[k+arr.length-1]===direct(arr,d,k),"toy direct profile");toys++}
 const summary=p=>({max:String(p.max),runner:String(p.runner),gap:String(p.max-p.runner),peak:p.peak,ties:p.ties,total:String(p.total),mass:String(p.mass),ceiling:String(p.ceiling),knots:p.T.length});
 return{sourceRawSha256:srcHash,candidateRawSha256:candHash,algorithm:"carry-free base 2^128 packed integer multiplication, no modular transform or CRT",old:summary(old),candidate:summary(result),denominator:String(den),exactGainNumerator:String(old.max-result.max),strictCompetitor:true,strictEndpoint:true,negativeControls:controls,toyProfiles:toys,scope:"Model-executed independent correlation implementation, shares pinned source decoder/hash routine. Not native falsIF.ai, Lean, or independent human review."};
}
// Optional Node adapter (not executed in this invocation): node c1b-kronecker-replay.cjs witness.xz
if(typeof require!=='undefined' && require.main===module){const fs=require('node:fs'),cp=require('node:child_process'),crypto=require('node:crypto');const compressed=fs.readFileSync(process.argv[2]);const sha=x=>crypto.createHash('sha256').update(x).digest('hex');if(sha(compressed)!=='0bb323bf33e7def6eb487d5ebcebcf29e1e72c3d133b58b691600746783ce2f5')throw Error('compressed digest');const raw=cp.execFileSync('xz',['-dc',process.argv[2]],{maxBuffer:8*219136+4096});console.log(JSON.stringify(replayRaw(raw,sha),null,2));}
