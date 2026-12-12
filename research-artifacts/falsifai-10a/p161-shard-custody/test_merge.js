const {sha256,merge}=require('./shard_merge.js');
const ck=(x,s)=>{if(!x)throw Error(s);};
const Q=1n<<62n,H=1n<<44n,OUT=1n<<18n;
const rnd=(a,d)=>{let q=a/d,r=a%d;if(2n*(r<0n?-r:r)>=d)q+=a<0n?-1n:1n;return q;};
const str=JSON.stringify,prod=sha256("synthetic producer only");
let seed=17; const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed;};
let cases=0,entries=0,shardInvariance=0;
function make(n,m,cut){
 const A=Array.from({length:m+1},(_,i)=>Array.from({length:n+1},(_,j)=>i===0&&j%2===0?0n:BigInt(Number(rand()%33)-16)*Q/1024n));
 const C=Array.from({length:m+1},(_,i)=>Array.from({length:n+1},(_,j)=>i===0?(j===0?Q:0n):BigInt(Number(rand()%33)-16)*Q/1024n));
 const lin=Array.from({length:n+1},(_,j)=>j%2?BigInt(Number(rand()%33)-16)*Q/1024n:0n);
 const ptext=str({A:A.map(r=>r.map(String)),C:C.map(r=>r.map(String)),lin:lin.map(String)}),ph=sha256(ptext);
 let pairs=[];for(let i=0;i<=m;i++)for(let k=i;k<=m;k++)pairs.push([i,k,Array.from({length:n+1},()=>BigInt(Number(rand()%33)-16)*Q/1024n)]);
 const coords=[];for(let j=0;j<=n;j++)for(let d=1-(j&1);d<=n-j;d+=2)coords.push([j,d]);
 function build(bounds){
  let shards=[],ss=[];for(let t=0;t<bounds.length-1;t++){let lo=bounds[t],hi=bounds[t+1],acc=coords.map(([j,d])=>pairs.slice(lo,hi).reduce((s,[i,k,V])=>s+BigInt(i===k?1:2)*rnd(rnd(A[i][j]*A[k][j],Q)*V[d],H),0n).toString());
   const pairHash=sha256(str(pairs.slice(lo,hi).map(([i,k,V])=>[i,k,V.map(String)])));
   const x=str({schema:"kgagg-q80-v1",lo,hi,profile_sha256:ph,producer_sha256:prod,pair_input_sha256:pairHash,acc});
   ss.push(x);shards.push({lo,hi,sha256:sha256(x),pair_input_sha256:pairHash});}
  const plan=str({schema:"kgagg-shards-v1",n,m,profile_sha256:ph,producer_sha256:prod,shards});return {plan,ptext,ss,hash:sha256(plan)};
 }
 const a=build([0,pairs.length]),b=build([...new Set([0,Math.min(cut,pairs.length),pairs.length])]);
 const aa=merge(a.plan,a.hash,a.ptext,a.ss),bb=merge(b.plan,b.hash,b.ptext,b.ss);ck(str(aa.rows)===str(bb.rows),"partition");
 const expected=coords.map(([j,d])=>{
   let sum=0n;for(const [i,k,V] of pairs)sum+=BigInt(i===k?1:2)*rnd(rnd(A[i][j]*A[k][j],Q)*V[d],H);
   let z=rnd(sum,OUT);if(j===0){let t=0n;for(let i=0;i<=m;i++)t+=A[i][0]*C[i][0]**3n*C[i][d];z+=rnd(4n*(-2n*t*lin[d]+lin[d]**2n*Q**4n),Q**5n);}return [j,d,z.toString()];
 });
 ck(str(expected)===str(aa.rows),"reference");
 cases++;entries+=coords.length;shardInvariance++;
 return b;
}
ck(sha256("")==="e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855","sha empty");ck(sha256("abc")==="ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad","sha abc");ck(sha256("a".repeat(1000000))==="cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0","sha million");
for(let n of [1,3,5,9,15,31])for(let m of [0,1,3,7,11])for(let t=0;t<2;t++)make(n,m,1+rand()%10);
const b=make(7,4,3);let rejected=[];function red(name,fn){try{fn();throw Error("ACCEPTED "+name);}catch(e){if(String(e).includes("ACCEPTED"))throw e;rejected.push([name,String(e)]);}}
const mp=JSON.parse(b.plan);function changedPlan(f,ss=b.ss,ptext=b.ptext){let x=JSON.parse(b.plan);f(x);let s=str(x);return merge(s,sha256(s),ptext,ss);}
function changedShard(f){let x=JSON.parse(b.ss[0]);f(x);let s=str(x),ss=[s,...b.ss.slice(1)];return changedPlan(p=>p.shards[0].sha256=sha256(s),ss);}
red("untrusted plan",()=>merge(b.plan,"0".repeat(64),b.ptext,b.ss));
red("profile corruption",()=>merge(b.plan,b.hash,b.ptext+" ",b.ss));
red("shard corruption",()=>merge(b.plan,b.hash,b.ptext,[b.ss[0]+" ",...b.ss.slice(1)]));
red("reversed",()=>merge(b.plan,b.hash,b.ptext,b.ss.slice().reverse()));
red("missing",()=>merge(b.plan,b.hash,b.ptext,b.ss.slice(1)));
red("gap",()=>changedPlan(p=>p.shards[1].lo++));
red("overlap",()=>changedPlan(p=>p.shards[1].lo--));
red("truncated manifest",()=>changedPlan(p=>p.shards.pop(),b.ss.slice(0,-1)));
red("wrong producer",()=>changedShard(x=>x.producer_sha256="0".repeat(64)));
red("wrong pair input",()=>changedShard(x=>x.pair_input_sha256="0".repeat(64)));
red("wrong profile",()=>changedShard(x=>x.profile_sha256="0".repeat(64)));
red("wrong ordinal",()=>changedShard(x=>x.lo++));
red("short cells",()=>changedShard(x=>x.acc.pop()));
red("width",()=>changedShard(x=>x.acc[0]=(1n<<120n).toString()));
red("negative zero",()=>changedShard(x=>x.acc[0]="-0"));
red("number not string",()=>changedShard(x=>x.acc[0]=1));
red("extra schema key",()=>changedShard(x=>x.extra=1));
red("duplicate plan key",()=>{let s=b.plan.replace('"n":7','"n":7,"n":7');merge(s,sha256(s),b.ptext,b.ss);});
red("bad zero mode under rehashed profile",()=>{let v=JSON.parse(b.ptext);v.C[0][0]="0";let s=str(v);changedPlan(p=>p.profile_sha256=sha256(s),b.ss,s);});
red("bad parity under rehashed profile",()=>{let v=JSON.parse(b.ptext);v.A[0][0]="1";let s=str(v);changedPlan(p=>p.profile_sha256=sha256(s),b.ss,s);});
console.log(JSON.stringify({cases,entries,shardInvariance,rejected},null,2));
