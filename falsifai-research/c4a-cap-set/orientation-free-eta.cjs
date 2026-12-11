// SPDX-License-Identifier: MIT
// Independent one-zero acceptance certificate. Input is not bundled.
function check(tsv,mutate=false){
 const A=(x,m)=>{if(!x)throw Error(m)}, gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b){[a,b]=[b,a%b]}return a},reduce=(a,b)=>{const g=gcd(a,b);return [a/g,b/g]},gt=(a,b)=>{A(a[1]>0n&&b[1]>0n,'positive denominators');return a[0]*b[1]>b[0]*a[1]},pow2=n=>1n<<BigInt(n),pc=n=>{let c=0;while(n){c+=n&1;n>>>=1}return c};
 const info=new Map([[2,[6,22,10199n,32768n]],[3,[7,61,10510455n,33554432n]],[5,[10,586,2822461610100615n,9007199254740992n]],[7,[15,15828,3254911033690990776061278018232125n,10384593717069655257060992658440192n]]]);
 const sums=new Map(),seen=new Map(),upper=new Map();for(const [m,[w]] of info){sums.set(m,0n);seen.set(m,new Set());upper.set(m,new Set());}
 const lines=tsv.trim().split(/\r?\n/);A(lines.shift()==="m\twidth\tmask_hex\ttarget","header");
 let changed=false;
 for(const line of lines){const [ms,ws,hs,ts]=line.split("\t"),m=+ms,w=+ws,h=parseInt(hs,16);let t=+ts;
  A(info.has(m)&&info.get(m)[0]===w&&h>=0&&h<2**w&&pc(h)<=m&&t>=1&&t<=w&&!(h&(1<<(t-1))),"row");
  if(mutate&&!changed&&m===7&&h===0){const other=t===1?2:1;t=other;changed=true;}
  A(!seen.get(m).has(h),"duplicate lower");seen.get(m).add(h);let u=h|(1<<(t-1));A(!upper.get(m).has(u),"duplicate upper");upper.get(m).add(u);
  let rem=m,num=1n,denExp=0,v=0;
  for(let j=1;j<=w;j++){denExp+=rem;if(h&(1<<(j-1))){A(rem>0,"deficit");num*=pow2(rem)-1n;rem--;}else if(j<=t)v++;}
  denExp+=v;
  const E=m*w+w;
  A(denExp<=E,"denominator");sums.set(m,sums.get(m)+num*pow2(E-denExp));
 }
 const e=new Map();for(const [m,[w,c,n,d]] of info){A(seen.get(m).size===c,"row count");const q=reduce(sums.get(m)*(pow2(m+1)-1n),pow2(m*w+w+m+1));A(q[0]*d===n*q[1],"coefficient mismatch "+m);e.set(m,q);}
 const star=e.get(7),target=[313436531305n,10n**12n],short=[];
 for(let s=0;s<=6;s++){let q;if(s===0)q=[1n,1n];else if(s===1)q=[1n,3n];else{const m=s===2?2:s<5?3:5, [a,d]=e.get(m);q=reduce(a*pow2(s+1),d*(pow2(s+1)-1n));}A(gt(q,star),"short rank "+s);short.push({s,num:String(q[0]),den:String(q[1])});}
 const bound=b=>reduce(star[0]*4n**BigInt(b-1)-2n*3n**BigInt(b-1)*star[1],star[1]*4n**BigInt(b-1));
 const q=bound(144);A(gt(q,target),"worst-case orientation floor at b=144");
 let minB=2;while(!gt(bound(minB),target))minB++;
 const slack=reduce(q[0]*target[1]-q[1]*target[0],q[1]*target[1]);
 const controls={insufficientArity:!gt(bound(minB-1),target),raisedFloor:!gt(q,[target[0]+1n,target[1]])};A(Object.values(controls).every(Boolean),"boundary control");
 return {sourceRows:lines.length,coefficients:[...e].map(([m,[n,d]])=>({m,num:String(n),den:String(d)})),shortRanks:short,uniformForAllIntegerAritiesAtLeast:minB,statedArities:[144,182,183,252,641],worstCaseB144:{num:String(q[0]),den:String(q[1]),floor:String(q[0]*target[1]/q[1]),slackNum:String(slack[0]),slackDen:String(slack[1])},controls,scope:"orientation-independent one-zero marginal; exact finite-rank union bound; not all-nonzero probability or native certificate"};
}
const fs=require('fs'),crypto=require('crypto');
const bytes=fs.readFileSync(process.argv[2]);
const hash=crypto.createHash('sha1').update('blob '+bytes.length+'\0').update(bytes).digest('hex');
if(hash!=='a433193c06f45de389e13a50a155a2d18e3e4adc') throw Error('source Git blob mismatch '+hash);
const result=check(bytes.toString('utf8'));try{check(bytes.toString('utf8'),true);result.mutation='ERROR: undetected';}catch(e){result.mutation=String(e);}if(result.mutation==='ERROR: undetected')throw Error('mutation not rejected');
console.log(JSON.stringify(result,null,2));
