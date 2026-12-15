"use strict";
const fs=require("fs"),crypto=require("crypto");
function run(source){
const masks=source.match(/def outgoing\s*:\s*Array ℕ\s*:=\s*#\[(.*?)\]/s)[1].match(/\d+/g).map(Number);
if(masks.length!==200||masks.some(x=>x>=512))throw Error("source shape");
const widths=[1,2,2,1,1],mult=[1,2,10,50,100],bases=[0,1,4,7,8];
const parity=x=>{let p=0;while(x){p^=1;x&=x-1;}return p;};
const ids=(bits,w)=>w===1?(bits===1?0:1):({1:0,3:1,5:2,9:3,15:4})[bits];
const members=k=>Array.from({length:16},(_,i)=>i).filter(i=>k&(1<<i));
const memo=new Map();
function transitions(k,w){
 const key=k*3+w;if(memo.has(key))return memo.get(key);
 const arr=members(k),out=new Map();
 for(let a=0;a<16;a++)for(let b=0;b<(w===1?1:16);b++){
  let low=0,up=0,next=0;
  for(const v of arr){const y=parity(v&a)+(w===2?2*parity(v&b):0);up|=1<<y;if(v<8)low|=1<<y;if(y===0)next|=1<<v;}
  const l=ids(low,w),u=ids(up,w);if(l===undefined||u===undefined)throw Error("invalid image");
  const tag=(next*5+l)*5+u;out.set(tag,(out.get(tag)||0)+1);
 }
 const ans=[...out].map(([tag,count])=>[Math.floor(tag/25),Math.floor(tag/5)%5,tag%5,count]);memo.set(key,ans);return ans;
}
let dp=new Map([[65535*40000,1]]),stats=[];
for(let i=0;i<5;i++){
 const next=new Map();
 for(const [key,count] of dp){
  const k=Math.floor(key/40000),l=Math.floor(key/200)%200,u=key%200;
  for(const [nk,dl,du,m] of transitions(k,widths[i])){
   const tag=nk*40000+(l+mult[i]*dl)*200+u+mult[i]*du;
   next.set(tag,(next.get(tag)||0)+count*m);
  }
 }
 dp=next;stats.push({block:i,states:dp.size,mass:[...dp.values()].reduce((a,b)=>a+b,0)});
}
let pair=new Map();for(const [key,count] of dp){let tag=key%40000;pair.set(tag,(pair.get(tag)||0)+count);}
let total=0,selected=0,removed=0;
for(let l=0;l<200;l++)for(let d=0;d<9;d++)if(masks[l]&(1<<d)){
 let j=d===0?0:d<4?1:d<7?2:d-4,old=Math.floor(l/mult[j])%(widths[j]===1?2:5),n=old===0?d-bases[j]+1:4;
 let u=l+(n-old)*mult[j],count=pair.get(l*200+u)||0;
 if(!count)throw Error("zero selected mass");
 if(!selected)removed=count;total+=count;selected++;
}
if(stats.some((x,i)=>x.mass!==2**(4*widths.slice(0,i+1).reduce((a,b)=>a+b,0))))throw Error("mass conservation");
if(total!==90979456||selected!==114||removed<=0)throw Error("source mismatch");
const pow=n=>1n<<BigInt(n);
let shift=0n,planes=0;
for(let a=0;a<8;a++)for(let b=a+1;b<8;b++)for(let c=b+1;c<8;c++)for(let d=c+1;d<8;d++)if((a^b^c^d)===0){planes++;shift+=pow(16-(a+b+c+d-6));}
if(planes!==14||shift!==72785n)throw Error("plane density");
let pn=1n,pd=1n;for(let j=1;j<=32;j++){pn*=pow(j)-1n;pd*=pow(j);}
pn*=pow(32)-1n;pd*=pow(32);
let choose=1n,tail=1n;
for(let j=1;j<=4;j++){choose=choose*BigInt(132-j)/BigInt(j);tail+=choose;}
const num=shift*pn*(pow(131)-2n*tail),den=pow(16)*pd*pow(131);
const bnum=320731n,bden=1000000n,slack=num*bden-den*bnum,sden=den*bden;
if(slack*1000000000000n<=224073n*sden)throw Error("nozero lower margin");
if(slack*pow(135)<=sden)throw Error("finite cutoff");
if(BigInt(total)*15n*33554432n!==10661655n*16n*pow(28))throw Error("eta");
if(10661655n*16n<=33554432n)throw Error("onezero cutoff");
return {stats,kernelTransitionCache:memo.size,profilePairs:pair.size,selected,total,removedFirstEdge:total-removed,planes,shift:"72785/65536",eta:"10661655/33554432",strictNozeroSlackLower:"224073/1000000000000",nozeroFiniteCutoffBound:"2^-135",onezeroSlackCoefficient:"8564503/33554432",status:"finite window count and probability constants, not universal node recovery or capacity certification"};
}
const raw=fs.readFileSync(process.argv[2]);
const git=crypto.createHash("sha1").update(`blob ${raw.length}\0`).update(raw).digest("hex");
if(git!=="57f231d7846da6195f0bce23b5779efb80757313")throw Error("source blob mismatch");
console.log(JSON.stringify(run(raw.toString("utf8")),null,2));
