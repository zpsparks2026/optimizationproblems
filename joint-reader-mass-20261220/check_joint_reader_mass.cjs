const fs=require('node:fs'), crypto=require('node:crypto');
function audit(stars) {
 const req=(x,m)=>{if(!x)throw Error(m)};
 const bit=(s,i)=>(s>>i)&1;
 const pc=x=>{let n=0;while(x){n+=x&1;x>>=1}return n};
 // w*D, same common D=32*16^9*2^9, integer exactly.
 function mass(s,d) {
  req(d>=0&&d<9&&!bit(s,d)&&pc(s)<=4,"invalid edge");
  let r=0,N=31n;
  for(let i=0;i<9;i++) {N*=BigInt(bit(s,i)?16-2**r:2**r);r+=bit(s,i)}
  return N*2n**BigInt(9-(d+1-pc(s&((1<<d)-1))));
 }
 function star(side,mask,arms) {
  req(side===0||side===1,"side");
  const all=Array.from({length:9},(_,i)=>i).filter(i=>bit(mask,i)===side);
  if(side===1)all.reverse();
  const i=all.indexOf(arms[0]);
  req(i>=0&&arms.every((d,j)=>d===all[i+j]),"nonconsecutive or wrong arm order");
  const ms=arms.map(d=>mass(mask-side*(1<<d),d));
  req(ms.every((m,j)=>m===ms[ms.length-1]*2n**BigInt(ms.length-1-j)),"arm mass ratio");
  let labels=0; let sum=0n;
  for(let v=1;v<2**arms.length;v++){
   let j=0;while(!bit(v,j))j++;
   const mult=2n**BigInt(arms.length-1-j);
   req(ms[j]%mult===0n&&ms[j]/mult===ms.at(-1),"label mass");
   labels++;sum+=ms[j]/mult;
  }
  req(sum===ms.reduce((a,b)=>a+b,0n),"total label mass");
  return {edges:arms.length,labels,minimum:ms.at(-1)};
 }
 let counts=[{stars:0,edges:0,labels:0},{stars:0,edges:0,labels:0}], ranks={},min=null;
 for(const [side,mask,arms] of stars) {
  const v=star(side,mask,arms);const q=counts[side];q.stars++;q.edges+=v.edges;q.labels+=v.labels;
  const k=side===0?pc(mask):pc(mask)-1;
  ranks[k]=(ranks[k]||0)+arms.length;
  if(min===null||v.minimum<min)min=v.minimum;
 }
 req(counts.reduce((a,b)=>a+b.stars,0)===187,"star count");
 req(counts.reduce((a,b)=>a+b.edges,0)===400,"edge count");
 const controls=[];
 for(const [name,args] of [
  ["skip nonpivot in lower arm sequence",[0,0,[0,2]]],
  ["reverse upper order",[1,7,[0,1]]],
  ["skip upper pivot",[1,7,[2,0]]]
 ]){let rejected=false;try{star(...args)}catch(e){rejected=true}req(rejected,"control "+name);controls.push(name)}
 return {counts,window_old_ranks:ranks,minimum_scaled_mass:String(min),denominator:String(32n*16n**9n*2n**9n),controls};
}
const raw=fs.readFileSync(process.argv[2]); if(crypto.createHash('sha256').update(raw).digest('hex')!=='d16da24a2cca4162cc6371b3d47009007a584d21e3bf7f8b7e1f9d9999afee8f')throw Error('input hash'); console.log(JSON.stringify(audit(JSON.parse(raw).stars),null,2));
