'use strict';
function check(t){
 const req=(v,m)=>{if(!v)throw Error(m)}, pop=x=>{let n=0;for(;x;x&=x-1)n++;return n}, sub=(x,y)=>(x&y)===x;
 const ls=t.layers;req(ls.length===2&&ls[0].length===67&&ls[1].length===244,"size");
 let weights=[],cycles=[],cross=0,nested=0;
 for(let u=0;u<2;u++){
  const L=ls[u],low=new Set(),up=new Set();let w=0n,arcs=0,tr=0;
  for(const [p,d,h] of L){req(pop(p)===6&&p>=0&&p<16384&&d>=0&&d<14&&(p&(1<<d))===0,"edge shape");let H=0,n=0;for(let i=0;i<14;i++)if(p&(1<<i))H+=i-n++;H+=d+1-pop(p&((1<<d)-1));req(H===h&&h<=16,"exponent");req(!low.has(p)&&!up.has(p|(1<<d)),"endpoint injection");low.add(p);up.add(p|(1<<d));w+=1n<<BigInt(16-h);}
  const adj=L.map(([p,d])=>L.map(([q],i)=>sub(q,p|(1<<d))?i:-1).filter(i=>i>=0));for(let i=0;i<L.length;i++)for(const j of adj[i]){arcs++;for(const k of adj[j])if(adj[k].includes(i)){tr++;req(i===j&&j===k,"nonconstant cycle")}}
  weights.push(Number(w));cycles.push({arcs,cycles:tr});
 }
 for(const [p,d] of ls[0])for(const [q,e] of ls[1]){const Q=(q<<1)|1, E=e+1;cross++;req((p|(1<<d))!==Q,"low upper equals high lower");if(sub(p,Q)){const z=Q^p;req(pop(z)===1,"nested difference");const A=31-Math.clz32(z);nested++;req(E<A,"high pivot not earlier than extra old pivot")}}
 req(weights[0]+weights[1]===95437,"guard weight");
 // finite classification: at most three sites with holes, remove common g columns; each position has one or two f, may have at most one g; if no holes, all e.
 const allowed=new Set(["eee","eef","efg","fff","ffg"]);let patterns=0,accepted=0,rejected=0,categories={},maxTotal=0;
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++){
   const f=[i,j,k];const G=[[],[],[]];
   const walk=p=>{if(p===3){patterns++;const cnt=G.map(x=>x.length),min=Math.min(...cnt),max=Math.max(...cnt),sum=cnt.reduce((a,b)=>a+b,0);maxTotal=Math.max(maxTotal,sum);
      let parity=false;for(let theta=0;theta<4;theta++)if(cnt.every(c=>((c-theta+4)%4)<=1))parity=true;
      if(!parity){rejected++;return}
      accepted++;let key;if(sum===0)key="equal-empty";else if(min===max){req(min===1&&new Set(f).size===3,"equal positive shape");const targets=G.map(g=>f.indexOf(g[0]));req(new Set(targets).size===3&&targets.every((v,i)=>v!==i),"not 3-cycle");key="equal-positive-cycle"}else{
      req(min===0&&max===1,"mixed heights not 0/1");const highs=[0,1,2].filter(x=>cnt[x]),lows=[0,1,2].filter(x=>!cnt[x]);if(highs.some(x=>lows.some(y=>G[x][0]===f[y])))key="mixed-low-hole";else{req(highs.length===2&&G[highs[0]][0]===f[highs[1]]&&G[highs[1]][0]===f[highs[0]],"not reciprocal");key="mixed-reciprocal"}}
      categories[key]=(categories[key]??0)+1;return}
      const choices=[-1,...[0,1,2].filter(x=>f[x]!==p)];for(const g of choices){const z=f.map((h,x)=>h===p?"f":x===g?"g":"e").sort().join("");if(!allowed.has(z))continue;if(g>=0)G[g].push(p);walk(p+1);if(g>=0)G[g].pop()}}
   walk(0)
 }
 // exact lower bound for infinite product: product a<=24 times (1-2^-24) > 28878807/1e8.
 let num=1n,den=1n;for(let k=1n;k<=24n;k++){num*=(1n<<k)-1n;den*=1n<<k}num*=(1n<<24n)-1n;den*=1n<<24n;req(num*100000000n>den*28878807n,"product lower");
 return {layers:ls.map(x=>x.length),weights_at_2pow16:weights,cycles,cross,nested,patterns,accepted,rejected,categories,maxTotal,product_lower:"28878807/100000000",guard_bound_numerator:String(28878807n*95437n),guard_bound_denominator:String(100000000n*65536n*4n)};
}
const fs=require('node:fs'),crypto=require('node:crypto');const raw=fs.readFileSync(process.argv[2]);if(crypto.createHash('sha256').update(raw).digest('hex')!=='d16da24a2cca4162cc6371b3d47009007a584d21e3bf7f8b7e1f9d9999afee8f')throw Error('source hash');console.log(JSON.stringify(check(JSON.parse(raw)),null,2));
