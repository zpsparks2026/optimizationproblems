/* Independent audit. Download the pinned Wu FlagTable.lean locally; no source table redistributed. */
function audit(source, mutation=0) {
  const assert=(x,m)=>{if(!x)throw Error(m)};
  const masks=source.match(/def outgoing\s*:\s*Array ℕ\s*:=\s*#\[([\s\S]*?)\]/)[1].match(/\d+/g).map(Number);
  if(mutation===1)masks[0]|=512;
  if(mutation===2)masks[0]^=1;
  assert(masks.length===200,"length");
  const widths=[1,2,2,1,1], shifts=[0,1,3,5,6], rad=[1,2,10,50,100], bases=[0,1,4,7,8];
  const local=[[[0],[0,1]],[[0],[0,1],[0,2],[0,3],[0,1,2,3]]];
  const dims=[0,1,1,1,2];
  const decode=p=>rad.map((r,i)=>Math.floor(p/r)%(widths[i]===1?2:5));
  const encode=p=>p.reduce((v,x,i)=>v+rad[i]*x,0);
  const rank=p=>decode(p).reduce((v,x)=>v+dims[x],0);
  const code=(xs,w)=>{let k=local[w-1].findIndex(a=>a.length===xs.length&&a.every(x=>xs.includes(x)));assert(k>=0,"bad actual block subspace");return k};
  const join=(a,b)=>encode(decode(a).map((v,i)=>{let w=widths[i];return code([...new Set(local[w-1][v].flatMap(x=>local[w-1][decode(b)[i]].map(y=>x^y)))],w)}));
  const ext=(p)=>{let a=decode(p),out=[];for(let i=0;i<5;i++){let w=widths[i],v=a[i],sub=local[w-1][v];for(let j=0;j<local[w-1].length;j++){let up=local[w-1][j];if(up.length!==2*sub.length||!sub.every(x=>up.includes(x)))continue;let q=a.slice();q[i]=j;out.push({q:encode(q),i,bit:bases[i]+(v===0?j-1:0)})}}return out};
  let forward=Array.from({length:200},()=>new Map()), reverse=Array.from({length:200},()=>new Map()),edges=0;
  for(let p=0;p<200;p++){let seen=0;for(let e of ext(p))if((masks[p]>>e.bit)&1){seen|=1<<e.bit;assert(rank(p)<=3,"rank");forward[p].set(e.q,e.i);reverse[e.q].set(p,e.i);edges++}assert(seen===masks[p],"invalid mask bit")}
  for(let maps of [forward,reverse])for(let m of maps)assert(m.size<=2&&new Set(m.values()).size<=1,"endpoint branches");
  let arcCount=0,mutual=0,triChecks=0;
  for(let p=0;p<200;p++)if(rank(p)<=2){let ex=ext(p);for(let a of ex)for(let b of ex)if(a.q!==b.q&&forward[a.q].has(join(a.q,b.q))){arcCount++;if(forward[b.q].has(join(a.q,b.q))){mutual++;assert(a.i===b.i,"mutual different blocks")}for(let c of ex)if(c.q!==a.q&&c.q!==b.q){triChecks++;assert(!(forward[b.q].has(join(b.q,c.q))&&forward[c.q].has(join(c.q,a.q))),"triangle")}}}
  assert(edges===114,"edge count");
  const profile=(vs)=>encode(widths.map((w,i)=>{let s=shifts[i],lo=(1<<s)-1;return code([...new Set(vs.filter(v=>(v&lo)===0).map(v=>(v>>s)&((1<<w)-1)))],w)}));
  const extend=(vs,v)=>vs.concat(vs.map(x=>x^v)).sort((a,b)=>a-b);
  const key=vs=>vs.join(",");
  let spaces=[[0]], counts=[], mass=0,cosets=0,selectedCosets=0, rankMass=[],windowTotal=0;
  for(let r=0;r<=3;r++){
    counts.push(spaces.length);let next=new Map(),rm=0,rc=0;
    const surj=[1,7,42,168][r];
    for(let vs of spaces){let p=profile(vs),visited=new Uint8Array(128);for(let v of vs)visited[v]=1;for(let v=1;v<128;v++)if(!visited[v]){for(let x of vs)visited[x^v]=1;let up=extend(vs,v),q=profile(up);assert(rank(q)===r+1&&rank(p)===r,"actual rank");cosets++;windowTotal+=vs.length*surj;if(forward[p].has(q)){selectedCosets++;rm+=vs.length*surj;rc++}if(r<3)next.set(key(up),up)}}
    mass+=rm;rankMass.push({r,mass:rm,selectedCosets:rc});spaces=[...next.values()];
  }
  assert(JSON.stringify(counts)==="[1,127,2667,11811]","subspace enumeration counts");
  assert(mass===90979456,"mass");
  let planes=[];for(let a=0;a<256;a++){let vs=[];for(let x=0;x<8;x++)if((a>>x)&1)vs.push(x);if(vs.length===4&&vs.reduce((x,y)=>x^y,0)===0)planes.push(vs)}
  assert(planes.length===14,"plane count");let planePairs=0,area=0n;
  for(let i=0;i<planes.length;i++){let s=planes[i].reduce((a,b)=>a+b,0)-6;area+=1n<<BigInt(16-s);for(let j=i+1;j<planes.length;j++){planePairs++;assert(planes[i].filter(x=>planes[j].includes(x)).length<=2,"plane distance")}}
  assert(area===72785n,"area");
  let pn=1n,pd=1n;for(let i=1n;i<=32n;i++){pn*=((1n<<i)-1n);pd*=1n<<i}
  pn*=((1n<<32n)-1n);pd*=1n<<32n;
  let bt=1n,choose=1n;for(let i=1n;i<=4n;i++){choose=choose*(132n-i)/i;bt+=choose}
  let tailDen=1n<<131n;let num=pn*area*(tailDen-2n*bt),den=pd*65536n*tailDen;
  assert(num*1000000n>den*320731n,"nonzero rate");
  assert(BigInt(mass)*15n*33554432n===10661655n*16n*(1n<<28n),"eta equality");
  return {counts,edges,arcCount,mutualDirected:mutual,triChecks,cosets,selectedCosets,rankMass,mass,windowTotal,planePairs,planeAreaNumerator:String(area),eta:"10661655/33554432",nonzeroFloor:"320731/1000000",nonzeroStrictMarginFloor1e12:String((num*1000000n-den*320731n)*1000000n/den)};
}
const fs=require('node:fs');const src=fs.readFileSync(process.argv[2],'utf8');const out=audit(src);let controls=[];for(let i=1;i<=2;i++){try{audit(src,i);controls.push({i,rejected:false})}catch(e){controls.push({i,rejected:true,reason:String(e)})}}if(!controls.every(x=>x.rejected))throw Error('control accepted');console.log(JSON.stringify({out,controls},null,2));
