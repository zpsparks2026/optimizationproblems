function scan(){
const R=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let a of [-1,1])for(let b of [-1,1]){let v=Array(5).fill(0);v[i]=a;v[j]=b;R.push(v)}
const bit=i=>1n<<BigInt(i),bits=R.map((_,i)=>bit(i)),dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),mask=vs=>vs.reduce((m,v)=>m|bits[R.findIndex(r=>r.every((x,i)=>x===v[i]))],0n),pc=m=>{let n=0;while(m){m&=m-1n;n++}return n};
const T=[],K=[],S=[];for(let a=0;a<32;a++)for(let I=1;I<32;I++){let n=pc(BigInt(I));if(n!==3&&n!==4)continue;if(a&~I)continue;let v=Array.from({length:5},(_,i)=>(I>>i&1)?(a>>i&1?1:-1):0);let m=0n;R.forEach((r,i)=>{if(dot(r,v)===2)m|=bits[i]});(n===3?T:K).push({v,m})}
for(let i=0;i<5;i++)for(let a of [-1,1])S.push([0,1,2,3,4].filter(j=>j!==i).map(j=>R.reduce((m,r,k)=>r[i]===a&&r[j]!==0?m|bits[k]:m,0n)));
const eligible=m=>!S.some(s=>s.every(b=>m&b))&&!K.some(k=>(m&k.m)===k.m);
const tc=m=>T.filter(t=>(m&t.m)===t.m);
let frontier=new Set([T[0].m]),seeds=new Set(),levels=[];
for(let depth=1;depth<=5;depth++){
let next=new Set();for(let m of frontier){let t=tc(m);if(t.length>=5){seeds.add(m);continue}if(depth===5)continue;for(let u of T){let b=m|u.m;if(b!==m&&pc(b)<=10&&!next.has(b)&&eligible(b))next.add(b)}}levels.push([frontier.size,seeds.size]);frontier=next;
}
let masks=new Set();function fill(m,k,s=0){if(!k){masks.add(m);return}for(let i=s;i<40;i++){if(m&bits[i])continue;let b=m|bits[i];if(eligible(b))fill(b,k-1,i+1)}}for(let m of seeds)fill(m,10-pc(m));
let hist={},examples=[],bad=[];for(let m of masks){let tris=tc(m),safe=0;for(let t of tris){let good=true;for(let i=0;i<5;i++)if(!t.v[i]){let unsafe=0;for(let sign of [-1,1])if(R.some((r,k)=>r[i]===sign&&dot(r,t.v)===1&&(m&bits[k])))unsafe++;if(unsafe===2)good=false}if(good)safe++}let cap=3*tris.length-safe;let k=tris.length+":"+safe+":"+cap;hist[k]=(hist[k]||0)+1;if(cap>12)bad.push({mask:m.toString(16),tri:tris.length,safe,cap,roots:R.filter((r,i)=>m&bits[i])})}
return {levels,seeds:seeds.size,masks:masks.size,hist,bad:bad.length,examples:bad.slice(0,8),residual:bad.map(x=>x.mask),firstTriangle:T[0].v}
}
console.log(JSON.stringify(scan(),null,2));
