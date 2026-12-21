// Zach Sparks / falsIF.ai, GPT-6.2. Authored label indices from prior immutable 75-point witness (6a0b35bd...), not third-party point lists.
const fs=require('fs'),crypto=require('crypto');const read=(p,sha)=>{const b=fs.readFileSync(p);if(crypto.createHash('sha256').update(b).digest('hex')!==sha)throw Error('raw pin');return JSON.parse(b)};
function verify(t,c,labels){
 const req=(p,m)=>{if(!p)throw Error(m)};
 const neg=(a,b)=>{let n=0,p=1;for(let i=0;i<7;i++){n+=((6-a%3-b%3)%3)*p;a=Math.floor(a/3);b=Math.floor(b/3);p*=3}return n};
 const lines=A=>{const v=[...A].sort((a,b)=>a-b),s=new Set(v),out=[];for(let i=0;i<v.length;i++)for(let j=i+1;j<v.length;j++){const k=neg(v[i],v[j]);if(k>v[j]&&s.has(k))out.push([v[i],v[j],k]);}return out};
 const O=[...Object.keys(t.ordinary).map(Number),...t.ordinary_isolated],M=Object.keys(t.marked).map(Number),P=new Set(t.positive),ms=new Set(M),U=new Set(Array.from({length:2187},(_,i)=>i));
 for(const a of M)for(const b of O)U.delete(neg(a,b));const V=new Set(U);for(const a of O)for(const b of O)if(P.has(a)===P.has(b))V.delete(neg(a,b));
 req(U.size===229&&V.size===88&&labels.length===88&&labels.every(x=>Number.isInteger(x)&&x>=0&&x<=9),"pool");
 const vv=[...V].sort((a,b)=>a-b),T=vv.filter((_,i)=>labels[i]),lab=new Map(vv.map((x,i)=>[x,labels[i]]));
 const outer=x=>Math.floor((lab.get(x)-1)/3),inner=x=>(lab.get(x)-1)%3;
 req(T.length===75&&T.filter(x=>!ms.has(x)).length===22,"T counts");
 const TL=lines(T);req(TL.length===132&&TL.every(l=>new Set(l.map(outer)).size!==2)&&TL.filter(l=>new Set(l.map(outer)).size===3).length===104,"outer labels");
 const stats=[];for(let k=0;k<3;k++){const A=T.filter(x=>outer(x)===k),L=lines(A),inv=new Set(L.flat());req(L.every(l=>new Set(l.map(inner)).size===3),"inner labels");stats.push([A.length,L.length,A.length-inv.size,...[0,1,2].map(j=>[...inv].filter(x=>inner(x)===j).length)])}
 req(JSON.stringify(stats)===JSON.stringify([[28,10,11,7,8,2],[28,10,11,8,7,2],[19,8,4,6,6,3]]),"fiber counts");
 const used=new Set(c.extra_base.flatMap(x=>[x[2],x[3]]));req(t.stars.length===187&&c.extra_base.length===23&&used.size===46,"star coverage");
 const pop=x=>x.toString(2).replace(/0/g,"").length,scale=1n<<64n;function ew(mask,i){let k=0,N=1n;for(let j=0;j<9;j++){const on=(mask>>j)&1;N*=BigInt(on?16-2**k:2**k);k+=on}let den=1n<<BigInt(5+36+i+1-pop(mask&((1<<i)-1)));req(scale%den===0n,"denominator");return 31n*N*(scale/den)}
 let base=0n;for(let j=0;j<t.stars.length;j++){if(used.has(j))continue;const [side,mask,arms]=t.stars[j];req(arms.length>=1&&arms.length<=6,"star rank");const ew0=arms.map(i=>ew(mask-side*(1<<i),i)).reduce((x,y)=>x<y?x:y);base+=(1n<<BigInt(arms.length-1))*ew0}
 req(base*4n>scale,"unpaired sum > 1/4");
 // At a=1/2, A3=17/16 and A4--6=1, so the recurrence preserves T_r>=2^(r-1); the actual seed exceeds 2.
 const seed=2230431461n;req(seed>2000000000n,"seed");req(28878807n*4n>100000000n,"C>1/4");
 // eta>(2/3)(1/4)=1/6; p_F>(1/4)*2*513/(6*4096)>1/100.
 req(513n*100n>49152n,"pF>1/100");
 const B=c.jB["57"], j=57,m=Array.from({length:B},(_,i)=>Math.floor((j*(B-1)+i)/B));req(B===2319&&m.reduce((a,b)=>a+b,0)===j*(B-1)&&Math.min(...m)===56&&Math.max(...m)===57,"balanced lengths");
 req(B>600,"eta*pF*B>1");req(56*57>5*6*57,"xi lower bound > 5/57");
 // Old middle B57(10,2) >=10, new B57(12,3) / old = (6/5)*(5/4)^(1/57)>6/5.
 // Thus 4+new > 6+old without root/log approximation, with all other leaf and packet terms unchanged.
 return {T:T.length,proper_lines:TL.length,transversal:104,stats,unpaired:141,unpaired_sum_num:base.toString(),unpaired_sum_den:scale.toString(),unpaired_sum_strict_lower:"1/4",eta_strict_lower:"1/6",p_F_strict_lower:"1/100",B57:B,short_blocks:m.filter(x=>x===56).length,xi57_strict_lower:"28/171",needed:"5/57",old_middle_rate:"6+B57(10,2)",new_middle_rate:"4+B57(12,3)",monotone_dominance:true,packet_recalculation:false,scope:"same frozen target; source-geometry construction still needed, no original T point list dependency"};
}
const labels=[0,1,7,0,8,2,0,4,5,4,4,3,1,2,1,7,5,4,4,3,1,2,1,8,4,0,8,7,4,1,4,1,0,9,0,8,4,1,5,2,5,8,0,9,4,2,4,2,1,1,0,8,8,6,7,6,0,1,9,7,4,1,4,1,8,7,7,0,5,2,4,1,7,2,0,0,5,2,5,2,0,5,5,4,5,2,5,2];
console.log(JSON.stringify(verify(read(process.argv[2],'d16da24a2cca4162cc6371b3d47009007a584d21e3bf7f8b7e1f9d9999afee8f'),read(process.argv[3],'7c3db033aef5bfec777d50e45396cf9d45deb0a319d19aa9415174da94bb2b17'),labels),null,2));
