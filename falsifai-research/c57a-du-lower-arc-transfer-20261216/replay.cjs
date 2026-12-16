// Exact independent finite-arc arithmetic replay, 2026-12-16.
// Mathematical construction, data and soundness lemmas: G. Du, math-optimization-problems/c57a-bloch-constant@7a8ab628ac24e9163af2b1da3bd5ecbca03a5081.
// Original upstream license CC BY-NC-SA 4.0; no upstream source or dataset bundled.
// This research note and replay are supplied for noncommercial research review.
// No claim of independent human or full Lean/native verification.
const fs=require('node:fs'),crypto=require('node:crypto'),path=require('node:path');
const root=process.argv[2]; if(!root)throw Error('Usage: node replay.cjs /path/to/pinned-upstream-checkout');
const files={
  "Tables.lean": "0a1a6beb702d375d3b987c96594667bad1dd73ac",
  "Shards/LeafShard_0001.lean": "40b7a0951c3d670bd2e9e98af41eb20aadf77e65",
  "Shards/LeafShard_0002.lean": "9826ce7c91abb9358500056f5a0bed9527a0e305",
  "Shards/LeafShard_0003.lean": "0396e38a0b4aee090a723951aa94f00b933e9f91",
  "Shards/LeafShard_0004.lean": "9367012db6519e1f69adc30ebbc9f9424bcfff06",
  "Cover.lean": "3bbfc3eb3cc8c70d879484862c5e4d75b3306a57"
};
const data=Object.entries(files).map(([p,sha])=>{const b=fs.readFileSync(path.join(root,'lower-bound-lean/Bloch',p));const actual=crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');if(actual!==sha)throw Error('bad upstream blob '+p);return b.toString('utf8')});
function replay(data){
const Q=2n**36n,S=2n**52n,abs=x=>x<0n?-x:x,ceil=(n,d)=>(n+d-1n)/d,floor=(n,d)=>n>=0n?n/d:-ceil(-n,d),min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;
const nums=s=>[...s.matchAll(/-?\d+/g)].map(x=>BigInt(x[0]));
const tan=[...data[0].matchAll(/def tanPage(\d+) :[^\n]+/g)].flatMap(m=>[...m[0].matchAll(/\|\s*(\d+)\s*=>\s*(\d+)/g)].map(x=>BigInt(x[2])));
const minors=[...data[0].matchAll(/def minPage(\d+) : Nat → MinorantBound([\s\S]*?)(?=\ndef )/g)].flatMap(m=>[...m[2].matchAll(/\|\s*(\d+)\s*=>\s*⟨([^⟩]+)⟩/g)].map(x=>nums(x[2])));
if(tan.length!==91||minors.length!==223||minors.some(m=>m.length!==9)||tan.some((x,i)=>i&&x<=tan[i-1])||tan[0]!==0n||tan[90]!==10000n)throw Error("table structure");
const norm=(x,y)=>{x=abs(x);y=abs(y);if(x+y===0n)return 0n;const b=max(x,y),s=min(x,y),n=x*x+y*y;let g=b+s*s/(2n*b)+1n;for(let i=0;i<4;i++)g=(g+ceil(n,g)+1n)/2n;return g};
const gp=Array.from({length:361},(_,j)=>{let q=Math.floor((j%360)/90),t=tan[j%90],a=100000000n-t*t,b=20000n*t,d=100000000n+t*t;let [x,y]=[[a,b],[-b,a],[-a,-b],[b,-a]][q];let p=[floor(x*S,d),floor(y*S,d),floor((x*x-y*y)*S,d*d),floor(2n*x*y*S,d*d),floor(x*(x*x-3n*y*y)*S,d*d*d),floor(y*(3n*x*x-y*y)*S,d*d*d)];return {x,y,d,p}});
const leaf=[];
for(const s of data.slice(1,5))for(const m of s.matchAll(/def leafArcs_(\d+) : List \(List Nat\) :=\s*([\s\S]*?)\s*theorem leafValid_(\d+) : checkLeafBox tanLookup minLookup nMins ([^\n]+) = true := by decide \+kernel/g)){
let id=+m[1],str=m[4],sp=str.split(`leafArcs_${id}`);if(+m[3]!==id||sp.length!==2)throw Error("leaf identity");let [cx,cy,st]=nums(sp[0]),bb=[...sp[1].matchAll(/⟨([^⟩]+)⟩/g)].map(x=>nums(x[1])),arcs=nums(m[2]).map(Number);if(bb.length!==6||bb.some(x=>x.length!==2||x[1]<=0n)||[0,2,4].some(i=>bb[i][1]!==bb[i+1][1]||bb[i][0]>bb[i+1][0])||![1n,2n,4n].includes(st)||arcs.length!==360/Number(st)||cx*cx+cy*cy>=4268n**2n)throw Error("leaf validity");leaf.push({id,cx,cy,st:Number(st),bb,arcs})}
if(leaf.length!==137||leaf.some((x,i)=>x.id!==i))throw Error("leaf count");
const cover=[...data[5].matchAll(/def leafBoxPage(\d+) : Nat → Option DomainBox[^\n]+/g)].flatMap(m=>[...m[0].matchAll(/\|\s*(\d+)\s*=>\s*some\s*⟨(.*?)⟩\s*(?=\|)/g)].map(x=>nums(x[2])));
if(cover.length!==137||cover.some((x,i)=>x.join(",")!==leaf[i].bb.flat().join(",")))throw Error("cover leaf binding");
function calc(l,j,mc){if(!Number.isInteger(mc)||mc<0||mc>=446)throw Error("arc ref");
const [cd,sd0,e,p2,q20,p3,q30,n2,n3]=minors[Math.floor(mc/2)],sign=mc%2?-1n:1n,sd=sign*sd0,q2=sign*q20,q3=sign*q30;
if(abs(p2)+abs(q2)>S||abs(p3)+abs(q3)>S)throw Error("coeff");
const lm=(c,k)=>floor(min(c*l.bb[k][0],c*l.bb[k+1][0]),l.bb[k][1]);
const val=g=>{let [c1,s1,c2,s2,c3,s3]=g.p;return e+lm(floor(p2*c2+q2*s2,S),0)+lm(floor(p3*c3+q3*s3,S),2)+lm(floor(-p3*s3+q3*c3,S),4)-16n+floor(-(l.cx*floor(c1*cd-s1*sd,S)+l.cy*floor(s1*cd+c1*sd,S)+3n*(abs(l.cx)+abs(l.cy))),10000n)};
let a=gp[j*l.st],b=gp[(j+1)*l.st],dd=a.d*b.d,dot=a.x*b.x+a.y*b.y;
if(dot<=0n||dd<=dot)throw Error("arc geometry");
let k=l.cn+ceil(4n*l.a2*n2,Q)+ceil(9n*l.a3*n3,Q);
return min(val(a),val(b))-ceil(k*(dd-dot),2n*(dd+dot))}
let all=[],count=0,orig=Q;
for(const l of leaf){const ma=i=>ceil(max(abs(l.bb[i][0]),abs(l.bb[i+1][0]))*Q,l.bb[i][1]);l.a2=ma(0);l.a3=norm(ma(2),ma(4));l.cn=ceil(norm(l.cx,l.cy)*Q,10000n);for(let j=0;j<l.arcs.length;j++){let mc=l.arcs[j];let v=calc(l,j,mc);orig=min(orig,v);count++;all.push({id:l.id,j,mc,v})}}
const target=ceil(452015n*Q,1000000n);if(orig-target!==4198439n||count!==25740)throw Error(`baseline mismatch ${orig} ${orig-target} ${count}`);
all.sort((a,b)=>a.v<b.v?-1:a.v>b.v?1:0);
let opt=Q,checked=0,swaps=[],critical=[];
for(const a of all){if(a.v>=opt)break;let best=a.v,mc=a.mc;for(let m=0;m<446;m++){let v=calc(leaf[a.id],a.j,m);checked++;if(v>best){best=v;mc=m}}if(mc!==a.mc)swaps.push({id:a.id,j:a.j,from:a.mc,to:mc,old:a.v.toString(),new:best.toString()});if(best<opt){opt=best;critical.push({id:a.id,j:a.j,mc,value:best.toString()})}}
let final=Q;for(const l of leaf)for(let j=0;j<l.arcs.length;j++){const s=swaps.find(s=>s.id===l.id&&s.j===j);final=min(final,calc(l,j,s?s.to:l.arcs[j]))}
const threshold=ceil(4520815247n*Q,10000000000n);let badRef=false;try{calc(leaf[0],0,446)}catch(e){badRef=e.message==="arc ref"}
if(final!==opt||orig>=threshold||final<threshold||final>=threshold+3n||!badRef)throw Error("controls");
return {scale:Q.toString(),leafBoxes:leaf.length,arcCount:count,originalMinimum:orig.toString(),originalThreshold:target.toString(),baselineSlack:(orig-target).toString(),newMinimum:final.toString(),newThreshold:threshold.toString(),endpoint:"4520815247/10000000000",gainUnits:(final-orig).toString(),candidateChecks:checked,swaps,critical,controls:{originalFailsNewThreshold:orig<threshold,oneUnitAboveMinimumFails:calc(leaf[critical[0].id],critical[0].j,critical[0].mc)<final+1n,invalidMinorantRejected:badRef},coverLeafBinding:true};
}
console.log(JSON.stringify(replay(data),null,2));
