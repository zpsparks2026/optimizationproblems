// Actual role-to-syndrome binding. Zach Sparks / falsIF.ai, GPT-6.2.
function audit(mtext,rtext,pathText){
 const ok=(v,s)=>{if(!v)throw Error(s)},range=n=>Array.from({length:n},(_,i)=>i+1),mask=p=>p.reduce((a,x)=>a+2**(x-1),0),eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b),add=(p,d)=>p.concat(d).sort((a,b)=>a-b);
 const mt=new Map(),rt=new Map();
 for(const s of mtext.trim().split(/\r?\n/).slice(1)){const [m,w,h,t]=s.split("\t");let k=[+m,+w,parseInt(h,16)].join(":");ok(!mt.has(k),"duplicate matching");mt.set(k,+t)}
 for(const s of rtext.trim().split(/\r?\n/).slice(1)){const [m,l,h,rr]=s.split("\t");let k=[m,+l,parseInt(h,16)].join(":");ok(!rt.has(k),"duplicate reader");rt.set(k,rr.split(",").map(Number))}
 ok(mt.size===16497&&rt.size===207654,"source counts");
 function target(p,b){let s=p.length;if(s===0)return -1;if(s===1)return p[0]<b?p[0]+1:0;
 const m=s===2?2:s<5?3:s<7?5:7,w={2:6,3:7,5:10,7:15}[m],a=s===m?0:p[s-m-1];
 const h=mask(p.slice(s-m).filter(x=>x<=a+w).map(x=>x-a));const t=mt.get([m,w,h].join(":"));return t&&a+t<=b?a+t:0}
 function requests(p,b,kind){
 const out=[],ps=new Set(p),s=p.length;
 if(kind==="upper"){
 // The anchor of a selected lower set is its (s-9)th pivot when s>=9; d,e must be among last nine pivots.
 const start=Math.max(0,s-9);for(let ei=start;ei<s;ei++){let e=p[ei],q=p.filter(x=>x!==e);for(let di=start;di<ei;di++){let d=p[di];if(target(q.filter(x=>x!==d),b)===d)out.push({q,e,d,j:s-ei,l:s-di})}}
 }else for(let a=1;a<=b;a++){if(ps.has(a))continue;let q=add(p,a),d=target(q,b);if(d>a){ok(!ps.has(d),"matched occupied target");const j=a-p.filter(x=>x<a).length,l=d-p.filter(x=>x<d).length;out.push({q,e:a,d,j,l})}}
 return out;
 }
 function dual(p,b){let s=new Set(p);return range(b).filter(x=>!s.has(b+1-x))}
 function pad(p,u){return range(u).concat(p.map(x=>x+u))}
 function unpad(p,u){ok(p.slice(0,u).every((x,i)=>x===i+1),"prefix");return p.slice(u).map(x=>x-u)}
 function rowkey(mode,leg,q){return [mode,leg,mask(q)].join(":")}
 // Independent inverse role lookup copied from the documented actual implementation, compared against an explicit four-case table.
 function role(a,h,kind){let e=a[h],b=a.length,k=kind==="upper"?(e?h-1:h+2):(e?h+2:h-1);if(Math.min(k,b-k)<9)return null;
 let l=a[k-2],r=a[k+1];return {k,e,mode:l===r?"same":l===0?"upper":"lower",leg:l===r?(kind==="upper"?0:1):e,kp:e?b-k:k}}
 const cases={"00":{base:0,mode:"same",legs:[["plus","upper",0],["minus","lower",0]]},"11":{base:1,mode:"same",legs:[["minus","upper",1],["plus","lower",1]]},"01":{base:0,mode:"upper",legs:[["plus","upper",0],["minus","upper",1]]},"10":{base:0,mode:"lower",legs:[["minus","lower",0],["plus","lower",1]]}};
 function rows(a,h,kind,q){let r=role(a,h,kind);if(!r)return [];let kp=r.kp,b=a.length;if(Math.min(r.k,b-r.k)<16){let s=new Set(q),missing=range(kp).filter(x=>!s.has(x)),extra=q.filter(x=>x>kp);return kind==="upper"&&missing.length===1&&!extra.length?missing:kind==="lower"&&!missing.length&&extra.length===1?extra:[]}
 let u=kp-16;if(q.length<u||q.slice(0,u).some((x,i)=>x!==i+1)||q.some(x=>x>u+32))return [];return (rt.get(rowkey(r.mode,r.leg,q.slice(u).map(x=>x-u)))||[]).map(x=>x+u)}
 // Construct the affine mismatch as a set of coordinates in the actual ambient chart, then express it in the selected base chart.
 function equation(p,e,rr,kind,b,reverse,baseP,u){
 let constBit=1,terms=new Set(),ps=new Set(p),baseSet=new Set(baseP);
 for(let x of rr){if(x===e){constBit^=1;continue}
 let r=kind==="upper"?e:x,f=kind==="upper"?x:e;
 if(kind==="upper"&&ps.has(f))continue;
 if(kind==="lower")ok(ps.has(r),"nonpivot lower reader");
 if(r>=f)continue;
 if(reverse)[r,f]=[b+1-f,b+1-r];
 ok(baseSet.has(r)&&!baseSet.has(f)&&r<f,"nonfree base variable");
 let key=[r-u,f-u].join(":");if(terms.has(key))terms.delete(key);else terms.add(key)
 }return [constBit,[...terms].sort()];
 }
 // Compare against the source local chart formula, separately using a bitset for its row.
 function localEq(p,e,rr,kind,reverse){
 let c=rr.includes(e)?0:1,v=0n;
 for(let x of rr){if(x===e)continue;let r=kind==="upper"?e:x,f=kind==="upper"?x:e;if(kind==="upper"&&p.includes(f))continue;if(kind==="lower")ok(p.includes(r),"local lower not pivot");if(r>=f)continue;if(reverse)[r,f]=[33-f,33-r];v^=1n<<BigInt((r-1)*32+f-1)}
 let a=[];for(let i=0;i<1024;i++)if(v&(1n<<BigInt(i)))a.push([Math.floor(i/32)+1,i%32+1].join(":"));return [c,a.sort()]
 }
 let profiles=[];
 function gen(p,last,sum){if(p.length===16){profiles.push({p,delta:sum});return}for(let z=last;z<=16&&sum+(16-p.length)*z<=30;z++)gen(p.concat(p.length+1+z),z,sum+z)}
 gen([],0,0);ok(profiles.length===26103,"profile count");
 // Sample a fixed spread including maximum-area and late-profile shapes; this regression is not a universal proof by sampling.
 let picks=[0,1,17,101,1024,4096,8192,13051,20000,26102].map(i=>profiles[i].p);
 let allRoles=0,pricedRoles=0,centralHeights=0,shortHeights=0,centralRequests=0,shortRequests=0,actualCtx=0,wrongLeg=0,wrongTranspose=0,offByOne=0,nonconstant=0,constantFail=0,ideal=0,results=[];
 for(const r of JSON.parse(pathText).results){
 let b=r.b,a=Array(b).fill(-1);r.paths.forEach((s,j)=>[...s].forEach((x,i)=>{ok(a[j+3*i]===-1&&/[01]/.test(x),"path index");a[j+3*i]=+x}));ok(a.every(x=>x===0||x===1),"incomplete path");
 let map={},seen=new Set(),summary={b,roles:0,priced:0,central:0,short:0,requests:0,shortRequests:0,modes:{}};
 for(let h=0;h<b;h++)for(let kind of ["upper","lower"]){allRoles++;summary.roles++;if(role(a,h,kind)){pricedRoles++;summary.priced++}}
 for(let k=9;k<=b-9;k++){
 let l=a[k-2],f=a[k+1],pattern=""+l+f,cs=cases[pattern],baseK=cs.base?b-k:k,baseU=baseK-16;
 summary.modes[pattern]=(summary.modes[pattern]||0)+1;
 if(Math.min(k,b-k)<16){shortHeights++;summary.short++}else{centralHeights++;summary.central++}
 for(let leg=0;leg<2;leg++){
 const [side,kind,e]=cs.legs[leg],h=side==="plus"?k-2:k+1,x=role(a,h,kind);
 ok(x&&x.k===k&&x.e===e&&x.leg===leg&&x.mode===cs.mode,"actual role mismatch");let id=h+":"+kind;ok(!seen.has(id),"role reused");seen.add(id);
 let dim=kind==="upper"?x.kp:b-x.kp;ok(dim===(leg===0?(pattern==="10"||pattern==="11"?b-k:k):(pattern==="10"||pattern==="11"?k:b-k)),"wrong safe basis dimension");
 if(Math.min(k,b-k)<16){
 let p=range(x.kp);for(const q of requests(p,b,kind)){let rr=rows(a,h,kind,q.q);ok(eq(rr,[q.e]),"short ideal reader");shortRequests++;summary.shortRequests++}
 continue;
 }
 let reverse=e!==cs.base,u=x.kp-16;
 for(const baseLocal of picks){
 let pLocal=reverse?dual(baseLocal,32):baseLocal,p=pad(pLocal,u),baseP=pad(baseLocal,baseU);
 ok(eq(p,reverse?dual(baseP,b):baseP),"ambient dual/padding");
 for(const q of requests(pLocal,32,kind)){
 let fullQ=pad(q.q,u),ee=q.e+u,dd=q.d+u;
 // Recheck actual matching target with the real ambient rank and bound.
 ok(target(kind==="upper"?fullQ.filter(t=>t!==dd):fullQ,b)===dd,"global matched target");
 let rr=rows(a,h,kind,fullQ),local=rt.get(rowkey(cs.mode,leg,q.q));
 ok(local&&eq(rr,local.map(t=>t+u)),"actual table role/padding");
 let v=equation(p,ee,rr,kind,b,reverse,baseP,baseU),w=localEq(pLocal,q.e,local,kind,reverse);ok(eq(v,w),"actual affine equation mismatch");
 if(v[1].length)nonconstant++;else if(v[0])constantFail++;else ideal++;
 let alt=rt.get(rowkey(cs.mode,1-leg,q.q))||[];if(!eq(alt,local))wrongLeg++;
 if(reverse&&w[1].some(s=>{let [i,j]=s.split(":").map(Number);return i+j!==33}))wrongTranspose++;
 if(!eq(rr,local.map(t=>t+u+1)))offByOne++;
 centralRequests++;summary.requests++;
 }
 actualCtx++;
 }
 }
 }
 ok(seen.size===summary.priced,"role coverage");results.push(summary);
 }
 ok(wrongLeg>0&&wrongTranspose>0&&offByOne>0&&nonconstant>0&&constantFail>0&&ideal>0,"mutation coverage");
 return {matchingRows:mt.size,readerRows:rt.size,profilePopulation:profiles.length,regressionProfileCount:picks.length,allRoles,pricedRoles,centralHeights,shortHeights,actualCtx,centralRequests,shortRequests,nonconstant,constantFail,ideal,wrongLeg,wrongTranspose,offByOne,results,scope:"actual orientation paths, all priced role inversions and dimensions, full ambient matching/reader/affine equation regression across a fixed profile spread; universal transfer is algebraic, not a claim of exhaustive GL sampling"};
}
const fs=require('fs'),crypto=require('crypto');
const hashes=["a433193c06f45de389e13a50a155a2d18e3e4adc","5ac14565bbb83c857a56df1f42d30599a97d2e69","89fd395508f3ff8efa3e5939033eaacc2ff0a635"];
const args=process.argv.slice(2);if(args.length!==3)throw Error('usage: node role-syndrome.cjs matching.tsv reader_rows.tsv ORIENTATION_PATHS.json');
const data=args.map((p,i)=>{const b=fs.readFileSync(p),h=crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');if(h!==hashes[i])throw Error('blob mismatch '+p);return b.toString('utf8')});
console.log(JSON.stringify(audit(...data),null,2));
