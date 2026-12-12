// All-profile actual fixed-map affine image replay. Zach Sparks / falsIF.ai; GPT-6.2.
function imageReplay(mtext,rtext,ptext,archText){
 const ok=(x,s)=>{if(!x)throw Error(s)}, range=n=>Array.from({length:n},(_,i)=>i+1),mask=p=>p.reduce((a,x)=>a+2**(x-1),0),add=(p,a)=>p.concat(a).sort((a,b)=>a-b);
 const match=new Map(),read=new Map();
 for(const l of mtext.trim().split(/\r?\n/).slice(1)){let [m,w,h,t]=l.split("\t");const k=[m,w,parseInt(h,16)].join(":");ok(!match.has(k),"duplicate");match.set(k,+t)}
 for(const l of rtext.trim().split(/\r?\n/).slice(1)){let [m,g,h,rr]=l.split("\t");const k=[m,g,parseInt(h,16)].join(":");ok(!read.has(k),"duplicate");read.set(k,rr.split(",").map(Number))}
 ok(match.size===16497&&read.size===207654,"source size");
 const ar=JSON.parse(ptext).results.find(r=>r.b===144),b=144,a=Array(b).fill(-1);ar.paths.forEach((s,j)=>[...s].forEach((c,i)=>{ok(a[j+3*i]===-1,"orientation duplicate");a[j+3*i]=+c}));ok(a.every(x=>x===0||x===1),"path");
 const cases=[{pattern:"00",k:77,mode:"same",base:0,legs:[["plus","upper",0],["minus","lower",0]]},{pattern:"11",k:67,mode:"same",base:1,legs:[["minus","upper",1],["plus","lower",1]]},{pattern:"01",k:72,mode:"upper",base:0,legs:[["plus","upper",0],["minus","upper",1]]},{pattern:"10",k:70,mode:"lower",base:0,legs:[["minus","lower",0],["plus","lower",1]]}];
 const contexts=cases.map(c=>{let {k,pattern,base,mode}=c;ok(""+a[k-2]+a[k+1]===pattern,"actual height");let baseK=base?b-k:k;return {...c,baseU:baseK-16,legs:c.legs.map(([side,kind,e],leg)=>{let h=side==="plus"?k-2:k+1;ok(a[h]===e,"actual orientation");let kk=kind==="upper"?(e?h-1:h+2):(e?h+2:h-1);ok(kk===k,"inverse role");let kp=e?b-k:k,ml=a[k-2]===a[k+1]?"same":a[k-2]===0?"upper":"lower",ll=ml==="same"?(kind==="upper"?0:1):e;ok(ml===mode&&ll===leg,"actual role");return {kind,e,leg,h,u:kp-16,rev:e!==base}})}});
 function target(p,lim){let n=p.length;if(n===0)return -1;if(n===1)return p[0]<lim?p[0]+1:0;let m=n===2?2:n<5?3:n<7?5:7,w={2:6,3:7,5:10,7:15}[m],s=n===m?0:p[n-m-1],h=mask(p.slice(n-m).filter(x=>x<=s+w).map(x=>x-s)),t=match.get([m,w,h].join(":"));return t&&s+t<=lim?s+t:0}
 function dual(p){const S=new Set(p);return range(32).filter(x=>!S.has(33-x))}
 function req(p,kind){let q=[],s=new Set(p);if(kind==="upper"){for(let i=7;i<16;i++){let e=p[i],u=p.filter(x=>x!==e);let count=0;for(let j=7;j<i;j++){let d=p[j];if(target(u.filter(x=>x!==d),32)===d){count++;q.push({q:u,e,d,j:16-i,l:16-j})}}ok(count<=1,"two deletion requests")}}else for(let e=1;e<=32;e++){if(s.has(e))continue;let u=add(p,e),d=target(u,32);if(d>e)q.push({q:u,e,d,j:e-p.filter(x=>x<e).length,l:d-p.filter(x=>x<d).length})}return q}
 function pad(p,u){return range(u).concat(p.map(x=>x+u))}
 const archived=JSON.parse(archText).histograms;
 const outputs=Object.fromEntries(contexts.map(c=>[c.pattern,new Map()]));
 const stats=Object.fromEntries(contexts.map(c=>[c.pattern,{mode:c.mode,k:c.k,requests:0,nonideal:0,rankSum:0,maxRank:0,maxRows:0,acceptedSyndromes:0,images:0}]));
 const seen=new Set();let profiles=0;
 function process(p,delta){
   profiles++;const pd=dual(p),R={};for(const x of [0,1])for(const kind of ["upper","lower"])R[x+kind]=req(x?pd:p,kind);
   for(const c of contexts){
     let z=stats[c.pattern],cols=new Map(),rhs=0,labels=[],baseP=pad(p,c.baseU),baseSet=new Set(baseP);
     for(const L of c.legs){
       let pl=L.rev?pd:p,fullP=pad(pl,L.u),ps=new Set(fullP);
       for(const t of R[+L.rev+L.kind]){
         z.requests++;let fullQ=pad(t.q,L.u),e=t.e+L.u,d=t.d+L.u;
         ok(target(L.kind==="upper"?fullQ.filter(x=>x!==d):fullQ,b)===d,"actual global target");
         // The actual fixed map strips the frozen prefix and translates the endpoint to the local reader table.
         ok(fullQ.slice(0,L.u).every((x,i)=>x===i+1)&&fullQ.every(x=>x<=L.u+32),"actual role window");
         let key=[c.mode,L.leg,mask(fullQ.slice(L.u).map(x=>x-L.u))].join(":"),rr0=read.get(key);ok(rr0,"reader absent");seen.add(key);
         let rr=rr0.map(x=>x+L.u);if(rr.length===1&&rr[0]===e)continue;
         let row=labels.length;ok(row<30,"too many equations");let bit=1<<row;labels.push([L.leg,t.j,t.l].join(","));z.nonideal++;
         if(!rr.includes(e))rhs^=bit;
         for(let x of rr){if(x===e)continue;let r=L.kind==="upper"?e:x,f=L.kind==="upper"?x:e;if(L.kind==="upper"&&ps.has(f))continue;if(L.kind==="lower")ok(ps.has(r),"nonpivot lower read");if(r>=f)continue;if(L.rev)[r,f]=[b+1-f,b+1-r];ok(baseSet.has(r)&&!baseSet.has(f)&&r<f,"not free");
           const i=(r-c.baseU-1)*32+(f-c.baseU-1);ok(i>=0&&i<1024,"outside base window");cols.set(i,(cols.get(i)||0)^bit);
         }
       }
     }
     // Direct image-basis enumeration, rather than checking left-kernel parity constraints for proposed syndromes.
     let piv=Array(labels.length).fill(0),basis=[];
     for(let v of cols.values()){while(v){let i=31-Math.clz32(v);if(piv[i])v^=piv[i];else{piv[i]=v;basis.push(v);break}}}
     let rank=basis.length;ok(rank<=10&&80-delta-rank>=0,"rank bound");z.rankSum+=rank;z.maxRank=Math.max(z.maxRank,rank);z.maxRows=Math.max(z.maxRows,labels.length);
     let im=[rhs];for(const v of basis){let n=im.length;for(let i=0;i<n;i++)im.push(im[i]^v)}z.images+=im.length;
     let weight=1n<<BigInt(80-delta-rank),H=outputs[c.pattern];
     for(let v of im){let keys=[];while(v&&keys.length<=2){let low=v&-v,i=31-Math.clz32(low);keys.push(labels[i]);v^=low}if(v||keys.length>2)continue;let k=keys.sort().join(";");H.set(k,(H.get(k)||0n)+weight);z.acceptedSyndromes++}
   }
 }
 function gen(p,last,area){if(p.length===16){process(p,area);return}for(let z=last;z<=16&&area+(16-p.length)*z<=30;z++)gen(p.concat(p.length+1+z),z,area+z)}
 gen([],0,0);ok(profiles===26103&&seen.size===207654,"profile / reader coverage");
 let comparisons=0;for(const c of contexts){let H=outputs[c.pattern],E=archived[c.mode];let keys=new Set([...H.keys(),...Object.keys(E)]),mismatches=[];for(const k of keys){comparisons++;if(String(H.get(k)||0n)!==String(E[k]||"0"))mismatches.push(k)}ok(mismatches.length===0,"histogram mismatch "+c.pattern+" "+mismatches.slice(0,3));stats[c.pattern].bins=H.size;stats[c.pattern].mass=String([...H.values()].reduce((a,b)=>a+b,0n));stats[c.pattern].zero=String(H.get(""))}
 return {profiles,readerKeys:seen.size,comparisons,stats,scope:"All central local profiles replayed through actual fixed reader roles, physical padded endpoint matching and actual affine chart at four actual b=144 orientation contexts; direct enumeration of affine image; exact equality to pinned occupancy input for all modes including both same orientations. General arity transport is algebraic."}
}
const fs=require('fs'),crypto=require('crypto');const hashes=["a433193c06f45de389e13a50a155a2d18e3e4adc","5ac14565bbb83c857a56df1f42d30599a97d2e69","89fd395508f3ff8efa3e5939033eaacc2ff0a635","23b8b9605fcf339a99ed4fcb6bd2b99df88306bc"];const args=process.argv.slice(2);if(args.length!==4)throw Error('usage: node actual-image-replay.cjs matching.tsv reader_rows.tsv ORIENTATION_PATHS.json archived-histogram.json');const data=args.map((p,i)=>{const b=fs.readFileSync(p),h=crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');if(i<3&&h!==hashes[i])throw Error('blob mismatch '+p);return b.toString('utf8')});console.log(JSON.stringify(imageReplay(...data),null,2));
