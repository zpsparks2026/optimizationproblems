function audit(mtext,rtext,archived,mutate=false){
 const assert=(x,s)=>{if(!x)throw Error(s)}, mask=p=>p.reduce((n,x)=>n+2**(x-1),0), bits=(n,w=50)=>Array.from({length:w},(_,i)=>i+1).filter(i=>Math.floor(n/2**(i-1))%2);
 const table=new Map(),readers=new Map();
 for(const l of mtext.trim().split(/\r?\n/).slice(1)){let [m,w,h,t]=l.split("\t");if(+m===7){assert(+w===15,"window");table.set(parseInt(h,16),+t)}}
 for(const l of rtext.trim().split(/\r?\n/).slice(1)){let [mode,leg,h,rr]=l.split("\t");const k=[mode,leg,parseInt(h,16)].join(",");assert(!readers.has(k),"duplicate");readers.set(k,rr.split(",").map(Number))}
 function target(p){let a=p.length>=8?p[p.length-8]:0;let h=mask(p.filter(x=>x>a&&x<=a+15).map(x=>x-a));return table.has(h)?a+table.get(h):0}
 const cache=new Map();
 function requests(p,del){let k=mask(p)+"/"+del;if(cache.has(k))return cache.get(k);let out=[];
 if(del){for(let ei=0;ei<p.length;ei++){let e=p[ei],q=p.filter(x=>x!==e),ds=q.filter(d=>d<e&&target(q.filter(x=>x!==d))===d);assert(ds.length<=1,"upper");if(ds.length)out.push({q:mask(q),e,j:16-ei,h:16-p.indexOf(ds[0])})}}
 else for(let e=1;e<=32;e++){if(p.includes(e))continue;let q=p.concat(e).sort((a,b)=>a-b),d=target(q);if(d>e){assert(d<=32,"phantom target");out.push({q:mask(q),e,j:e-p.filter(x=>x<e).length,h:d-p.filter(x=>x<d).length})}}
 cache.set(k,out);return out}
 const H=Object.fromEntries(["same","upper","lower"].map(m=>[m,new Map()]));let profiles=0,syndromes=0,maxRank=0,maxRows=0,seen=new Set(),rankChecks=0,rankSum=0;
 function profile(p,delta){profiles++;let dual=Array.from({length:32},(_,i)=>32-i).filter(x=>!p.includes(x)).map(x=>33-x);
 assert(dual.reduce((s,x,i)=>s+x-i-1,0)===delta,"dual displacement");
 for(const mode of Object.keys(H)){let coeff=[],rhs=[],labels=[],free=new Map();let legs=mode==="same"?[[p,true],[p,false]]:[[p,mode==="upper"],[dual,mode==="upper"]];
 for(let leg=0;leg<2;leg++){let [a,del]=legs[leg];for(let {q,e,j,h} of requests(a,del)){let k=[mode,leg,q].join(","),rr=readers.get(k);assert(rr,"missing reader "+k);seen.add(k);if(rr.length===1&&rr[0]===e)continue;
 let row=0n;for(let x of rr){if(x===e)continue;let r=del?e:x,f=del?x:e;if(del&&a.includes(x))continue;if(!del)assert(a.includes(x),"bad lower");if(r>=f)continue;if(leg&&mode!=="same"){[r,f]=mutate?[33-r,33-f]:[33-f,33-r]};assert(r>=1&&r<=32&&f>=1&&f<=32,"free index");let v=r+","+f;if(!free.has(v))free.set(v,free.size);row^=1n<<BigInt(free.get(v))}
 coeff.push(row);rhs.push(rr.includes(e)?0:1);labels.push([leg,j,h].join(","));}}
 // Row elimination in coefficient space. Each row carries the XOR of original equations.
 // A zero coefficient row yields a parity constraint on the mismatch vector.
 let piv=new Map(),checks=[];for(let i=0;i<coeff.length;i++){let v=coeff[i],dep=1n<<BigInt(i);while(v){let c=v.toString(2).length-1;if(!piv.has(c)){piv.set(c,[v,dep]);break}let [w,d]=piv.get(c);v^=w;dep^=d}if(!v)checks.push(dep)}
 assert(piv.size+checks.length===coeff.length,"rank-nullity");maxRank=Math.max(maxRank,piv.size);maxRows=Math.max(maxRows,coeff.length);rankSum+=piv.size;rankChecks++;
 let wanted=0n,unit=Array(coeff.length).fill(0n);for(let c=0;c<checks.length;c++){let d=checks[c],b=1n<<BigInt(c),parity=0;for(let i=0;i<coeff.length;i++)if(d&(1n<<BigInt(i))){unit[i]^=b;parity^=rhs[i]}if(parity)wanted^=b}
 let weight=1n<<BigInt(80-delta-piv.size);assert(80-delta-piv.size>=0,"weight");function add(i=[]){let k=i.map(x=>labels[x]).sort().join(";");H[mode].set(k,(H[mode].get(k)||0n)+weight);syndromes++}
 if(wanted===0n)add();for(let i=0;i<unit.length;i++){if(unit[i]===wanted)add([i]);for(let j=i+1;j<unit.length;j++)if((unit[i]^unit[j])===wanted)add([i,j])}
 }}
 function gen(p,last,sum){if(p.length===16){profile(p,sum);return}for(let z=last;z<=16&&sum+(16-p.length)*z<=30;z++)gen(p.concat(p.length+1+z),z,sum+z)}
 gen([],0,0);
 assert(seen.size===readers.size,"unused reader");let discrepancies=[],total=0,summary={};for(let [mode,h] of Object.entries(H)){let expected=archived?archived.histograms[mode]:Object.fromEntries(h);let keys=new Set([...h.keys(),...Object.keys(expected)]);for(let k of keys){total++;if(String(h.get(k)||0n)!==String(expected[k]||"0"))discrepancies.push([mode,k,String(h.get(k)||0n),expected[k]])}summary[mode]={bins:h.size,zero:String(h.get("")),mass:String([...h.values()].reduce((a,b)=>a+b,0n))}}
 return {profiles,readers:seen.size,rankChecks,rankSum,maxRank,maxRows,syndromes,total,discrepancyCount:discrepancies.length,firstDiscrepancies:discrepancies.slice(0,3),summary,histograms:Object.fromEntries(Object.entries(H).map(([m,h])=>[m,Object.fromEntries([...h].map(([k,v])=>[k,String(v)]))]))}
}
const fs=require('fs'),crypto=require('crypto');
function pinned(path,expected){const b=fs.readFileSync(path);const sha=crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');if(sha!==expected)throw Error('input blob mismatch: '+path);return b.toString('utf8')}
const h=audit(pinned(process.argv[2],'a433193c06f45de389e13a50a155a2d18e3e4adc'),pinned(process.argv[3],'5ac14565bbb83c857a56df1f42d30599a97d2e69'),null);console.log(JSON.stringify(h,null,2));
