function audit(mtext,rtext,hist){
 const A=(v,s)=>{if(!v)throw Error(s)};
 A(mtext.length===196912&&rtext.length===3780011,"input size");
 let table=new Int16Array(32768),readers=new Map(),matchingRows=0,maxRead=0,twoRowReaders=0;
 for(const l of mtext.trim().split(/\r?\n/).slice(1)){const [m,w,h,t]=l.split("\t");if(+m===7){let q=parseInt(h,16);A(!table[q]&&+w===15&&+t>=1&&+t<=15&&!(q&(1<<(+t-1))),"matching row");table[q]=+t;matchingRows++}}
 A(matchingRows===15828,"matching size");
 for(const l of rtext.trim().split(/\r?\n/).slice(1)){let [mode,leg,h,rs]=l.split("\t"),v=rs.split(",").map(Number),k=[mode,leg,parseInt(h,16)].join(",");A(!readers.has(k)&&v.length>=1&&v.length<=2&&new Set(v).size===v.length&&v.every(t=>Number.isInteger(t)&&t>=1&&t<=32),"reader row");if(v.length===2)twoRowReaders++;maxRead=Math.max(maxRead,...v);readers.set(k,v)}
 const mask=p=>p.reduce((a,t)=>a+2**(t-1),0);
 function target(p){const a=p[p.length-8];let h=0;for(let i=p.length-7;i<p.length;i++){const d=p[i]-a;if(d<=15)h|=1<<(d-1)}return table[h]?a+table[h]:0}
 function requests(p,b){let del=[],add=[];for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++){let d=p[i],e=p[j];if(target(p.filter((_,k)=>k!==i&&k!==j))===d)del.push([d,e,p.length-i,p.length-j])}for(let a=1;a<=b;a++){if(p.includes(a))continue;let d=target(p.concat(a).sort((a,b)=>a-b));if(d>a&&d<=b)add.push([a,d,a-p.filter(t=>t<a).length,d-p.filter(t=>t<d).length])}return {del,add}}
 let cache=new Map();function local(p){let k=mask(p);if(!cache.has(k))cache.set(k,requests(p,32));return cache.get(k)}
 let profiles=0,localDeletionRequests=0,localAdditionRequests=0,maxDeletionRow=0,maxAdditionRow=0,maxRequestDepth=0,paddedComparisons=0,readerOccurrences=0,nonidealOccurrences=0,deepIdeal=0,deepNonideal=0,deepAlwaysFail=0,cutoff31Misses=0,cutoff26Misses=0,seen=new Set(),affected=[],mutationWitness=null;
 const pop=n=>{let k=0;while(n){n&=n-1n;k++}return k};
 function testImage(eq,skipDeep){const es=eq.filter(e=>!(skipDeep&&e.h>10));let c=0n,cols=new Map();for(let i=0;i<es.length;i++){const e=es[i],bit=1n<<BigInt(i);if(e.rhs)c|=bit;for(let key of e.vars)cols.set(key,(cols.get(key)||0n)^bit)}
 // Enumerate the affine image by adding every actual variable column, deduplicating immediately.
 let image=new Set([c]);for(const col of cols.values()){for(const x of Array.from(image))image.add(x^col);A(image.size<=65536,"image size")}
 let min=Infinity,small=0;for(let x of image){let w=pop(x);min=Math.min(min,w);if(w<=2)small++}return {minimumFailures:min,syndromeCount:image.size,atMostTwo:small,variables:cols.size}}
 function visit(p,delta){profiles++;const a=local(p),dual=Array.from({length:32},(_,i)=>32-i).filter(t=>!p.includes(t)).map(t=>33-t),b=local(dual);
 A(dual.reduce((s,t,i)=>s+t-i-1,0)===delta&&p[9]<=14,"profile bound");
 localDeletionRequests+=a.del.length;localAdditionRequests+=a.add.length;
 for(const [d,e,h,j] of a.del){maxDeletionRow=Math.max(maxDeletionRow,e);maxRequestDepth=Math.max(maxRequestDepth,h);A(j<h,"deletion depths")}
 for(const [x,d,j,h] of a.add){maxAdditionRow=Math.max(maxAdditionRow,d);maxRequestDepth=Math.max(maxRequestDepth,h);A(j<h&&d<=29,"addition depths")}
 for(const u of [0,1,5]){const full=Array.from({length:u},(_,i)=>i+1).concat(p.map(t=>t+u));const z=requests(full,u+47);for(const kind of ["del","add"]){const q=z[kind].map(([d,e,h,j])=>[d-u,e-u,h,j]);A(JSON.stringify(q)===JSON.stringify(a[kind]),"padding "+u+" "+kind)}paddedComparisons++}
 for(const [mode,legs] of [["same",[[p,a.del,true],[p,a.add,false]]],["upper",[[p,a.del,true],[dual,b.del,true]]],["lower",[[p,a.add,false],[dual,b.add,false]]]]){
 let eq=[],deep=[];
 for(let leg=0;leg<2;leg++){let [pr,list,del]=legs[leg];for(const q of list){const [x,y,h0,j0]=q,e=del?y:x,j=del?j0:h0,h=del?h0:j0,k=[mode,leg,mask(pr)+(del?-1:1)*2**(e-1)].join(","),v=readers.get(k);
 A(v,"missing reader "+k);seen.add(k);readerOccurrences++;
 if(del&&e===32){cutoff31Misses++;if(!mutationWitness)mutationWitness={profile:p,mode,leg,request:q,reader:v}}
 if(!del&&y>26)cutoff26Misses++;
 A(del||v.every(t=>t===e||pr.includes(t)),"invalid lower canonical index");
 const ideal=v.length===1&&v[0]===e;
 if(ideal){if(h>10)deepIdeal++;continue}
 nonidealOccurrences++;let vars=[],rhs=1;
 for(const t of v){if(t===e){rhs^=1;continue}let r=del?e:t,f=del?t:e;if(del&&pr.includes(t))continue;if(r>=f)continue;if(leg&&mode!=="same")[r,f]=[33-f,33-r];vars.push(r+","+f)}
 const z={leg,j,h,rhs,vars,reader:v,key:k};
 eq.push(z);if(h>10){deepNonideal++;if(rhs===1&&!vars.length)deepAlwaysFail++;deep.push(z)}
 }}
 if(deep.length){const exact=testImage(eq,false),bad=testImage(eq,true);A(exact.atMostTwo===0,"deep syndrome actually credited");affected.push({profile:p,mode,deep,constantFailures:eq.filter(e=>e.rhs&&!e.vars.length).length,actual:exact,dropDepth11Mutation:bad})}
 }
 }
 function gen(p,last,delta){if(p.length===16){visit(p,delta);return}for(let z=last;z<=16&&delta+(16-p.length)*z<=30;z++)gen(p.concat(p.length+1+z),z,delta+z)}gen([],0,0);
 A(seen.size===readers.size,"unreferenced reader");let histBins=0,maxCreditedDepth=0;for(const hh of Object.values(hist.histograms)){for(const [k,w] of Object.entries(hh)){A(BigInt(w)>0n,"zero bin");histBins++;for(const z of k?k.split(";"):[])maxCreditedDepth=Math.max(maxCreditedDepth,+z.split(",")[2])}}
 A(histBins===1927&&maxCreditedDepth<=10,"credited depth");
 return {matchingRows,profiles,localDeletionRequests,localAdditionRequests,maxDeletionRow,maxAdditionRow,maxRequestDepth,paddedComparisons,readerRows:readers.size,readerOccurrences,nonidealOccurrences,twoRowReaders,maxRead,deepIdeal,deepNonideal,deepAlwaysFail,affectedProfileModes:affected.length,affected,creditedBins:histBins,maxCreditedDepth,cutoff31Misses,cutoff26Misses,mutationWitness,scope:"Exact request and reader coverage of pinned mirror; affine image enumeration only for depth-11 exceptions; no native receipt or full source archive authentication."}
}
const fs=require("fs"),crypto=require("crypto");
function pinned(p,b){let raw=fs.readFileSync(p);let got=crypto.createHash("sha1").update("blob "+raw.length+"\0").update(raw).digest("hex");if(got!==b)throw Error("blob mismatch "+p);return raw.toString("utf8")}
const h=fs.readFileSync(process.argv[4]);const raw=h[h.length-1]===10?h.subarray(0,h.length-1):h;const hb=crypto.createHash("sha1").update("blob "+raw.length+"\0").update(raw).digest("hex");if(hb!=="997f842a207420570ceae3cc4d907198942e27a2")throw Error("histogram hash");console.log(JSON.stringify(audit(pinned(process.argv[2],"a433193c06f45de389e13a50a155a2d18e3e4adc"),pinned(process.argv[3],"5ac14565bbb83c857a56df1f42d30599a97d2e69"),JSON.parse(h)),null,2));
