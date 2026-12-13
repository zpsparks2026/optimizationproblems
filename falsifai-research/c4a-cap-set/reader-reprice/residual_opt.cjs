function improve(readers,matching,transfer,optimized,maxSubset=3){
 const fail=(x,m)=>{if(!x)throw Error(m)};
 const mask=P=>P.reduce((s,x)=>s|(1n<<BigInt(x-1)),0n).toString(16), star=P=>Array.from({length:32},(_,i)=>i+1).filter(i=>!P.includes(33-i)), delta=P=>P.reduce((s,x,i)=>s+x-i-1,0);
 const tabs=new Map;for(const l of readers.trim().split("\n").slice(1)){let [m,k,p,rr]=l.split("\t");tabs.set(`${m}:${k}:${p}`,rr.split(/[,\s]+/).map(Number));}
 const M=new Map;for(const l of matching.trim().split("\n").slice(1)){let [r,w,h,t]=l.split("\t");if(+r===7&&+w===15)M.set(parseInt(h,16),+t)}
 function tau(P){let u=P[P.length-8]||0, h=0;for(const x of P)if(x>u&&x<=u+15)h|=1<<(x-u-1);let t=M.get(h);return t?u+t:0}
 function requests(P){let del=[],add=[];for(let e of P){let Q=P.filter(x=>x!==e);let dd=Q.filter(d=>d<e&&tau(Q.filter(x=>x!==d))===d);fail(dd.length<=1,"duplicate");if(dd.length)del.push([e,dd[0]])}for(let a=1;a<=Math.max(...P)+15;a++)if(!P.includes(a)){let d=tau([...P,a].sort((x,y)=>x-y));if(d>a)add.push([a,d])}return{del,add}}
 const affected=new Map(transfer.affected.map(x=>[mask(x.P),x]));let full=new Map;for(const x of affected.values()){full.set(mask(x.P),x.P);let P=star(x.P);full.set(mask(P),P);fail(delta(P)===delta(x.P),"star delta")}
 const cache=new Map;
 for(const P of full.values()){let x=affected.get(mask(P));let old=requests(P);if(x)fail(JSON.stringify(old)===JSON.stringify(x.old),"old request mismatch "+mask(P));cache.set(mask(P),x||{P,old,new:old})}
 function get(P,mode,which){let ps=[P,mode==="same"?P:star(P)];return ps.flatMap((Q,leg)=>{let type=mode==="upper"?"del":mode==="lower"?"add":leg===0?"del":"add";let req=cache.get(mask(Q))[which][type];return req.map(([e,d])=>{let R=type==="del"?Q.filter(x=>x!==e):[...Q,e].sort((a,b)=>a-b);return{Q,e,d,type,leg,key:`${mode}:${leg}:${mask(R)}`,reverse:leg===1&&mode!=="same"}})})}
 let report={affected:affected.size,reflectionClosure:full.size,sourceReaders:tabs.size,modes:{}};
 for(const mode of ["same","upper","lower"]){
   let newKeys=new Map;for(const P of full.values())for(const x of get(P,mode,"new"))if(!tabs.has(x.key)){let a=newKeys.get(x.key)||new Map;a.set(x.e,(a.get(x.e)||0n)+(1n<<BigInt(30-delta(P))));newKeys.set(x.key,a)}
   let added=new Map;for(const [k,v] of newKeys)added.set(k,[[...v.entries()].sort((a,b)=>a[1]>b[1]?-1:a[1]<b[1]?1:a[0]-b[0])[0][0]]);
   for(const [k,rr] of optimized.modes[mode].optimization.readerAssignments)added.set(k,rr);
   function hist(P,which){
     const req=get(P,mode,which),variables=new Map,eq=[],depths=[];
     for(const x of req){let rows=tabs.get(x.key)||added.get(x.key);fail(!!rows,"no reader "+x.key);let constant=1,vs=0n;
      for(let r of rows){if(r===x.e){constant^=1;continue}let p,f;if(x.type==="del"){p=x.e;f=r;if(x.Q.includes(f)||f<p)continue;}else{p=r;f=x.e;if(!x.Q.includes(p)||p>f)continue;}if(x.reverse)[p,f]=[33-f,33-p];let v=`${p},${f}`;if(!variables.has(v))variables.set(v,variables.size);vs^=1n<<BigInt(variables.get(v));}
      if(vs===0n&&constant===0)continue;
      let j,l;if(x.type==="del"){j=1+x.Q.filter(t=>t>x.e).length;l=1+x.Q.filter(t=>t>x.d).length}else{j=x.e-x.Q.filter(t=>t<x.e).length;l=x.d-x.Q.filter(t=>t<x.d).length}
      fail(l>j&&j>0,`depth ${j} ${l}`);eq.push([vs,constant]);depths.push(`${x.leg},${j},${l}`)
     }
     let columns=Array(variables.size).fill(0n),rhs=0n;for(let i=0;i<eq.length;i++){let [v,k]=eq[i],q=1n<<BigInt(i);if(k)rhs|=q;for(let j=0;j<variables.size;j++)if(v&(1n<<BigInt(j)))columns[j]|=q;}
     let basis=new Map;function reduce(x){while(x){let j=x.toString(2).length-1;if(!basis.has(j))break;x^=basis.get(j)}return x}
     for(let col of columns){col=reduce(col);if(col)basis.set(col.toString(2).length-1,col)}
     let wt=1n<<BigInt(80-delta(P)-basis.size),out=new Map;function put(s,key){if(reduce(rhs^s)===0n)out.set(key,(out.get(key)||0n)+wt)}
     put(0n,"");for(let i=0;i<eq.length;i++){put(1n<<BigInt(i),depths[i]);for(let j=i+1;j<eq.length;j++)put((1n<<BigInt(i))|(1n<<BigInt(j)),[depths[i],depths[j]].sort().join(";"))}return out
   }
   const D=1n<<176n,p2=n=>1n<<BigInt(n),max=(a,b)=>a>b?a:b;
   const qcache=new Map;function choose(n,k){let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z}
   function q(n,keys){if(!keys.length)return D;let id=n+":"+keys.map(x=>x.join(",")).sort().join(";");if(qcache.has(id))return qcache.get(id);let H=Math.max(...keys.map(x=>x[1])),out=(1<<H)-keys.reduce((s,[j,l])=>s+(1<<(H-j)),0),coeff=new Map([[out,1n]]);
   for(let [j,l] of keys){let m=1<<(l-j-1),step=1<<(H-l),next=new Map;for(let v=0;v<=m;v++){let f=choose(m,v)*p2(v);if((m-v)%2)f=-f;for(let [a,c] of coeff){let z=a+v*step;next.set(z,(next.get(z)||0n)+c*f)}}coeff=next}
   let good=0n;for(let [a,c] of coeff)good+=c*BigInt(a)**BigInt(n);let R=1n;for(let i=0;i<H;i++)R*=p2(n)-p2(i);let z=max(0n,(good-p2(H*n)+R)*D/R);if(keys.length===2)z=max(z,q(n,[keys[0]])+q(n,[keys[1]])-D);qcache.set(id,z);return z}
   function weight(key,n){let legs=[[],[]];if(key)for(let x of key.split(";")){let [leg,j,l]=x.split(",").map(Number);legs[leg].push([j,l])}return q(n,legs[0])*q(n,legs[1])/D}
   let target=mode==="upper"?["upper:0:2751ff","upper:1:2751ff"]:mode==="lower"?["lower:0:7a27ff"]:[];
   let search=[];
   for(let key of target){let ps=[...full.values()].filter(P=>get(P,mode,"new").some(x=>x.key===key));let rs=get(ps[0],mode,"new").find(x=>x.key===key),mm=BigInt("0x"+key.split(":")[2]);
     let allowed=Array.from({length:32},(_,i)=>i+1).filter(r=>rs.type==="del"?!(mm&(1n<<BigInt(r-1))):!!(mm&(1n<<BigInt(r-1))));
     let best=added.get(key),prior=[...best],proposals=0;
     function score(){let z=0n,a=0n,b=0n;for(let P of ps){let H=hist(P,"new");z+=H.get("")||0n;for(let [k,v] of H){a+=v*weight(k,126);b+=v*weight(k,320)}}return[z,a,b]}
     let bestScore=score(),initial=[...bestScore];function better(a,b){if(a[0]!==b[0])return a[0]>b[0];if(a[1]!==b[1])return a[1]>b[1];return a[2]>b[2]}
     function scan(rr,i){if(rr.length){added.set(key,rr);let sc=score();proposals++;if(better(sc,bestScore)){best=[...rr];bestScore=sc}}if(rr.length===maxSubset)return;for(let j=i;j<allowed.length;j++)scan([...rr,allowed[j]],j+1)}
     scan([],0);added.set(key,best);search.push({key,profiles:ps.length,allowed:allowed.length,proposals,prior,best,initial:initial.map(String),final:bestScore.map(String)});
   }
   let diff=new Map,oldTotal=0n,newTotal=0n;for(const P of full.values()){for(const [k,v] of hist(P,"old")){diff.set(k,(diff.get(k)||0n)-v);oldTotal+=v}for(const [k,v] of hist(P,"new")){diff.set(k,(diff.get(k)||0n)+v);newTotal+=v}}
   let neg=0n,pos=0n;for(let [k,v] of diff)if(k&&v<0n)neg+=v;else if(k&&v>0n)pos+=v;
   report.modes[mode]={search,optimization:{readerAssignments:[...added]},newKeys:added.size,newKeyConflicts:[...newKeys.values()].filter(v=>v.size>1).length,zeroDelta:String(diff.get("")||0n),negativeMass:String(neg),positiveMass:String(pos),uniformLowerDelta:String((diff.get("")||0n)+neg),uniformUpperDelta:String((diff.get("")||0n)+pos),oldTotal:String(oldTotal),newTotal:String(newTotal),bins:[...diff].filter(x=>x[1]!==0n).sort().map(([k,v])=>[k,String(v)])}
 }
 return report
} 
module.exports=improve;
