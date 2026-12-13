function reprice(readers,matching,transfer){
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
   // New-key-only coordinate ascent; old readers are immutable.
   let touches=new Map;for(const P of full.values())for(const x of get(P,mode,"new"))if(added.has(x.key)){let q=touches.get(x.key)||new Map;q.set(mask(P),P);touches.set(x.key,q)}
   const score=(profiles)=>{let z=0n,w=0n;for(const P of profiles){let H=hist(P,"new");z+=H.get("")||0n;for(let [k,v] of H)if(k)w+=v;}return [z,w]};
   let better=(a,b)=>a[0]>b[0]||a[0]===b[0]&&a[1]>b[1];
   let initial=score(full.values()),steps=0,proposals=0,maxIdeals=0;
   for(let pass=0;pass<5;pass++){let moves=0;
     for(const [k,v] of newKeys){let rs=[...v.keys()].sort((a,b)=>a-b);maxIdeals=Math.max(maxIdeals,rs.length);let ps=[...touches.get(k).values()],best=added.get(k),bestScore=score(ps);
       let candidates=[];if(rs.length<=10){for(let m=1;m<(1<<rs.length);m++)candidates.push(rs.filter((r,i)=>m>>i&1))}else{candidates=rs.map(r=>[r]);for(let i=0;i<rs.length;i++)for(let j=i+1;j<rs.length;j++)candidates.push([rs[i],rs[j]])}
       let old=best;for(let rr of candidates){added.set(k,rr);let s=score(ps);proposals++;if(better(s,bestScore)){best=rr;bestScore=s}}
       added.set(k,best);if(JSON.stringify(old)!==JSON.stringify(best)){moves++;steps++}
     }if(!moves)break;
   }
   let opt={initialZero:String(initial[0]),finalZero:String(score(full.values())[0]),steps,proposals,maxIdeals,readerAssignments:[...added]};
   let diff=new Map,oldTotal=0n,newTotal=0n;for(const P of full.values()){for(const [k,v] of hist(P,"old")){diff.set(k,(diff.get(k)||0n)-v);oldTotal+=v}for(const [k,v] of hist(P,"new")){diff.set(k,(diff.get(k)||0n)+v);newTotal+=v}}
   let neg=0n,pos=0n;for(let [k,v] of diff)if(k&&v<0n)neg+=v;else if(k&&v>0n)pos+=v;
   report.modes[mode]={optimization:opt,newKeys:added.size,newKeyConflicts:[...newKeys.values()].filter(v=>v.size>1).length,zeroDelta:String(diff.get("")||0n),negativeMass:String(neg),positiveMass:String(pos),uniformLowerDelta:String((diff.get("")||0n)+neg),uniformUpperDelta:String((diff.get("")||0n)+pos),oldTotal:String(oldTotal),newTotal:String(newTotal),bins:[...diff].filter(x=>x[1]!==0n).sort().map(([k,v])=>[k,String(v)])}
 }
 return report
} 
module.exports=reprice;
