function reconstruct(matching,patch){
 const assert=(v,m)=>{if(!v)throw Error(m)},bits=x=>Array.from({length:15},(_,i)=>i+1).filter(i=>x&(1<<(i-1))),count=x=>bits(x).length,old=new Map;
 for(const l of matching.trim().split("\n").slice(1)){let [r,w,h,t]=l.split("\t");if(+r===7&&+w===15)old.set(parseInt(h,16),+t)}
 function apply(diff){let n=new Map(old),seen=new Set;for(let [s,b,t] of diff){let h=parseInt(s,16);assert(!seen.has(h)&&count(h)===7&&(old.get(h)||0)===b&&t>=0&&t<=15,"patch mismatch");seen.add(h);if(t)n.set(h,t);else n.delete(h)}return n}
 const diff=patch.edits.map(([s,t])=>[s,old.get(parseInt(s,16))||0,t]);let newer=apply(diff);
 function graph(M){let upp=new Set,adj=new Map,edges=0,paths=0;for(let [h,t] of M){let u=h|(1<<(t-1));assert(count(h)<=7&&t>=1&&t<=15&&u!==h&&!upp.has(u),"invalid upper");upp.add(u);let g=bits(u).map(j=>u^(1<<(j-1))).filter(v=>v!==h&&M.has(v));adj.set(h,g);edges+=g.length}
 for(let [h,aa] of adj)for(let k of aa)for(let l of adj.get(k)){paths++;assert(!adj.get(l).includes(h),"directed triangle")}return{count:M.size,edges,paths}}
 let go=graph(old),gn=graph(newer);
 function weights(M){let S=0n,W=Array(16).fill(0n);for(let [h,t] of M){let H=bits(h),k=H.length;if(k!==7)continue;let ds=H.reduce((z,x,i)=>z+x-i-1,0),v=t-H.filter(x=>x<t).length;let u=[...H,t].sort((a,b)=>a-b),idx=u.indexOf(t),mult=255n;for(let j=0;j<k;j++)mult*=BigInt((1<<(7-j))-1);let e=128-u.reduce((s,x)=>s+x,0)+idx-8;assert(e>=0,"weight exp");S+=mult<<BigInt(e);for(let m=Math.max(...u);m<=15;m++)W[m]+=1n<<BigInt(176-ds-v)}return{S,W}}
 let wo=weights(old),wn=weights(newer);assert(wo.S===BigInt(patch.before.rank)&&wn.S===BigInt(patch.after.rank),"coefficient numerator");
 let W_delta=Array.from({length:9},(_,i)=>i+7).map(m=>({m,old:String(wo.W[m]),new:String(wn.W[m]),delta:String(wn.W[m]-wo.W[m])}));assert(W_delta.every(x=>BigInt(x.delta)>=0n),'negative suffix');
 function tau(P,M){let u=P[P.length-8]||0,h=0;for(let x of P)if(x>u&&x<=u+15)h|=1<<(x-u-1);let t=M.get(h);return t?u+t:0}
 function req(P,M){let del=[],add=[];for(let e of P){let Q=P.filter(x=>x!==e);let dd=Q.filter(d=>d<e&&tau(Q.filter(x=>x!==d),M)===d);assert(dd.length<=1,"duplicate request");if(dd.length)del.push([e,dd[0]])}for(let a=1;a<=Math.max(...P)+15;a++)if(!P.includes(a)){let d=tau([...P,a].sort((x,y)=>x-y),M);if(d>a)add.push([a,d])}return{del,add}}
 let affected=[],n=0,do_=0,dn=0,ao=0,an=0;
 function visit(P){n++;let a=req(P,old),b=req(P,newer);do_+=a.del.length;dn+=b.del.length;ao+=a.add.length;an+=b.add.length;if(JSON.stringify(a)!==JSON.stringify(b))affected.push({tag:"central",P,old:a,new:b})}
 function gen(P,prev,rem){let i=P.length;if(i===16){visit(P);return}for(let j=prev;j<=16&&j<=rem;j++)gen([...P,i+1+j],j,rem-j)}
 gen([],0,30);assert(n===26103&&affected.length===242&&gn.count===15839,"profile coverage");
 for(let k=9;k<=16;k++){let P=Array.from({length:k},(_,i)=>i+1);assert(JSON.stringify(req(P,old))===JSON.stringify(req(P,newer)),"contiguous profile change")}
 let controls=0;try{let z=diff.map(x=>[...x]);z[0][1]^=1;apply(z)}catch(e){controls++}try{let z=new Map(newer),bad=[...z.keys()].find(x=>x!==0);z.set(bad,bits(bad)[0]);graph(z)}catch(e){controls++}assert(controls===2,"controls");
 return{oldGraph:go,newGraph:gn,oldRank7:String(wo.S),newRank7:String(wn.S),suffixChecks:W_delta.length,centralProfiles:n,changed:affected.length,oldDeletion:do_,newDeletion:dn,oldAddition:ao,newAddition:an,contiguous:8,controls,affected,W_delta,scope:"exact matching and full source-bound affected-profile enumeration; corrected transfer for rank-seven patch only"}
} 
module.exports=reconstruct;
