'use strict';
function project(own,sources,seam){
 const need=(c,m)=>{if(!c)throw Error(m)};
 const pairKeys=["0,0","0,1","1,1"],tripleKeys=["0,0,0","0,0,1","0,1,1","1,1,1"];
 const q=s=>{let [a,b="1"]=String(s).split("/");a=BigInt(a);b=BigInt(b);if(b<=0n)throw Error("denominator");return [a,b]};
 const cmp=(a,b)=>{a=q(a);b=q(b);let n=a[0]*b[1]-b[0]*a[1];return n<0n?-1:n>0n?1:0};
 const panel=x=>{let band=x.band||x.domain;need(Array.isArray(band)&&band.length===2&&cmp(band[0],band[1])<0,"band");need(pairKeys.includes(x.key.join()),"pair key");need(typeof x.status==="string","status");return {key:x.key,band,extra:x.extra,status:x.status}};
 need(own.claims.length===7&&new Set(own.claims.map(x=>x.kind+":"+x.key.join())).size===7,"floor count");
 for(let x of own.claims)need((x.kind==="pair"?pairKeys:x.kind==="triple"?tripleKeys:[]).includes(x.key.join())&&cmp(x.lower,"0")>0,"floor kind");
 let panels=sources.map((x,i)=>(i===0?x.panels:x.rows).map(panel));
 let slabs=seam.slabs.map(panel);
 return {input:{claims:own.claims,panels},seam:{slabs}};
}
module.exports=project;
