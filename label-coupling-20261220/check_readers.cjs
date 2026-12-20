"use strict";
function check(t) {
  const k=8,n=16,bit=i=>1<<i,has=(v,i)=>(v>>>i)&1,lo=v=>31-Math.clz32(v&-v), range=m=>Array.from({length:m},(_,i)=>i);
  function basis(cs) { const bs=[];for(let v of cs){for(const u of bs)if(has(v,lo(u)))v^=u;if(!v)throw Error("dependent");const p=lo(v);for(let i=0;i<bs.length;i++)if(has(bs[i],p))bs[i]^=v;bs.push(v);bs.sort((a,b)=>lo(a)-lo(b));}return bs; }
  function read(cs,h) { const bs=basis(cs),P=bs.map(lo);let v=h;for(const u of bs)if(has(v,lo(u)))v^=u;if(!v)throw Error("zero residual");const d=lo(v);let ell=bit(d);for(const u of bs)if(has(u,d))ell|=bit(lo(u));return {P,d,v,ell}; }
  function label(r,star) {const [side,mask,arms]=t.stars[star],start=r.P[r.P.length-5]+1,tail=r.P.slice(-4);const p=tail.reduce((s,q)=>s|bit(q-start),0),d=r.d-start;if(mask!==p+(side?bit(d):0)||!arms.includes(d))throw Error("wrong pinned star");return arms.map(q=>has(side?r.ell:r.v,q+start)).join("");}
  const cases=[["R",k-4,k-3,18],["R",k-3,k-2,16],["R",k-2,k+1,1],["L",k-2,k-1,18],["L",k-1,k,64],["L",k,k+3,69]];
  const results=[];let controlR18=false,controlL18=false,controlR1=false;
  function test(x,y,mode,a,b,star) {
    const sx=mode==="R"?x.P.length:y.P.length;
    const sign=r=>star===18?has(r.v,r.d+1)^has(r.ell,r.d-1):star===16?has(r.v,sx):star===1?has(r.v,sx+3):star===64?has(r.ell,sx-2):has(r.ell,sx-1);
    if((sign(x)^sign(y))!==1)throw Error("sign did not flip");
    if(mode==="R"&&(x.d!==a||y.d!==a||x.ell!==y.ell||lo(x.v^y.v)!==b))throw Error("R quotient");
    if(mode==="L"&&(x.d!==b||y.d!==b||x.v!==y.v||!has(x.ell^y.ell,a)))throw Error("L quotient");
    const lx=label(x,star),ly=label(y,star);
    if(star===1&&(lx!=="10"||ly!=="10"))throw Error("active R label");
    if((star===64||star===69)&&(lx!=="01"||ly!=="01"))throw Error("active L label");
    if(star===18&&mode==="R")controlR18 ||= has(x.ell,x.d-1)===has(y.ell,y.d-1);
    if(star===18&&mode==="L")controlL18 ||= has(x.v,x.d+1)===has(y.v,y.d+1);
  }
  for(const [mode,a,b,star] of cases) {
    let count=0;
    const P=mode==="R"?[...range(k-1),k+1]:[...range(k-2),k+1,k+4];
    if(mode==="R") {
      const Q=P.filter(q=>q!==a&&q!==b),params=Q.flatMap(q=>[a,b].filter(p=>q<p).map(p=>[q,p]));
      // Exhaust all echelon-coordinate choices of the common codimension-two subspace, with A canonical.
      for(let m=0;m<2**params.length;m++) {const C=Q.map(q=>params.reduce((v,[j,p],i)=>j===q&&has(m,i)?v^bit(p):v,bit(q)));const x=bit(a),y=x^bit(b);test(read(C,x),read(C,y),mode,a,b,star);count++;}
      // Exhaust allowed coefficients in the only additional row used by active-star readout, with C canonical.
      const free=P.filter(p=>p<k-1&&p!==k-2);
      for(let m=0;m<2**free.length;m++) {const u=p=>bit(p)^(free.includes(p)&&has(m,free.indexOf(p))?bit(k-1):0);const C=Q.map(u),x=u(a),y=x^u(b);test(read(C,x),read(C,y),mode,a,b,star);count++;}
      if(star===1){const C=Q.map(bit),x=bit(a)|bit(k-1);controlR1=label(read(C,x),star)==="11";}
    } else {
      const non=range(n).filter(p=>!P.includes(p)),afterA=non.filter(p=>p>a),afterB=non.filter(p=>p>b),tail=(ps,m)=>ps.reduce((v,p,i)=>has(m,i)?v|bit(p):v,0);
      // Exhaust all normalized residual columns at this width. Add deterministic nontrivial free coefficients to A.
      for(let i=0;i<2**afterA.length;i++)for(let j=0;j<2**afterB.length;j++){
        const x=bit(a)|tail(afterA,i),z=bit(b)|tail(afterB,j),y=x^z;
        const A=P.map((p,h)=>bit(p)|non.filter(q=>q>p&&((i*17+j*31+h*7+q*13)%5===0)).reduce((u,q)=>u|bit(q),0));
        test(read([...A,x],y),read([...A,y],x),mode,a,b,star);count++;
      }
    }
    results.push({mode,a:a-k,b:b-k,star,checked:count});
  }
  if(!controlR18||!controlL18||!controlR1)throw Error("negative control not detected");
  return {width:n,k,scope:"normalized reader checks; full universal proof separately; not physical cap or native receipt",results,total:results.reduce((s,x)=>s+x.checked,0),controls:{R18_ell_only_fails:controlR18,L18_v_only_fails:controlL18,R1_omit_extra_zero_fails:controlR1}};
}
const fs=require("fs"),crypto=require("crypto");const raw=fs.readFileSync(process.argv[2]);if(crypto.createHash("sha256").update(raw).digest("hex")!=="d16da24a2cca4162cc6371b3d47009007a584d21e3bf7f8b7e1f9d9999afee8f")throw Error("source digest");console.log(JSON.stringify(check(JSON.parse(raw)),null,2));
