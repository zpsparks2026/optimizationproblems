'use strict';
function engine(inherited,weak){
 const D=500000000n,DN=Number(D),U0=6032359920,ts=[8624,870,900,950,970,990,995,1000];
 const ck=(x,s)=>{if(!x)throw Error(s)},safe=x=>{ck(Number.isSafeInteger(x),"integer overflow");return x};
 const min=(a,b)=>a<b?a:b;
 function row(c,cs,pen){
  ck(cs.every(x=>Number.isSafeInteger(x)&&x>=0),"harmonic coefficients");
  const U=safe(172*(100000000+42*c+cs.reduce((a,b)=>a+b,0))),w=Array(8).fill(0);
  for(let [t,v]of pen){ck(ts.includes(t)&&Number.isSafeInteger(v)&&v>=0,"bad weight");w[ts.indexOf(t)]+=safe(v*5)}
  ck(safe(U+43*w.reduce((a,b)=>a+b,0))<Number.MAX_SAFE_INTEGER,"row overflow");
  return {U,w,terms:w.map((x,i)=>[i,x]).filter(x=>x[1])}
 }
 const cum=[3500000,8200000,25000000,36500000,52000000,52000000,61600000];
 const old=[row(-10458050,[47777360,138146190,112670130,61056830,14659450],cum.map((x,i)=>[ts[i+1],x-(i?cum[i-1]:0)])),...inherited.single.map(r=>row(r[2],r.slice(4),[[r[0],r[3]]])),...inherited.joint.map(r=>row(r[4],r.slice(7),[[r[0],r[5]],[r[1],r[6]]]))];
 const newer=weak.rows.map(r=>row(r[0],r.slice(1,12),[[8624,r[12]],[870,r[13]],[990,r[14]]]));
 ck(old.length===51&&newer.length===36&&old[0].U===U0&&weak.den===100000000,"row normalization");
 ck(old.some(r=>r.w[5]>0&&r.U<20*r.w[5]),"C bound");
 function cap(rows,c){let v=U0;for(let r of rows){let x=r.U;for(let [i,w]of r.terms)x-=w*c[i];v=min(v,x)}return v}
 function graph(N,visit){
  function rec(i,left,a){if(i===5){if(left%5)return;let v=[...a,left/5],K=v[1]+2*v[2]+3*v[3]+4*v[4],W=v[2]+2*v[3]+3*v[4],T=v[3]+2*v[4];for(let B=0;B<=v[1];B++)visit(K,B,W,T);return}for(let j=0;i*j<=left;j++)rec(i+1,left-i*j,[...a,j])}rec(1,N,[])
 }
 function types(B,visit){function rec(i,left,a){if(i===6){visit([...a,left]);return}for(let j=0;j<=left;j++)rec(i+1,left-j,[...a,j])}rec(0,B,[])}
 function mm(m){let v=[...m];for(let i=0;i<7;i++)for(let j=i;j<7;j++)v.push(m[i]*m[j]);return v}
 const dot=(a,b)=>{let z=0n;for(let i=0;i<a.length;i++)z+=BigInt(a[i])*b[i];return z};
 function bestQuadratic(c,a,b,l,u){
  let L=BigInt(l),U=BigInt(u);
  const f=x=>({n:c*D*D+a*x*x+b*x*D,d:D*D,Qn:x,Qd:D});
  let x=f(L),y=f(U);if(y.n<x.n)x=y;
  if(a>0n&&2n*a*L<=-b*D&&-b*D<=2n*a*U){
   y={n:4n*a*c-b*b,d:4n*a,Qn:-b,Qd:2n*a};
   if(y.n*x.d<x.n*y.d)x=y
  }return x
 }
 function price(beta,branch,coarse=false,N=43,synthetic=false){
  ck(beta.length===65&&beta.every(v=>typeof v==="bigint"||Number.isSafeInteger(v)||typeof v==="string"&&/^-?\d+$/.test(v)),"65 exact integer coefficients required");
  beta=beta.map(BigInt);let {l,u,cl,ch}=branch;
  ck([l,u,cl,ch].every(Number.isSafeInteger)&&0<=l&&l<=u&&0<=cl&&cl<=ch&&ch<=21,"branch");
  ck(N===43||synthetic,"43-point cap only");
  const map=Array.from({length:Math.floor(N/2)+1},()=>new Map());
  graph(N,(K,B,W,T)=>{let z=BigInt(W)*beta[2]+BigInt(T)*beta[3],o=map[B].get(K);if(!o||z<o.z)map[B].set(K,{z,W,T})});
  let best=null,visited=0,empty=0;
  for(let B=0;B<map.length;B++){
   const grid=map[B], bB=BigInt(B), coarseCaps=new Map();
   for(let K of grid.keys())for(let C=cl;C<=Math.min(ch,B,19);C++){let cnt=[K,B,C,C,C,C,0,0];coarseCaps.set(`${K},${C}`,{a:synthetic?U0:cap(old,cnt),b:synthetic?U0:cap(newer,cnt)})}
   types(B,m=>{
    const C=m[4]+m[5]+m[6];if(C<cl||C>ch||C>19)return;
    let cnt=[0,B];for(let i=0;i<6;i++)cnt.push(cnt.at(-1)-m[i]);
    const fc=coarse||synthetic?U0:cap(old,cnt),t=dot(mm(m),beta.slice(16,51)),km=dot(m,beta.slice(51,58)),qm=dot(m,beta.slice(58,65)),cb=BigInt(C);
    for(let [K,{z,W,T}]of grid){
     const p=coarseCaps.get(`${K},${C}`),v=Math.min(u,p.b,coarse?p.a:fc);
     if(v<l){empty++;continue}visited++;
     let k=BigInt(K),c=z+t+k*km+dot([K,B,0,0,K*K,K*B,B*B,C,K*C,B*C,C*C],beta.slice(0,11)),b=beta[11]+k*beta[13]+bB*beta[14]+cb*beta[15]+qm;
     let a=beta[12],x=bestQuadratic(c,a,b,l,v);
     if(!best||x.n*best.d<best.n*x.d)best={...x,K,B,W,T,m:[...m],upper:v,C}
    }
   })
  }
  return {visited,empty,best}
 }
 // Linear directional check using actual exact-antipodal penalty certificate, not a global separating dual.
 // All scores are scaled by D; safe integer arithmetic as in the cap rows.
 function linearCheck(){
  let selected=old.filter(r=>r.w[7]>0).sort((a,b)=>b.w[7]-a.w[7])[0];ck(!!selected,"missing exact-antipodal cut");
  let branches=Array.from({length:6},()=>({old:null,full:null})),ks=Array.from({length:22},()=>new Set());
  graph(43,(K,B)=>ks[B].add(K));
  for(let B=0;B<22;B++){
   let tab=new Map();for(let K of ks[B])for(let C=0;C<=Math.min(19,B);C++){let c=[K,B,C,C,C,C,0,0];tab.set(`${K},${C}`,{a:cap(old,c),b:cap(newer,c)})}
   types(B,m=>{
    let C=m[4]+m[5]+m[6];if(C>19)return;
    let cnt=[0,B];for(let i=0;i<6;i++)cnt.push(cnt.at(-1)-m[i]);
    let f=cap(old,cnt),pen=selected.terms.reduce((a,[i,w])=>a+w*cnt[i],0);
    for(let K of ks[B]){
     const p=tab.get(`${K},${C}`),o=min(p.a,p.b),v=min(f,p.b);
     for(let j=0;j<3;j++){
      let l=[0,4*DN,9*DN][j],u=[4*DN,9*DN,U0][j],a=min(u,o),b=min(u,v),r=branches[2*j+(C>=6?1:0)];
      if(a>=l&&(!r.old||a+pen>r.old.score))r.old={score:a+pen,K,B,C,m:[...m],upper:a};
      if(b>=l&&(!r.full||b+pen>r.full.score))r.full={score:b+pen,K,B,C,m:[...m],upper:b};
     }
    }
   })
  }
  ck(branches.every(r=>!r.full||r.full.score<=selected.U),"actual cut violated");
  ck(branches.some(r=>r.old&&r.old.score>selected.U),"negative control no violation");
  return {selected,branches:branches.map(r=>({...r,improvement:r.full&&r.old?r.old.score-r.full.score:null}))}
 }
 return {price,bestQuadratic,linearCheck,D,graph,types,rows:[...old,...newer]}
}
module.exports=engine;
if(require.main===module)console.log(JSON.stringify(engine(require('./inherited_coefficients.json'),require('./weak_coefficients.json')).linearCheck(),null,2));
