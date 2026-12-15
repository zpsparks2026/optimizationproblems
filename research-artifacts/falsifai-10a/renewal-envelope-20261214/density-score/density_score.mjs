// Exact outward integer interval density-score verifier. No upstream source bytes embedded.
import fs from 'node:fs';
import crypto from 'node:crypto';
function exactDensityScore(physical,tail,{split=1,start=1696,stop=2048,emitRows=true}={}){
  const S=1n<<80n, abs=x=>x<0n?-x:x, min=(...x)=>x.reduce((a,b)=>a<b?a:b),max=(...x)=>x.reduce((a,b)=>a>b?a:b);
  const fail=s=>{throw Error(s)}, fl=(a,b)=>{if(b<=0n)fail("nonpositive divisor");return a<0n?-((-a+b-1n)/b):a/b},ce=(a,b)=>-fl(-a,b);
  const R=(a,b=1n)=>{if(b<0n){a=-a;b=-b}return [fl(a*S,b),ce(a*S,b)]}, A=(a,b)=>[a[0]+b[0],a[1]+b[1]],N=a=>[-a[1],-a[0]],D=(a,b)=>A(a,N(b));
  const K=(a,n,d=1n)=>{if(d<=0n)fail("scale denominator");if(n<0n)return N(K(a,-n,d));return [fl(a[0]*n,d),ce(a[1]*n,d)]};
  const M=(a,b)=>{if(a[0]===0n&&a[1]===0n||b[0]===0n&&b[1]===0n)return [0n,0n];let x=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return [fl(min(...x),S),ce(max(...x),S)]};
  const Q=a=>{let l=a[0]<=0n&&a[1]>=0n?0n:min(a[0]*a[0],a[1]*a[1]);let u=max(a[0]*a[0],a[1]*a[1]);return [fl(l,S),ce(u,S)]};
  const V=(a,b)=>{if(b[0]<=0n)fail("division crosses zero");return M(a,[fl(S*S,b[1]),ce(S*S,b[0])])};
  function isqrt(n){if(n<0n)fail("sqrt negative");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
  const sqrt=a=>{if(a[0]<0n)fail("sqrt interval negative");let l=isqrt(a[0]*S),u=isqrt(a[1]*S);return [l,u*u===a[1]*S?u:u+1n]};
  const U=a=>[a[0]-1n,a[1]+1n],I0=R(0n),I1=R(1n),Z=[I0,I0],O=[I1,I0];
  const ca=(a,b)=>[A(a[0],b[0]),A(a[1],b[1])],cn=a=>[N(a[0]),N(a[1])],cs=(a,n,d=1n)=>[K(a[0],n,d),K(a[1],n,d)],cm=(a,b)=>[D(M(a[0],b[0]),M(a[1],b[1])),A(M(a[0],b[1]),M(a[1],b[0]))],cscale=(a,b)=>[M(a[0],b),M(a[1],b)],cabs2=a=>A(Q(a[0]),Q(a[1])),cz=a=>a[0][0]===0n&&a[0][1]===0n&&a[1][0]===0n&&a[1][1]===0n;
  const cv=(a,b)=>{let den=cabs2(b);if(den[0]<=0n)fail("complex denominator crosses zero");let w=cm(a,[b[0],N(b[1])]);return [V(w[0],den),V(w[1],den)]};
  const rotate=(a,k)=>{switch((k%4+4)%4){case 0:return a;case 1:return [N(a[1]),a[0]];case 2:return cn(a);case 3:return [a[1],N(a[0])]}};
  function atanInv(m,n){let s=I0;for(let k=0;k<n;k++)s=A(s,R(k%2?-1n:1n,BigInt(2*k+1)*m**BigInt(2*k+1)));let e=R(1n,BigInt(2*n+1)*m**BigInt(2*n+1))[1];return [s[0]-e,s[1]+e]}
  const pi=D(K(atanInv(5n,40),16n),K(atanInv(239n,12),4n));
  if(pi[0]<=3n*S||pi[1]>=4n*S)fail("pi guard");
  function trig(n,u){const den=8192*split;let z=(n*(2*u+1))%(2*den),quadrant=Math.floor((2*z+den/2)/den),x=K(pi,BigInt(2*z-quadrant*den),BigInt(2*den)),x2=Q(x);
    if(x[0]<-S||x[1]>S)fail("trig reduction");
    let c=I1,s=x,tc=I1,ts=x;
    for(let j=1;j<16;j++){tc=K(M(tc,x2),-1n,BigInt((2*j-1)*2*j));ts=K(M(ts,x2),-1n,BigInt(2*j*(2*j+1)));c=A(c,tc);s=A(s,ts)}
    let v=rotate([U(c),U(s)],quadrant),rad=ce(pi[1]*BigInt(n),BigInt(den));
    return v.map(y=>[max(-S,y[0]-rad),min(S,y[1]+rad)]);
  }
  function parse(v){let p=String(v).split("/");if(p.length>2||!/^-?\d+$/.test(p[0])||p.length===2&&!/^\d+$/.test(p[1]))fail("invalid rational");let n=BigInt(p[0]),d=p.length===2?BigInt(p[1]):1n;if(d<=0n)fail("rational denominator");return [n,d]}
  if(physical.dimension!==4||Object.keys(physical.Q).length!==1||parse(physical.Q["1"])[0]!==-parse(physical.Q["1"])[1])fail("profile Q/dimension");
  const fac=[1n,1n,2n,6n,24n];
  const pj=Object.entries(physical.P).map(([k,v])=>{let n=Number(k),[p,d]=parse(v);if(!Number.isInteger(n)||n<1||n>181||n%2!==1)fail("P degree");return [n,Array.from({length:5},(_,j)=>R(p*BigInt(n)**BigInt(j),d*fac[j]))]}).filter(([,a])=>a[0][0]!==0n||a[0][1]!==0n);
  function pp(a,b){let out=[Z,Z,Z,Z,Z];for(let i=0;i<5;i++)if(!cz(a[i]))for(let j=0;j+i<5;j++)if(!cz(b[j]))out[i+j]=ca(out[i+j],cm(a[i],b[j]));return out}
  function powers(a){let p=[[O,Z,Z,Z,Z]];for(let n=1;n<=4;n++)p.push(pp(p[n-1],a));return p}
  function factor(z,sign,an,ad){
    let l=ca(O,cs(z[0],sign));if(l[0][0]<=0n)fail("nonpositive variance real part");
    let r=[Z,...z.slice(1).map(x=>cv(cs(x,sign),l))],g=[I0,V(l[1],l[0])],gm=[N(I1),g[1]];
    let pg=powers(r.map(x=>cm(x,g))),pu=powers(r.map(x=>cm(x,gm))),out=[];
    for(let n=0;n<=4;n++){
      let B=[O,Z,Z,Z,Z],bn=1n,bd=1n;
      for(let k=1;k<=4-n;k++){bn*=-(an+BigInt(n+k-1)*ad);bd*=ad*BigInt(k);let w=R(bn,bd);B=B.map((x,j)=>ca(x,cscale(pg[k][j],w)))}
      out.push(pp(pu[n],B));
    }
    return {l,out};
  }
  function weight(an,ad,n){let a=1n,b=1n;for(let j=0;j<n;j++){a*=an+BigInt(j)*ad;b*=ad*BigInt(j+1)}return R(a,b)}
  const wA=Array.from({length:5},(_,n)=>weight(1n,2n,n)),wB=Array.from({length:5},(_,n)=>weight(2n,1n,n));
  function pairs(f,g,w){let p=[];for(let n=0;n<=4;n++)for(let m=0;n+m<=4;m++)p.push({deg:n+m,poly:pp(f.out[n],g.out[m]),weight:M(w[n],w[m])});return p}
  function d0sq(l,m){return V(sqrt(M(cabs2(l),cabs2(m))),M(l[0],m[0]))}
  function score(u){
    let a=[Z,Z,Z,Z,Z];for(let [n,jets] of pj){let v=trig(n,u);for(let j=0;j<5;j++)a[j]=ca(a[j],cscale(v,jets[j]))}
    a=a.map((x,j)=>rotate(x,j));let v=trig(1,u),b=fac.map((f,j)=>cs(rotate(v,j),-1n,f));
    let fs=[factor(a,1n,1n,2n),factor(a,-1n,1n,2n),factor(b,1n,2n,1n),factor(b,-1n,2n,1n)];
    let aa=pairs(fs[0],fs[1],wA),bb=pairs(fs[2],fs[3],wB),sum=I0,count=0;
    for(let x of aa)for(let y of bb)if(x.deg+y.deg<=4){
      let c=Z;for(let k=x.deg;k<=4-y.deg;k++)c=ca(c,cm(x.poly[k],y.poly[4-k]));
      sum=A(sum,M(cabs2(c),M(x.weight,y.weight)));count++;
    }
    if(count!==70)fail("multi-index count");
    let da=d0sq(fs[0].l,fs[1].l),db=d0sq(fs[2].l,fs[3].l);
    return K(M(M(M(Q(pi),da),Q(Q(db))),sum),144n)[1];
  }
  if(!Number.isInteger(split)||split<1||split>16||!Number.isInteger(start)||!Number.isInteger(stop)||start<0||stop>2048||start>=stop)fail("coverage arguments");
  if(tail.panels!==2048||tail.intervals.length!==2048||tail.intervals.some((x,i)=>x.interval!==i))fail("panel coverage");
  function oldSq(row){let {m,r,e}=row.fourth_derivative_upper;let a=BigInt(m),b=BigInt(r);if(a<0n||b<0n||!Number.isInteger(e)||Math.abs(e)>1000)fail("invalid parent bound");let x=a+b;return e>=0?x*x*10n**BigInt(2*e)*S:ce(x*x*S,10n**BigInt(-2*e))}
  let oldNear=0n,oldFar=0n;for(let i=0;i<2048;i++){let v=oldSq(tail.intervals[i]);if(i>=start&&i<stop)oldFar+=v;else oldNear+=v}
  let total=0n,maxPoint=0n,rows=[];
  for(let i=start;i<stop;i++){
    let e=0n,m=0n;for(let j=0;j<split;j++){let u=score(i*split+j);if(u<0n)fail("negative score upper");e+=u;m=max(m,u)}
    total+=e;maxPoint=max(maxPoint,m);if(emitRows)rows.push({panel:i,mean_square_upper_fixed:ce(e,BigInt(split)).toString(),point_upper_ceil:ce(sqrt([m,m])[1],S).toString()});
  }
  let oldNearMean=ce(oldNear,2048n),oldFarMean=ce(oldFar,2048n),newFarMean=ce(total,BigInt(2048*split)),combined=ce(oldNear*BigInt(split)+total,BigInt(2048*split));
  let dec=(x,d=12)=>{let scale=10n**BigInt(d),a=ce(x*scale,S),v=a.toString().padStart(d+1,"0");return v.slice(0,-d)+"."+v.slice(-d)};
  return {status:"EXACT_INTERVAL_DENSITY_CHANNEL",scale:S.toString(),start,stop,split,subpanels:(stop-start)*split,source_terms:pj.length,multi_indices:70,pi_fixed:pi.map(String),old_complement_mean_square_fixed:oldNearMean.toString(),old_selected_mean_square_fixed:oldFarMean.toString(),new_selected_mean_square_fixed:newFarMean.toString(),mixed_mean_square_fixed:combined.toString(),old_complement_rms_upper:dec(sqrt([oldNearMean,oldNearMean])[1]),old_selected_rms_upper:dec(sqrt([oldFarMean,oldFarMean])[1]),new_selected_rms_upper:dec(sqrt([newFarMean,newFarMean])[1]),mixed_rms_upper:dec(sqrt([combined,combined])[1]),max_pointwise_upper:dec(sqrt([maxPoint,maxPoint])[1]),strongest_gate:combined<=825076n**2n*S,physical_scope:"Selected region proven from density only; complement uses stored endpoints conditionally, not their physical validity.",rows};
}
export {exactDensityScore};
if (process.argv[1] && import.meta.url===new URL('file:'+process.argv[1]).href) {
 const [p,t,s='1',a='1696',b='2048']=process.argv.slice(2);
 if(!p||!t)throw Error('usage: node density_score.mjs PHYSICAL.json TAIL.json [split] [start] [stop]');
 const read=(name,sha)=>{let x=fs.readFileSync(name);let h=crypto.createHash('sha1').update('blob '+x.length+'\0').update(x).digest('hex');if(h!==sha)throw Error('pinned Git blob mismatch '+name);return JSON.parse(x)};
 const result=exactDensityScore(read(p,'047483ec8440c8ce7e9f420874a43bdddf065df3'),read(t,'958268fddb917f442a15c5e589ab45ce04d1d169'),{split:Number(s),start:Number(a),stop:Number(b)});
 console.log(JSON.stringify(result,null,2));
}
