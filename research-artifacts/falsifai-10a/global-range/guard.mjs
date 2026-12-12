#!/usr/bin/env node
import {readFileSync} from "node:fs";
import {createHash} from "node:crypto";
function runGuard(src,prof,mode="local"){
  const S=1n<<80n,U=1n<<56n,D=S/U;
  const req=(p,m)=>{if(!p)throw Error(m)};
  const fl=(a,b)=>{req(b>0n,"denominator");return a/b-(a<0n&&a%b!==0n?1n:0n)},ce=(a,b)=>-fl(-a,b);
  const abs=x=>x<0n?-x:x,min=(...x)=>x.reduce((a,b)=>a<b?a:b),max=(...x)=>x.reduce((a,b)=>a>b?a:b);
  const I=(l,h=l)=>{req(l<=h,"interval order");return [l,h]},i=n=>I(BigInt(n)*S),rat=(a,b=1)=>I(fl(BigInt(a)*S,BigInt(b)),ce(BigInt(a)*S,BigInt(b)));
  const add=(a,b)=>I(a[0]+b[0],a[1]+b[1]),neg=a=>I(-a[1],-a[0]),sub=(a,b)=>add(a,neg(b));
  const mul=(a,b)=>{const x=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return I(fl(min(...x),S),ce(max(...x),S))};
  const div=(a,b)=>{req(b[0]>0n||b[1]<0n,"division");if(b[1]<0n)return div(neg(a),neg(b));const x=a.flatMap(v=>b.map(w=>[v*S,w]));return I(min(...x.map(([v,w])=>fl(v,w))),max(...x.map(([v,w])=>ce(v,w))))};
  const sq=a=>{const x=a[0]**2n,y=a[1]**2n;return I(fl(a[0]<=0n&&a[1]>=0n?0n:min(x,y),S),ce(max(x,y),S))};
  const sqrt=n=>{req(n>=0n,"sqrt");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){const y=(x+n/x)/2n;if(y>=x)return x;x=y}};
  const root=a=>{const l=sqrt(a[0]*S),h=sqrt(a[1]*S);return I(l,h+(h*h<a[1]*S?1n:0n))};
  const pow=(a,n)=>{let b=i(1);for(;n;n>>=1){if(n&1)b=mul(b,a);if(n>1)a=mul(a,a)}return b};
  const absup=a=>max(abs(a[0]),abs(a[1]));
  function atan(m){let z=i(0),p=BigInt(m);for(let k=0;k<64;k++){z=add(z,rat(k%2?-1:1,BigInt(2*k+1)*p));p*=BigInt(m*m)}return I(z[0],z[1]+ce(S,129n*p))}
  const PI=sub(mul(i(16),atan(5)),mul(i(4),atan(239)));
  const counts={trig:0,exp:0},maxima={reduced_trig:0n,reduced_exp:0n,seed_error:0n};
  function trig(x){const mid=PI[0]+PI[1],k=fl(x[0]+fl(mid,2n),mid),y=sub(x,mul(mul(i(k),i(2)),PI)),m=absup(y);req(m<4n*S,"trig reduction");counts.trig++;maxima.reduced_trig=max(maxima.reduced_trig,m);const yy=sq(y);let c=i(1),ct=i(1),s=y,st=y;for(let n=1;n<=24;n++){ct=div(neg(mul(ct,yy)),i((2*n-1)*(2*n)));st=div(neg(mul(st,yy)),i((2*n)*(2*n+1)));c=add(c,ct);s=add(s,st)}return [I(c[0]-1n,c[1]+1n),I(s[0]-1n,s[1]+1n)]}
  function expneg(x){const y=div(x,i(2048)),m=absup(y);req(m<=S/2n,"exp reduction");counts.exp++;maxima.reduced_exp=max(maxima.reduced_exp,m);let z=i(1),t=i(1);for(let k=1;k<=24;k++){t=div(mul(t,y),i(k));z=add(z,t)}z=I(z[0]-1n,z[1]+1n);req(z[0]>0n,"exp positivity");for(let k=0;k<11;k++)z=sq(z);return z}
  function poly(x,coef,factor,base){const d=[mul(x,base),base,i(0),i(0),i(0)];for(let k=1;k<=coef.length;k++){const w=mul(factor,i(k)),[c,s]=trig(mul(x,w)),td=[s,c,neg(s),neg(c),s];let t=coef[k-1];for(let j=0;j<5;j++){d[j]=add(d[j],mul(t,td[j]));t=mul(t,w)}}return d}
  function mon(d,e){let z=i(1);for(let j=0;j<4;j++)if(e[j])z=mul(z,pow(d[j+1],e[j]));return z}
  function co(k){const line=src.match(new RegExp("const vector<I> "+k+"=\\{([^\\n]+)\\};"))[1];return [...line.matchAll(/rat\(Z\("(-?\d+)"\),Z\("(\d+)"\)\)/g)].map(m=>rat(m[1],m[2]))}
  const b=co("b"),a=co("a"),el=src.match(/I ell=rat\(Z\("(-?\d+)"\),Z\("(\d+)"\)\)/),ell=rat(el[1],el[2]);
  const keys=[...prof.match(/const vector<array<int,4>> keys=\{([^\n]+)\};/)[1].matchAll(/\{([0-9,]+)\}/g)].map(m=>m[1].split(",").map(Number));
  req(b.length===6&&a.length===4&&keys.length===25,"dimensions");
  const mass=Array(25).fill(0n),err=Array(25).fill(0n),maxq=Array(25).fill(0n);
  if(mode==="local"){
    const den=mul(i(256),root(mul(i(2),PI)));
    for(let j=0;j<3585;j++){
      const x=rat(j,256),d=poly(x,b,rat(3,4),ell),w=mul(div(expneg(div(neg(sq(x)),i(2))),den),i(j?2:1));
      for(const z of trig(div(mul(d[0],PI),i(32)))){const q=fl(z[0],D),e=z[1]-q*D;req(q>=-(1n<<63n)&&q<(1n<<63n),"seed long");req(e>=0n&&e<=2n*D,"seed enclosure");maxima.seed_error=max(maxima.seed_error,e)}
      for(let k=0;k<25;k++){const z=mul(w,mon(d,keys[k])),q=fl(z[0],D);req(q>=-(1n<<63n)&&q<(1n<<63n),"weight long");mass[k]+=abs(q);err[k]+=z[1]-q*D;maxq[k]=max(maxq[k],abs(q))}
    }
    for(const m of mass)req(m*2n*U<1n<<127n,"accumulation bound");
  } else if(mode==="scalar"){
    for(let j=0;j<16384;j++){
      const d=poly(rat(j<8192?j:j-16384,256),a,i(2),i(1));
      for(let ri=0;ri<5;ri++){const r=rat(81+2*ri,100),arg=div(neg(sq(d[0])),add(i(1),r));expneg(arg)}
    }
  }else if(mode==="twiddle"){
    for(let m=2;m<=16384;m*=2)for(let j=0;j<m/2;j++)trig(mul(rat(-2*j,m),PI));
    for(let ri=0;ri<5;ri++){const r=rat(81+2*ri,100),v=sub(i(1),r),ar=add(i(1),r),scale=mul(i(16),root(sub(i(1),sq(r))));req(v[0]>0n&&ar[0]>0n&&scale[0]>0n,"radius divisors")}
    const F=2037n;req(6n*(F+1n)*(1n<<40n)<U-4n*(F+1n),"last unused phase update");
    req(4n*U*(U+2n)<1n<<127n,"signed phase intermediate");
    return {mode,twiddle_count:counts.trig,max_reduced_trig:String(maxima.reduced_trig),radius_divisor_checks:15,phase_steps:Number(F+1n),last_phase_margin:String(U-4n*(F+1n)-6n*(F+1n)*(1n<<40n)),phase_intermediate_bits:(4n*U*(U+2n)).toString(2).length};
  }else throw Error("mode");
  return {mode,counts,maxima:Object.fromEntries(Object.entries(maxima).map(([k,v])=>[k,String(v)])),...(mode==="local"?{local_nodes:3585,weight_quant_checks:89625,seed_quant_checks:7170,maximum_partial_dot_absolute_bound:String(max(...mass)*2n*U),maximum_partial_dot_bits:(max(...mass)*2n*U).toString(2).length,max_abs_weight_quant:String(max(...maxq)),mass:mass.map(String),error:err.map(String),profile_keys:keys}:{scalar_nodes:16384,scalar_exp_range_checks:81920})}
}

const [cpp,profiles,mode="all"]=process.argv.slice(2);
if(!cpp||!profiles)throw Error("usage: node guard.mjs integer_p4.cpp profiles.inc [local|scalar|twiddle|all]");
const read=(p,want)=>{const b=readFileSync(p);const got=createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex");if(got!==want)throw Error("source pin "+p);return b.toString("utf8")};
const src=read(cpp,"3915ddcb8e9b116e43f86b2458b52ff791e0620a"),prof=read(profiles,"07c2e2f9e516786f821223895fb7db1c1e0f2e86");
console.log(JSON.stringify((mode==="all"?["local","scalar","twiddle"]:[mode]).map(m=>runGuard(src,prof,m)),null,2));
