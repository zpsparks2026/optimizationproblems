// Exact macroblock near derivative transfer; uses previously validated Loewner and moment evidence, no old panels.
import fs from 'node:fs';
import crypto from 'node:crypto';
function exactNearTaylor(physical,tail,moment,shards,density,{width=16,stop=1088}={}){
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
  function trig(n,u,w,pad=w){const den=8192;let z=(n*(2*u+w))%(2*den),quadrant=Math.floor((2*z+den/2)/den),x=K(pi,BigInt(2*z-quadrant*den),BigInt(2*den)),x2=Q(x);
    if(x[0]<-S||x[1]>S)fail("trig reduction");
    let c=I1,s=x,tc=I1,ts=x;
    for(let j=1;j<16;j++){tc=K(M(tc,x2),-1n,BigInt((2*j-1)*2*j));ts=K(M(ts,x2),-1n,BigInt(2*j*(2*j+1)));c=A(c,tc);s=A(s,ts)}
    let v=rotate([U(c),U(s)],quadrant),rad=ce(pi[1]*BigInt(n*pad),BigInt(den));
    return v.map(y=>[max(-S,y[0]-rad),min(S,y[1]+rad)]);
  }
  function parse(v){let p=String(v).split("/");if(p.length>2||!/^-?\d+$/.test(p[0])||p.length===2&&!/^\d+$/.test(p[1]))fail("invalid rational");let n=BigInt(p[0]),d=p.length===2?BigInt(p[1]):1n;if(d<=0n)fail("rational denominator");return [n,d]}
  if(physical.dimension!==4||Object.keys(physical.Q).length!==1||parse(physical.Q["1"])[0]!==-parse(physical.Q["1"])[1])fail("profile Q/dimension");
  const fac=[1n,1n,2n,6n,24n];
  const pj=Object.entries(physical.P).map(([k,v])=>{let n=Number(k),[p,d]=parse(v);if(!Number.isInteger(n)||n<1||n>181||n%2!==1)fail("P degree");return [n,Array.from({length:5},(_,j)=>R(p*BigInt(n)**BigInt(j),d*fac[j]))]}).filter(([,a])=>a[0][0]!==0n||a[0][1]!==0n);
  function pp(a,b){let out=[Z,Z,Z,Z,Z];for(let i=0;i<5;i++)if(!cz(a[i]))for(let j=0;j+i<5;j++)if(!cz(b[j]))out[i+j]=ca(out[i+j],cm(a[i],b[j]));return out}
  function powers(a){let p=[[O,Z,Z,Z,Z]];for(let n=1;n<=4;n++)p.push(pp(p[n-1],a));return p}

  const env=tail.loewner_envelopes, envKeys=Object.keys(env), validated=new Set();
  if(tail.radial_denominator!==500||tail.panels!==2048||envKeys.length!==890)fail("envelope source shape");
  let offset=0,leaves=0,tests=0;
  for(let sh of shards){if(sh.from!==offset||sh.to-sh.from!==sh.results.length)fail("shard coverage");for(let row of sh.results){if(row.error||row.key!==envKeys[offset]||validated.has(row.key)||row.leaves<128||row.tests<row.leaves||row.tests!==2*row.leaves-128)fail("Loewner receipt coverage");validated.add(row.key);offset++;leaves+=row.leaves;tests+=row.tests}if(sh.to!==offset)fail("shard endpoint")}
  if(offset!==890)fail("890 envelopes");
  const parts=[[],[[1]],[[2],[1,1]],[[3],[1,2],[1,1,1]],[[4],[1,3],[2,2],[1,1,2],[1,1,1,1]]];
  const rr=s=>R(...parse(s)), mass=BigInt(moment.scale), mom=new Map();
  if(moment.assembled!==102||moment.source_tail_blob!=="958268fddb917f442a15c5e589ab45ce04d1d169")fail("moment source");
  for(let q=1;q<=4;q++)for(let part of parts[q])for(let k=1;k<=q;k++)for(let j=0;j<3;j++){let key=JSON.stringify(part)+"_"+k+"_"+j,v=moment.rows[key];if(!v||v.length!==2)fail("moment missing "+key);let a=BigInt(v[0]),b=BigInt(v[1]);if(a>b||j===0&&a<0n)fail("moment endpoints");mom.set(key,[fl(a*S,mass),ce(b*S,mass)])}
  if(mom.size!==102||Object.keys(moment.rows).length!==102)fail("moment count");
  let scache=new Map(), radii=new Set();
  function sb(ri,p,q){let key=ri+"_"+p+"_"+q;if(scache.has(key))return scache.get(key);let v;
    if(q===0){let r=R(BigInt(ri),500n);if(ri*4<1500||p<1||p>4)fail("pure feature guard");let d=D(I1,Q(r)),sd=sqrt(d);if(d[0]<=0n)fail("pure radius");
      if(p===1)v=V(R(2n),M(pi,sd));
      else if(p===2)v=V(K(r,2n),M(M(pi,d),sd));
      else if(p===3)v=V(K(A(I1,K(Q(r),2n)),2n),M(M(pi,Q(d)),sd));
      else v=V(K(M(r,A(R(3n),K(Q(r),2n))),6n),M(M(M(pi,Q(d)),d),sd));
    } else {
      if(!validated.has(key))fail("unverified envelope "+key);let e=env[key];if(e.d.length!==q||e.c.length!==3)fail("envelope shape");let ds=e.d.map(rr),cs=e.c.map(rr);if(ds.some(x=>x[0]<=0n))fail("positive weights");
      v=I0;
      for(let part of parts[q]){let multiplicity=fac[4]/fac[4-part.length],cnt={};for(let k of part)cnt[k]=(cnt[k]||0)+1;for(let n of Object.values(cnt))multiplicity/=fac[n];
        let wn=multiplicity*fac[q],wd=1n;for(let k of part)wd*=fac[k];
        let a=I0;for(let k=1;k<=q;k++){let e=I0;for(let j=0;j<3;j++)e=A(e,M(cs[j],mom.get(JSON.stringify(part)+"_"+k+"_"+j)));if(e[1]<0n)fail("negative weighted moment");e=[max(0n,e[0]),e[1]];a=A(a,M(ds[k-1],e))}
        v=A(v,K(a,wn,wd));
      }
    }
    if(v[1]<0n)fail("negative partial bound");v=[0n,v[1]];scache.set(key,v);return v;
  }

  // Exact rational Laurent autocorrelation for |P(e^{iθ})|².
  const exactP=Object.entries(physical.P).map(([n,v])=>[Number(n),...parse(v)]).filter(x=>x[1]!==0n);
  function gcd(a,b){while(b){let t=a%b;a=b;b=t}return a<0n?-a:a}
  const common=exactP.reduce((l,x)=>l/gcd(l,x[2])*x[2],1n), ip=exactP.map(([n,p,q])=>[n,p*(common/q)]);
  let radInt=new Map(),pairProducts=0;
  for(let i=0;i<ip.length;i++)for(let j=0;j<=i;j++){let k=ip[i][0]-ip[j][0],c=ip[i][1]*ip[j][1]*(i===j?1n:2n);if(k<0)fail("degree order");radInt.set(k,(radInt.get(k)||0n)+c);pairProducts++}
  const radTerms=[...radInt].filter(x=>x[1]!==0n).map(([k,v])=>[k,R(v,common*common)]);
  const rawTerms=exactP.map(([n,p,q])=>[n,Array.from({length:9},(_,k)=>R(p*BigInt(n)**BigInt(k),q))]);
  const fifth=Array.from({length:5},(_,j)=>R(ip.reduce((s,[n,p])=>s+abs(p)*BigInt(n)**BigInt(j+5),0n),common*fac[j]*120n));
  function centerJets(u,w){
    let raw=Array.from({length:9},()=>Z);
    for(let [n,coeff] of rawTerms){let z=trig(n,u,w,0);for(let j=0;j<9;j++)raw[j]=ca(raw[j],cscale(z,coeff[j]))}
    let delta=[0n,ce(pi[1]*BigInt(w),8192n)],dp=[I1];for(let k=1;k<=5;k++)dp.push(M(dp[k-1],delta));
    return Array.from({length:5},(_,j)=>{let s=Z;for(let k=0;k<=4;k++){let h=k===0?I1:k%2===1?[-dp[k][1],dp[k][1]]:dp[k];s=ca(s,cscale(cs(rotate(raw[j+k],j+k),1n,fac[j]*fac[k]),h))}let err=M(fifth[j],dp[5])[1];return s.map(v=>[v[0]-err,v[1]+err])});
  }
  function radiusUpper(u,w,a){let s=I0;for(let [k,v] of radTerms)s=A(s,k===0?v:M(v,trig(k,u,w)[0]));return min(s[1],cabs2(a)[1])}
  function block(u,w){let a=centerJets(u,w),b=fac.map((f,j)=>cs(rotate(trig(1,u,w),j),-1n,f)),a2=[0n,radiusUpper(u,w,a[0])];let ri=406;
    while(ri<=494&&a2[1]*500n**2n>=BigInt(ri)**2n*S)ri++;if(ri>494)fail("macro radius not certified "+u+" width "+w);
    radii.add(ri);let ap=powers([Z,...a.slice(1)]),bp=powers([Z,...b.slice(1)]),bound=I0,count=0;
    for(let p=0;p<=4;p++)for(let q=0;q<=4-p;q++)if(p+q){
      let jet=cs(pp(ap[p],bp[q])[4],24n,fac[p]*fac[q]);let mod=sqrt(cabs2(jet)),v=sb(ri,p,q);bound=A(bound,M(mod,v));count++;
    }
    if(count!==14)fail("jet count");bound=K(M(pi,bound),1n,2n);return {ri,upper:bound[1],square:Q(bound)[1]};
  }
  if(!Number.isInteger(width)||width<1||width>64||!Number.isInteger(stop)||stop<1||stop>2048)fail("macro partition");
  if(density.start!==stop||density.stop!==2048||density.scale!==S.toString()||density.status!=="EXACT_INTERVAL_DENSITY_CHANNEL")fail("density coverage");
  let total=0n,maxpoint=0n,rows=[];
  for(let u=0;u<stop;){let w=Math.min(width,stop-u),x=block(u,w);total+=BigInt(w)*x.square;maxpoint=max(maxpoint,x.upper);rows.push({start:u,stop:u+w,ri:x.ri,point_upper_ceil:ce(x.upper,S).toString(),squared_upper_fixed:x.square.toString()});u+=w}
  let near=ce(total,2048n),far=BigInt(density.new_selected_mean_square_fixed),combined=near+far;
  let dec=(x,d=12)=>{let scale=10n**BigInt(d),a=ce(x*scale,S),v=a.toString().padStart(d+1,"0");return v.slice(0,-d)+"."+v.slice(-d)};
  return {status:"TAYLOR_NEAR_PLUS_EXACT_DENSITY",radius_products:pairProducts,radius_terms:radTerms.length,scale:S.toString(),width,near_stop:stop,macroblocks:rows.length,loewner_keys_validated:validated.size,prior_leaves:leaves,prior_tests:tests,moment_keys:mom.size,radial_levels:radii.size,partial_bounds:scache.size,near_mean_square_fixed:near.toString(),far_mean_square_fixed:far.toString(),combined_mean_square_fixed:combined.toString(),near_rms_upper:dec(sqrt([near,near])[1]),far_rms_upper:dec(sqrt([far,far])[1]),combined_rms_upper:dec(sqrt([combined,combined])[1]),max_near_point_upper:dec(maxpoint),strongest_gate:combined<=825076n**2n*S,rows};
}

export {exactNearTaylor};
if (process.argv[1] && import.meta.url===new URL('file:'+process.argv[1]).href) {
 const [p,t,der,den,w='16']=process.argv.slice(2);if(!p||!t||!der||!den)throw Error('usage: node near_taylor.mjs PHYSICAL.json TAIL.json ADAPTIVE_TAIL_2158/ EXTENDED_DENSITY_RESULT.json [width]');
 const read=(name,sha)=>{let x=fs.readFileSync(name);if(crypto.createHash('sha1').update('blob '+x.length+'\0').update(x).digest('hex')!==sha)throw Error('pinned Git blob mismatch '+name);return JSON.parse(x)};
 const files=["MOMENTS_RESULT.json","LOEWNER_PILOT.json","LOEWNER_0010_0110.json","LOEWNER_0110_0310.json","LOEWNER_0310_0510.json","LOEWNER_0510_0710.json","LOEWNER_0710_0890.json"],hashes=["bb32d3628115604d2aa1523c315c5c58f5fc8013","1bd2c7c532f460e42d12fc6934fabbc0fa6a9e5e","2f3118c1e4904cc83db8405ebbf56dabc1387cce","d883d09460388588be873c1dd09145b448f94a80","7c773cf730b7c47a9054826e1c19c308e23c4bcd","38bc563261bd0ba8f24ea42a37b1090a6790a709","dd2ce38adcfbbf06ee08ffbc990976053725355d"];
 const m=files.map((n,i)=>read(der+'/'+n,hashes[i]));
 const v=exactNearTaylor(read(p,'047483ec8440c8ce7e9f420874a43bdddf065df3'),read(t,'958268fddb917f442a15c5e589ab45ce04d1d169'),m[0],m.slice(1),read(den,'1d1bb338e46248c13f7ce85453d02e2776a2011b'),{width:Number(w)});console.log(JSON.stringify(v,null,2));
}
