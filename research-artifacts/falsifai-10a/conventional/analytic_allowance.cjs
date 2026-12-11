function independentAllowance(bits=384){
  const Q=1n<<BigInt(bits), z=[0n,0n], one=[Q,Q];
  const floor=(x,y)=>{if(y<=0n)throw Error("denominator");return x>=0n?x/y:-((-x+y-1n)/y)};
  const ceil=(x,y)=>-floor(-x,y);
  const min=a=>a.reduce((a,b)=>a<b?a:b),max=a=>a.reduce((a,b)=>a>b?a:b);
  const rat=(n,d=1n)=>[floor(BigInt(n)*Q,BigInt(d)),ceil(BigInt(n)*Q,BigInt(d))];
  const add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b));
  const mul=(a,b)=>{const t=a.flatMap(x=>b.map(y=>x*y));return[floor(min(t),Q),ceil(max(t),Q)]};
  const div=(a,b)=>{if(b[0]<=0n)throw Error("nonpositive division");const t=a.flatMap(x=>b.map(y=>[floor(x*Q,y),ceil(x*Q,y)]));return[min(t.map(x=>x[0])),max(t.map(x=>x[1]))]};
  const sum=a=>a.reduce(add,z), prod=a=>a.reduce(mul,one), pow=(a,n)=>{if(n<0||!Number.isInteger(n))throw Error("power");return prod(Array(n).fill(a))};
  function fact(n){let f=1n;for(let i=2;i<=n;i++)f*=BigInt(i);return f}
  function bin(n,k){return fact(n)/(fact(k)*fact(n-k))}
  function isqrt(n){if(n<0n)throw Error("negative sqrt");let lo=0n,hi=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(hi-lo>1n){let m=(lo+hi)/2n;if(m*m<=n)lo=m;else hi=m}return lo}
  function sqrt(a){let l=isqrt(a[0]*Q),u=isqrt(a[1]*Q);return[l,u*u===a[1]*Q?u:u+1n]}
  const expCache=new Map();
  // Independently evaluate monotone endpoint exponentials by a positive Taylor series;
  // negative arguments are reciprocals, no signed Taylor cancellation.
  if(2n*Q>(4n**65n)*fact(65))throw Error("Taylor degree insufficient");
  function expPoint(n){let key=n.toString();if(expCache.has(key))return expCache.get(key);
    if(n===0n)return one;
    if(n<0n){let a=div(one,expPoint(-n));expCache.set(key,a);return a}
    let a=[n,n],s=0;while(a[1]>Q/4n){a=[floor(a[0],2n),ceil(a[1],2n)];s++}
    let t=one,b=one;for(let k=1;k<=64;k++){t=div(mul(t,a),rat(k));b=add(b,t)}
    b=[b[0],b[1]+1n];for(let i=0;i<s;i++)b=mul(b,b);
    expCache.set(key,b);return b
  }
  const exp=a=>[expPoint(a[0])[0],expPoint(a[1])[1]];
  function atan(d){let a=z;for(let k=0;k<100;k++)a=add(a,rat(k%2?-1n:1n,BigInt(2*k+1)*BigInt(d)**BigInt(2*k+1)));let tail=rat(1n,201n*BigInt(d)**201n);return[a[0],a[1]+tail[1]]}
  const pi=sub(mul(rat(16),atan(5)),mul(rat(4),atan(239)));
  const half=rat(1,2),two=rat(2);
  const cosh=a=>mul(half,add(exp(a),exp(neg(a)))),sinh=a=>mul(half,sub(exp(a),exp(neg(a))));
  // Absolute values of exact Appendix C parameters.
  const ell=rat(17234670337576735171n,20000000000000000000n);
  const b=[[91762684324025364521n,50000000000000000000n],[2630271982013917217n,6250000000000000000n],[7544371695907842207n,50000000000000000000n],[1412826035912896311n,25000000000000000000n],[1900116405707627717n,100000000000000000000n],[106820616638860551n,25000000000000000000n]].map(x=>rat(...x));
  const a=[[683664790512221n,5000000000000000n],[210251029030421n,2500000000000000n],[2136926142618817n,50000000000000000n],[3815733882548219n,250000000000000000n]].map(x=>rat(...x));
  const bw=b.map((_,i)=>rat(3*(i+1),4)),aw=a.map((_,i)=>rat(2*(i+1)));
  const xy=rat(1,8),sy=rat(2,5),N=2037,L=rat(64),X=rat(14),Y=rat(31),h=rat(1,256),delta=div(pi,rat(32)),T=mul(rat(N),delta);
  const strip=v=>sub(exp(div(prod([two,pi,v]),h)),one);
  const A0=sum(a),Ay=sum(a.map((c,i)=>mul(c,cosh(mul(aw[i],sy))))),By=add(sy,sum(a.map((c,i)=>mul(c,sinh(mul(aw[i],sy))))));
  const Bim=add(mul(ell,xy),sum(b.map((c,i)=>mul(c,sinh(mul(bw[i],xy))))));
  const jets=(cs,ws,base,v)=>[1,2,3,4].map(j=>add(j===1?base:z,sum(cs.map((c,i)=>prod([c,pow(ws[i],j),cosh(mul(ws[i],v))])))));
  const l0=jets(b,bw,ell,z),lx=jets(b,bw,ell,xy),u0=jets(a,aw,one,z),uy=jets(a,aw,one,sy);
  const gx=div(mul(two,exp(neg(div(pow(X,2),two)))),mul(X,sqrt(mul(two,pi))));
  const localStrip=div(mul(two,exp(add(div(pow(xy,2),two),mul(T,Bim)))),strip(xy));
  const scalarStrip=div(mul(two,exp(mul(T,sy))),strip(sy));
  const freq=div(prod([two,delta,exp(neg(prod([sy,rat(N+1),delta])))]),sub(one,exp(neg(mul(sy,delta)))));
  const plus=(a,b)=>a.map((x,i)=>x+b[i]), empty=()=>[0,0,0,0];
  // Generate univariate Bell polynomials by formal differentiation, not a table.
  const bell=[[{k:0,c:1,e:empty()}]];
  for(let j=1;j<=4;j++){
    const d=new Map();function put(k,c,e){const key=[k,...e].join(",");let a=d.get(key);d.set(key,{k,c:c+(a?.c??0),e})}
    for(const {k,c,e} of bell[j-1]){let x=e.slice();x[0]++;put(k+1,c,x);
      for(let i=0;i<3;i++)if(e[i]){x=e.slice();x[i]--;x[i+1]++;put(k,c*e[i],x)}}
    bell.push([...d.values()])
  }
  function groups(q){const out=new Map();
    for(let t=0;t<4**q;t++){let counts=empty(),k=t;for(let i=0;i<q;i++){counts[k%4]++;k=Math.floor(k/4)}
      let terms=[{k:0,c:1,es:[]}];for(const d of counts)terms=terms.flatMap(x=>bell[d].map(y=>({k:x.k+y.k,c:x.c*y.c,es:[...x.es,y.e]})));
      for(const x of terms)for(const y of terms){let es=x.es.map((e,i)=>plus(e,y.es[i])).sort((a,b)=>a.join(",").localeCompare(b.join(",")));
        let k=Math.min(x.k,y.k),l=Math.max(x.k,y.k),key=[k,l,...es.map(e=>e.join(","))].join(";");let old=out.get(key);out.set(key,{k,l,c:x.c*y.c+(old?.c??0),es})}
    }return [...out.values()]
  }
  const gg=Array.from({length:5},(_,q)=>groups(q));
  const loc=new Map();
  function local(e){let key=e.join(",");if(loc.has(key))return loc.get(key);let W=prod(e.map((n,i)=>pow(l0[i],n))),Wy=prod(e.map((n,i)=>pow(lx[i],n))),err=add(mul(W,gx),mul(Wy,localStrip));let result=[W,err];loc.set(key,result);return result}
  let rows=[],terms=0,profiles=0,maxH=0,maxO=0;
  for(let ri of [81,83,85,87,89]){
    const r=rat(ri,100),v=sub(one,r),ar=add(one,r),mean=div(v,ar),varr=div(mul(r,v),ar),normal=div(two,mul(pi,sqrt(sub(one,pow(r,2)))));
    const sigma=mul(rat(4),pow(ell,2)),D=add(mul(rat(4),sum(b)),A0),cr=div(ar,add(ar,sigma)),tau=sqrt(mul(sigma,cr)),kap=div(half,add(ar,sigma));
    // J'_m - t J_m/v, taking absolute coefficients after exact signed differentiation.
    let jj=[[{t:0,v:0,c:1}]];
    for(let m=2;m<=4;m++){let map=new Map();function put(t,v,c){let key=t+","+v,old=map.get(key);map.set(key,{t,v,c:(old?.c??0)+c})}
      for(let x of jj[m-2]){if(x.t>0)put(x.t-1,x.v,x.c*x.t);put(x.t+1,x.v+1,-x.c)}jj.push([...map.values()].filter(x=>x.c))}
    const J=[null,...jj.map(xs=>xs.map(x=>({t:x.t,c:div(rat(Math.abs(x.c)),pow(v,x.v))})))];
    const gm=[div(sqrt(mul(pi,ar)),two),div(ar,two)],gauss=[one,sqrt(div(two,pi))];
    for(let k=2;k<=6;k++){gm[k]=prod([ar,rat(k-1,2),gm[k-2]]);gauss[k]=mul(rat(k-1),gauss[k-2])}
    const moment=n=>Array.from({length:Math.floor(n/2)+1},(_,k)=>({h:n-2*k,c:prod([rat(fact(n),fact(n-2*k)*2n**BigInt(k)*fact(k)),pow(mean,n-2*k),pow(varr,k)])}));
    const cache=new Map();
    function scalar(hh,o){let key=[hh,...o].join(",");if(cache.has(key))return cache.get(key);maxH=Math.max(maxH,hh);maxO=Math.max(maxO,...o);
      const E0=prod(o.map((n,i)=>pow(u0[i],n))),Ey=prod(o.map((n,i)=>pow(uy[i],n)));
      // Use the actual B.3 expression, not the previous coarse rectangle.
      function C(A,B,E){let d=add(A,B),K=add(A,d),piece=div(sub(pow(K,hh+1),pow(d,hh+1)),rat(hh+1));let g=sum(Array.from({length:hh+1},(_,k)=>prod([rat(bin(hh,k)),pow(K,hh-k),gm[k]])));return div(prod([E,exp(div(pow(B,2),ar)),add(piece,g)]),pi)}
      const C0=C(A0,z,E0),Cy=C(Ay,By,Ey),R=sub(Y,A0);
      if(R[0]<=0n||sub(pow(Y,2),add(pow(A0,2),mul(ar,rat(hh,2))))[0]<0n)throw Error("tail monotonicity");
      const er=exp(neg(div(pow(R,2),ar))),J=[div(mul(ar,er),mul(two,R)),mul(half,mul(ar,er))];
      for(let k=2;k<=hh;k++)J[k]=add(prod([ar,half,pow(R,k-1),er]),prod([ar,rat(k-1,2),J[k-2]]));
      const spatial=div(mul(E0,sum(Array.from({length:hh+1},(_,k)=>prod([rat(bin(hh,k)),pow(mul(two,A0),hh-k),J[k]])))),pi);
      const gerr=add(mul(Cy,scalarStrip),spatial),P=sum(Array.from({length:hh+1},(_,k)=>prod([rat(bin(hh,k)),pow(add(D,mul(cr,L)),hh-k),pow(tau,k),gauss[k]])));
      const rho=mul(rat(2n**BigInt(hh)),exp(neg(prod([rat(3),kap,pow(L,2)]))));if(rho[1]>=Q)throw Error("translate ratio");
      const tr=div(prod([two,E0,sqrt(cr),exp(sub(div(pow(D,2),ar),mul(kap,pow(L,2)))),P]),sub(one,rho));
      let ans=[C0,gerr,mul(Cy,freq),tr];cache.set(key,ans);return ans
    }
    for(let q=0;q<=4;q++)for(let p=0;p+q<=4;p++){if(!p&&!q)continue;
      let total=z,scount=0,spatial=z,frequency=z,translate=z;
      for(let g of gg[q])for(let c of bell[g.k])for(let d of bell[g.l])for(let j of J[p+c.k])for(let i of J[p+d.k])for(let m of moment(i.t+j.t)){
        scount++;let coeff=prod([rat(g.c*c.c*d.c),j.c,i.c,m.c]);let [C0,ge,fr,tr]=scalar(m.h,plus(c.e,d.e)),ls=g.es.map(local),W=prod(ls.map(x=>x[0]));
        // Bound product error by telescoping over factors: exact identity with
        // upper magnitudes for prefix and original magnitudes for suffix.
        const bs=[C0,...ls.map(x=>x[0])],es=[ge,...ls.map(x=>x[1])];
        let error=sum(es.map((e,i)=>prod([e,...bs.slice(0,i).map((b,j)=>add(b,es[j])),...bs.slice(i+1)])));
        let s=prod([coeff,delta,rat(2*N+1),error]),f=prod([coeff,W,fr]),t=prod([coeff,W,tr]);spatial=add(spatial,s);frequency=add(frequency,f);translate=add(translate,t);total=add(total,add(s,add(f,t)))
      }
      const upper=mul(normal,total)[1];rows.push({r:ri,p,q,terms:scount,upper:upper.toString(),spatial:mul(normal,spatial)[1].toString(),frequency:mul(normal,frequency)[1].toString(),translate:mul(normal,translate)[1].toString(),pass:upper*10n**16n<Q});terms+=scount
    }
    profiles+=cache.size
  }
  const highest=rows.reduce((a,b)=>BigInt(a.upper)>BigInt(b.upper)?a:b);
  return {bits,scale:Q.toString(),rows,terms,profiles,localProfiles:loc.size,groupCounts:gg.map(x=>x.length),maxH,maxO,passed:rows.filter(x=>x.pass).length,highest,maxApprox:Number(highest.upper)/Number(Q),tight1e18Rejected:rows.filter(x=>BigInt(x.upper)*10n**18n>=Q).length,scope:"independent exact outward analytical Appendix B error majorants, direct fine grid only; no finite energy sum or native run"}
}
if(typeof require!=='undefined' && require.main===module) console.log(JSON.stringify(independentAllowance(Number(process.argv[2]||384)),null,2));
