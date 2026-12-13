function auditSource(data,targets,limit){
 const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
 const R=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}if(!d)throw Error("zero denominator");let k=gcd(n,d);return [n/k,d/k]},parse=x=>{let s=String(x);if(s.includes("/"))return R(...s.split("/"));let sign=s[0]==="-"?-1n:1n;if(sign<0n)s=s.slice(1);let [a,b=""]=s.split(".");return R(sign*BigInt((a||"0")+b),10n**BigInt(b.length))},add=(a,b)=>R(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),neg=a=>R(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),pow=(a,k)=>R(a[0]**BigInt(k),a[1]**BigInt(k)),cmp=(a,b)=>a[0]*b[1]<b[0]*a[1]?-1:a[0]*b[1]>b[0]*a[1]?1:0;
 const floor=(n,d)=>n<0n&&n%d!==0n?n/d-1n:n/d,ceil=(n,d)=>-floor(-n,d),Q=10n**11n,B=2n**20n,DEN=1000n*B**9n,E=parse(".74"),de=parse(".0014"),ep=parse(".7414"),rho=parse(".97748"),upper=x=>ceil(x[0]*Q,x[1]),lower=x=>floor(x[0]*Q,x[1]);
 function isqrt(x){if(x<0n)throw Error("sqrt");if(x===0n)return 0n;let y=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let z=(y+x/y)/2n;if(z>=y)return y;y=z;}}
 const profiles=data.map((g,id)=>({...g,id,slope:g.transfer?mul(add(R(1),de),parse(g.ell)):parse(g.ell)})).sort((a,b)=>cmp(a.slope,b.slope));
 const ell=[R(0),...profiles.map(g=>g.slope)],beta=[R(0),...profiles.map(g=>g.transfer?parse(g.beta):mul(parse(g.beta),div(E,ep)))],coeff=profiles.map(g=>g.polys.map(row=>{const [a,b,c,k]=row.map(parse),d=parse(g.delta);return [upper(add(a,g.transfer?mul(de,add(R(1),pow(parse(g.ell),2))):R(0))),upper(sub(mul(b,pow(d,2)),d)),upper(mul(c,pow(d,4))),upper(mul(k,pow(d,6)))];}));
 const cap0=upper(mul(ep,pow(rho,2))),end=upper(parse(".886227"));
 if(cmp(mul(R(4),pow(R(end,Q),2)),R(355,113))<=0)throw Error("pi endpoint");
 function caps(a,b,p,q){
  const lo=a*a,hi=b*b,mon=[];
  for(const x of [p,q]){
   const x4=2n*B*B+x*x,x6=6000n*B**3n+9000n*x*x*B+49423n*x**3n;
   for(const [i,j,k] of [[lo,lo,lo],[lo,lo,hi],[lo,hi,hi],[hi,hi,hi]])mon.push([(i+j+k)*(DEN/B**2n),(i*j+j*k+k*i)*x4*(DEN/B**6n),3n*i*j*k*x6]);
  }
  const m=3n*DEN,mid=mon[1],dot=(v,x)=>v[1]*x[0]+v[2]*x[1]+v[3]*x[2],out=[cap0],ids=[-1];
  for(const polys of coeff){
   const pick=polys.map((v,i)=>({v,i,s:m*v[0]+dot(v,mid)})).sort((a,b)=>a.s<b.s?-1:a.s>b.s?1:a.i-b.i).slice(0,3);
   let best=null,id=-1;for(const {v,i} of pick){let max=mon.map(x=>dot(v,x)).reduce((a,b)=>a>b?a:b);let y=v[0]+ceil(max,m);if(best===null||y<best){best=y;id=i;}}out.push(best+10000n);ids.push(id);
  }return {out,ids};
 }
 function cover(target){
  const inv=div(R(1),parse(target)),cuts=[];
  for(let i=0;i<ell.length;i++)for(let k=i;k<ell.length;k++)for(const j of i===k?[0]:Array.from({length:11},(_,i)=>i+1)){
   const w=R(j,12),l=add(ell[i],mul(w,sub(ell[k],ell[i]))),off=div(mul(R(2),mul(mul(w,sub(R(1),w)),pow(sub(beta[i],beta[k]),2))),E);
   cuts.push({i,k,j:BigInt(j),l0:lower(l),bias:lower(add(add(pow(l,2),off),inv)),l,off});
  }
  let min=null,nchecks=0;const accepted=[];
  function covers(v){
   let ints=[];for(const c of cuts){const gap=c.bias-ceil((12n-c.j)*v[c.i]+c.j*v[c.k],12n)-2n;if(gap>0n){let rt=isqrt(gap*Q);ints.push({lo:c.l0+1n-rt,hi:c.l0+rt,c})}}
   ints.sort((a,b)=>a.lo<b.lo?-1:a.lo>b.lo?1:0);let reach=0n,chain=[];
   for(const {lo,hi,c} of ints){if(lo>reach)return {pass:false,reach,next:lo};if(hi<=reach)continue;
    const l=reach,h=hi>end?end:hi;chain.push({l,h,c});reach=hi;if(reach>=end)return {pass:true,reach,chain};}
   return{pass:false,reach,next:null};
  }
  const todo=[[0n,ceil(97748n*B,100000n),0n,31n*B/4n]];let count=0;
  while(todo.length){if(count>=limit)return {target,status:"bounded_search_limit",count,leaves:accepted.length,remaining:todo.length};
   const rect=todo.pop(),[a,b,p,q]=rect;count++;const {out:v,ids}=caps(...rect),cv=covers(v);
   if(cv.pass){
    const ch=[];
    for(const {l,h,c} of cv.chain){const mixed=R((12n-c.j)*v[c.i]+c.j*v[c.k],12n*Q);for(const t of [R(l,Q),R(h,Q)]){const value=add(sub(pow(t,2),mul(R(2),mul(c.l,t))),sub(mixed,c.off));const slack=sub(inv,value);if(cmp(slack,R(0))<=0)throw Error("exact direct endpoint fails");if(min===null||cmp(slack,min)<0)min=slack;nchecks++;}ch.push([c.i,c.k,Number(c.j),String(l),String(h)]);}
    accepted.push({r:rect.map(String),cap:v.map(String),poly:ids,chain:ch});continue;
   }
   if(b-a<=1n&&q-p<=1n)return {target,status:"atomic_grid_failure",count,leaves:accepted.length,rectangle:rect.map(String),reach:String(cv.reach),next:cv.next===null?null:String(cv.next),scale:Q.toString(),B:B.toString()};
   if((b-a)*7n>=q-p&&b-a>1n){let m=(a+b)/2n;todo.push([a,m,p,q],[m,b,p,q]);}else{let m=(p+q)/2n;todo.push([a,b,p,m],[a,b,m,q]);}
  }
  let area=0n;for(const v of accepted){const [a,b,p,q]=v.r.map(BigInt);area+=(b-a)*(q-p);}if(area!==ceil(97748n*B,100000n)*31n*B/4n)throw Error("partition area");
  return {target,status:"pass",count,leaves:accepted.length,cuts:cuts.length,endpointChecks:nchecks,minStrictSlack:min.join("/"),profileIds:[-1,...profiles.map(g=>g.id)],Q:String(Q),B:String(B),witness:accepted};
 }
 return targets.map(cover);
}
export {auditSource};
