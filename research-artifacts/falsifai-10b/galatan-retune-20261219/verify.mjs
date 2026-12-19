// Exact rational scalar implication; not a native/Lean or physical replay.
// Numerical parameters are extracted from Galatan's pinned Apache-2.0 sources.
function verify(globalText,coverText,claim="1.402258124013",newNu="0.00000009773"){
 const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
 function R(a,b=1n){if(b===0n)throw Error("zero denominator");if(b<0n){a=-a;b=-b}let d=gcd(a,b);return [a/d,b/d]}
 const f=x=>{let s=String(x),[a,b=""]=s.split(".");return R(BigInt(a+b),10n**BigInt(b.length))};
 const add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]);
 const cmp=(a,b)=>a[0]*b[1]<b[0]*a[1]?-1:a[0]*b[1]>b[0]*a[1]?1:0, max=(...a)=>a.reduce((x,y)=>cmp(x,y)>=0?x:y),min=(...a)=>a.reduce((x,y)=>cmp(x,y)<=0?x:y), sq=a=>mul(a,a),str=a=>a[0]+"/"+a[1], z=f(0),o=f(1),two=f(2);
 const ck=(b,msg)=>{if(!b)throw Error(msg)};
 const e=f(".756372"), n0=f(".0000000975"), n=f(newNu), prev=f(".71313546549");
 ck(cmp(n,z)>=0&&cmp(n,e)<0&&cmp(mul(two,n),mul(sub(e,f(".752")),f(".0001")))<=0,"nu range");
 const table=globalText.split("def intervals : List Interval := [")[1]?.split("def bands")[0];
 ck(!!table,"source table missing");
 const raw=[...table.matchAll(/⟨([678]), ([\d.]+), ([\d.]+), ([\d.]+), ([\d.]+)⟩/g)];
 ck(raw.length===15,"expected 15 bands");
 const bands=raw.map(a=>{let row=+a[1],m=f(a[2]),p=f(a[5]),l=f({6:".8129036",7:".8305981",8:".8442"}[row]),c=f({6:".1346442",7:".1395547",8:".1428161"}[row]),price=row===8?R(10000n,7564n):R(1000n,752n);return {row,m,p,l:mul(m,l),c:mul(m,c),cost:mul(m,p),res:sub(div(add(price,mul(f(".315"),max(sub(m,o),z))),m),div(o,e)),lo:f(row===6?".8012":".837")}});
 const first=[0,1,3,5,6,7,8,9,10,11,12,13,14], b=i=>bands[first[i]];
 const O=[[".8012",".83707012","1",0,0],[".83707012",".84303418",".605493544",1,2],[".84303418",".84405",".105586187",3,4],[".84405",".84421",".09",3,5],[".845055",".84632",".4",11,12],[".84632",".8476",".9",12,13],[".8476",".85732495","1",13,13],[".85732495",".887","1",14,14]];
 const C=[...coverText.split("def central : List Central :=")[1].split("theorem central_mem")[0].matchAll(/⟨([\d.]+), ([\d.]+), row (\d+), ([\d.]+), (true|false)⟩/g)].map(a=>[a[1],a[2],+a[3],a[4]]);
 ck(C.length===7,"central table");ck(C.every((r,i)=>r[2]===3+i),"central row identity");
 const cover=[...O,...C].map(r=>[f(r[0]),f(r[1])]).sort((a,b)=>cmp(a[0],b[0])); ck(cmp(cover[0][0],f(".8012"))===0&&cmp(cover.at(-1)[1],f(".887"))===0&&cover.every((r,i)=>cmp(r[0],r[1])<0&&(!i||cmp(cover[i-1][1],r[0])===0)),"coverage");
 const quad=(t,l,c)=>add(sub(sq(t),mul(two,mul(l,t))),div(mul(two,sq(c)),e));
 const rows=[];
 const low=max(sub(f(".71313546588"),mul(two,mul(n,f(".18")))),add(sq(f(".726")),mul(e,f(".18"))),add(sub(sq(f(".8012")),mul(e,f(".1"))),mul(e,f(".18"))));
 rows.push(["low-middle",low]);
 for(let i=0;i<O.length;i++){let [lo,hi,w,j,k]=O[i];lo=f(lo);hi=f(hi);w=f(w);let a=bands[j],d=bands[k];ck(cmp(w,z)>=0&&cmp(w,o)<=0&&cmp(max(a.lo,d.lo),lo)<=0,"ordinary hypotheses");let mix=key=>add(mul(w,a[key]),mul(sub(o,w),d[key]));ck(cmp(mix("res"),z)<=0,"ordinary residual");rows.push(["ordinary-"+i,add(max(quad(lo,mix("l"),mix("c")),quad(hi,mix("l"),mix("c"))),mix("cost"))])}
 function envelope(lines,l,h){ck(cmp(l,h)<=0,"variance range");let pts=[l,h];for(let [a,b] of lines)for(let [c,d] of lines)if(cmp(b,d)!==0){let x=div(sub(c,a),sub(b,d));if(cmp(l,x)<=0&&cmp(x,h)<=0)pts.push(x)}return max(...pts.map(x=>min(...lines.map(([a,b])=>add(a,mul(b,x))))))}
 for(let i=0;i<C.length;i++){let [lo,hi,j,w]=C[i];lo=f(lo);hi=f(hi);w=f(w);let a=b(j),m=a.m;ck(a.row===8&&cmp(m,o)>=0&&cmp(a.lo,lo)<=0&&cmp(w,z)>0&&cmp(w,o)<=0,"central hypotheses");
 let alpha=div(mul(two,n0),mul(m,w));ck(cmp(alpha,z)>0&&cmp(alpha,f(".00144"))<=0&&cmp(add(mul(sub(o,w),a.res),div(w,e)),z)<=0,"original alpha or mix");
 let w2=min(div(mul(two,n),mul(m,alpha)),div(neg(a.res),sub(div(o,e),a.res))),lambda=mul(w2,mul(m,alpha)),extra=sub(mul(two,n),lambda),factor=sq(div(m,e));ck(cmp(w2,z)>=0&&cmp(w2,o)<=0&&cmp(add(mul(sub(o,w2),a.res),div(w2,e)),z)<=0&&cmp(extra,z)>=0,"retuned mix");
 let price=[a,b(9),b(10)].map(d=>[mul(m,d.p),div(mul(m,sub(d.m,m)),e)]),pure=price.map(([a,s])=>[a,sub(s,mul(mul(two,n),factor))]);
 let vmax=div(sub(R(11n,14n),sq(lo)),factor);ck(cmp(vmax,f(".0406"))>=0,"variance cap");
 let u=envelope(pure,z,f(".04"));
 for(let [l,h,g] of [[f(".04"),f(".0406"),f(".14487")],[f(".0406"),vmax,f(".14623")]]){let D=mul(lambda,sub(sub(g,f(".0001")),mul(alpha,f(".795"))));let lines=[...pure,...price.map(([a,s])=>[sub(a,D),sub(s,mul(extra,factor))])];u=max(u,envelope(lines,l,h))}
 rows.push(["central-"+i,add(max(quad(lo,a.l,a.c),quad(hi,a.l,a.c)),u)])}
 let U=max(...rows.map(r=>r[1])),cap=div(add(U,n),add(o,n)),lower=div(o,cap),old=div(o,prev),target=f(claim);
 ck(cmp(cap,prev)<0&&cmp(lower,target)>0&&cmp(target,old)>0,"strict endpoint failure");
 return {nu:str(n),unnormalized:str(U),cap:str(cap),lower:str(lower),old:str(old),gain:str(sub(lower,old)),claim,limiting:rows.filter(r=>cmp(r[1],U)===0).map(r=>r[0]),rows:rows.map(([k,v])=>[k,str(v)])};
}
export {verify};
