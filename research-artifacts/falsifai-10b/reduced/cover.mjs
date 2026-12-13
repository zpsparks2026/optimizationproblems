function replayFrozenCover(data,packet,leaves){
 const gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a};
 const R=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d===0n)throw Error("zero denominator");if(d<0n){n=-n;d=-d;}const k=gcd(n,d);return[n/k,d/k]};
 const parse=v=>{const s=String(v);if(s.includes("/"))return R(...s.split("/"));const m=s.match(/^(-?)(\d*)(?:\.(\d*))?$/);if(!m)throw Error("number "+s);return R(BigInt((m[1]||"")+(m[2]||"0")+(m[3]||"")),10n**BigInt((m[3]||"").length));};
 const a=(x,y)=>R(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),n=x=>[-x[0],x[1]],s=(x,y)=>a(x,n(y)),m=(x,y)=>R(x[0]*y[0],x[1]*y[1]),d=(x,y)=>R(x[0]*y[1],x[1]*y[0]),p=(x,k)=>R(x[0]**BigInt(k),x[1]**BigInt(k)),cmp=(x,y)=>{let z=x[0]*y[1]-y[0]*x[1];return z<0n?-1:z>0n?1:0},str=x=>x.join("/");
 const zero=R(0),one=R(1),two=R(2),three=R(3),e=parse(".7414"),e0=parse(".74"),de=s(e,e0),rho=parse(".97745823"),c=parse("49.42288923"),allow=parse(".0000001");
 const req=(v,msg)=>{if(!v)throw Error(msg)};
 const {meta,added}=packet,B=BigInt(meta.B),Q=BigInt(meta.Q),W=BigInt(meta.weightDenominator),target=parse(meta.target),norm=d(one,target);
 req(meta.mode==="refined"&&meta.status==="pass"&&meta.target==="1.400951","scope");
 req(B===1048576n&&Q===100000000000n&&W===1000000000n&&data.length===28,"scales and data scope");
 req(meta.profileIds.length===29&&meta.profileIds.every((v,i)=>v===i-1),"profile IDs");
 const originalLengths=data.map(g=>g.polys.length);for(const item of added){req(Number.isInteger(item.id)&&item.id>=0&&item.id<28&&item.even.length===4,"new polynomial");data[item.id].polys.push(item.even);}
 const ceil=(x)=>{let q=x[0]/x[1];return x[0]>0n&&x[0]%x[1]!==0n?q+1n:q};
 const rMax=ceil(m(rho,R(B))),xMax=31n*B/4n,tMax=ceil(m(parse(".886227"),R(Q)));
 req(cmp(m(R(4),p(R(tMax,Q),2)),R(355,113))>0,"t upper pi");
 req(xMax*xMax>=60n*B*B,"x domain");
 req(leaves.length===136&&meta.leaves===leaves.length,"leaf count");
 let area=0n;const edges=new Set([0n,rMax]);const rects=leaves.map((leaf,i)=>{const r=leaf.r.map(BigInt);req(r.length===4,"rectangle dimension");const[l,h,u,v]=r;req(l>=0n&&l<h&&h<=rMax&&u>=0n&&u<v&&v<=xMax,"rectangle bounds "+i);area+=(h-l)*(v-u);edges.add(l);edges.add(h);return r;});req(area===rMax*xMax,"area");
 const sorted=Array.from(edges).sort((x,y)=>x<y?-1:x>y?1:0);let sweep=0;
 for(let j=0;j<sorted.length-1;j++){const L=sorted[j],H=sorted[j+1];let ys=rects.filter(([l,h])=>l<=L&&h>=H).map(v=>[v[2],v[3]]).sort((a,b)=>a[0]<b[0]?-1:a[0]>b[0]?1:0);let reach=0n;for(const [l,h] of ys){req(l===reach,"sweep gap or overlap at "+j);reach=h;sweep++;}req(reach===xMax,"sweep incomplete");}
 const profiles=[{a:one,A:e,E:e0,l:zero,b:zero,extra:zero,delta:zero},...data.map(g=>({a:g.transfer?s(one,de):one,A:g.transfer?a(e0,m(two,de)):e,E:g.transfer?e0:e,l:parse(g.ell),b:parse(g.beta),extra:g.transfer?de:zero,delta:parse(g.delta)}))];
 function algebraSign(q,D){const [x,y]=q;if(cmp(D,zero)===0)return cmp(x,zero);const sx=cmp(x,zero),sy=cmp(y,zero);if(sx===0)return sy;if(sy===0||sx===sy)return sx;const v=cmp(p(x,2),m(p(y,2),D));return v===0?0:v>0?sx:sy;}
 function algebraAdd(u,v){return[a(u[0],v[0]),a(u[1],v[1])];}
 function algebraMul(u,v,D){return[a(m(u[0],v[0]),m(m(u[1],v[1]),D)),a(m(u[0],v[1]),m(u[1],v[0]))];}
 const lift=x=>[x,zero];
 let endpointChecks=0,interiorChecks=0,cubics=0,chainEndpoints=0,elementary=0,capCount=0,minSlack=null;
 function checkCubic(A,D,E,F,L,H,cap){
   req(cmp(F,zero)>=0,"cubic sign");cubics++;
   const evalAt=u=>a(A,m(u,a(D,m(u,a(E,m(u,F))))));
   for(const u of [L,H]){req(cmp(evalAt(u),cap)<=0,"cubic endpoint cap");endpointChecks++;}
   if(cmp(F,zero)===0){if(cmp(E,zero)<0){const u=d(n(D),m(two,E));if(cmp(u,L)>0&&cmp(u,H)<0){req(cmp(evalAt(u),cap)<=0,"quadratic stationary cap");interiorChecks++;}}return;}
   const delta=s(p(E,2),m(three,m(F,D)));if(cmp(delta,zero)<=0)return;
   const denom=m(three,F),u=[d(n(E),denom),d(R(-1),denom)];
   if(algebraSign([s(u[0],L),u[1]],delta)<=0||algebraSign([s(u[0],H),u[1]],delta)>=0)return;
   let val=algebraAdd(lift(A),algebraMul(u,algebraAdd(lift(D),algebraMul(u,algebraAdd(lift(E),algebraMul(u,lift(F),delta)),delta)),delta));
   val[0]=s(val[0],cap);req(algebraSign(val,delta)<=0,"cubic interior maximum");interiorChecks++;
 }
 const used=new Set, usedProfiles=new Set, usedNew=new Set;
 for(let k=0;k<leaves.length;k++){
   const leaf=leaves[k],[r0,r1,x0,x1]=rects[k];req(leaf.cap.length===29&&leaf.poly.length===29&&leaf.chain.length>0,"leaf payload");let reach=0n;const local=new Set;
   for(const [i,j,w0,l0,h0] of leaf.chain){
     req(Number.isInteger(i)&&Number.isInteger(j)&&i>=0&&j>=i&&j<29,"chain index");const w=BigInt(w0),l=BigInt(l0),h=BigInt(h0);req(w>=0n&&w<=W&&l===reach&&l<h&&h<=tMax,"chain domain");reach=h;
     if(w<W)local.add(i);if(w>0n)local.add(j);
     const U=R(w,W),V=s(one,U),P=profiles[i],T=profiles[j],mix=(u,v)=>a(m(V,u),m(U,v)),aa=mix(P.a,T.a),ell=mix(P.l,T.l),A=mix(P.A,T.A),beta=mix(P.b,T.b);
     req(cmp(aa,zero)>0&&cmp(A,zero)>0,"quadratic positive");
     const off=s(m(two,mix(d(p(P.b,2),P.E),d(p(T.b,2),T.E))),d(m(two,p(beta,2)),A));
     const C=mix(R(BigInt(leaf.cap[i]),Q),R(BigInt(leaf.cap[j]),Q));
     for(const z of [R(l,Q),R(h,Q)]){const val=a(s(m(aa,p(z,2)),m(two,m(ell,z))),s(C,off)),slack=s(norm,val);req(cmp(slack,zero)>0,"strict chain endpoint");if(minSlack===null||cmp(slack,minSlack)<0)minSlack=slack;chainEndpoints++;}
   }
   req(reach===tMax,"chain end");
   for(const i of local){usedProfiles.add(i-1);const cap=R(BigInt(leaf.cap[i]),Q);capCount++;
     if(i===0){req(leaf.poly[i]===-1&&cmp(m(e,p(rho,2)),cap)<=0,"elementary cap");elementary++;continue;}
     const id=i-1,j=leaf.poly[i];req(Number.isInteger(j)&&j>=0&&j<data[id].polys.length,"polynomial index");used.add(id+":"+j);if(j>=originalLengths[id])usedNew.add(id+":"+j);
     const [a0,a2,a4,a6]=data[id].polys[j].map(parse),P=profiles[i];req(cmp(a6,zero)>=0&&cmp(P.delta,zero)>=0,"moment signs");
     const A=a(a(a0,P.extra),allow),D=s(m(a2,p(P.delta,2)),P.delta),L=p(R(r0,B),2),H=p(R(r1,B),2);
     for(const x of [R(x0,B),R(x1,B)]){
       const m4=a(two,p(x,2)),m6=a(a(R(6),m(R(9),p(x,2))),m(c,p(x,3)));
       checkCubic(A,D,m(m(a4,p(P.delta,4)),m4),m(m(a6,p(P.delta,6)),m6),L,H,cap);
     }
   }
 }
 return{pass:true,leaves:leaves.length,sweepSlabs:sorted.length-1,sweepSegments:sweep,area:String(area),usedCapChecks:capCount,elementary,cubics,cubicEndpointChecks:endpointChecks,interiorChecks,chainEndpoints,minStrictSlack:str(minSlack),usedProfiles:Array.from(usedProfiles).sort((a,b)=>a-b),usedPolys:Array.from(used).sort(),usedNew:Array.from(usedNew).sort(),originalLengths,target:meta.target,scope:"Independent exact algebraic stationary maximum, sweep rectangle tiling, and rational endpoint chain verification; assumes price-majorant and universal premises"};
}
export {replayFrozenCover};
