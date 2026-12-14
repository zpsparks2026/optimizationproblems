function verify(data,packet,leaves,mutation="none"){
const g=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};
const R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b===0n)throw Error("zero denominator");if(b<0n){a=-a;b=-b}let q=g(a,b);return[a/q,b/q]};
const P=x=>{let s=String(x);if(s.includes("/"))return R(...s.split("/"));let z=s.match(/^(-?)(\d*)(?:\.(\d*))?$/);if(!z)throw Error("decimal");return R(BigInt(z[1]+(z[2]||"0")+(z[3]||"")),10n**BigInt((z[3]||"").length))};
const add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),pow=(a,k)=>R(a[0]**BigInt(k),a[1]**BigInt(k)),C=(a,b)=>a[0]*b[1]-b[0]*a[1],sum=xs=>xs.reduce(add,R(0)),avg=(a,b)=>div(add(a,b),R(2)),fmt=a=>a.join("/");
const req=(v,msg)=>{if(!v)throw Error(msg)},z=R(0),one=R(1),two=R(2),three=R(3),e=P(".7414"),e0=P(".74"),de=sub(e,e0),rho=P(".97745823"),c=P("49.42288923"),eps=P(".0000001"),B=1048576n,Q=100000000000n,W=1000000000n;
const target=mutation==="target"?P("1.400961"):P("1.400960"),norm=div(one,target),rMax=(rho[0]*B+rho[1]-1n)/rho[1],xMax=31n*B/4n,tMax=88622700000n;
req(data.length===28&&leaves.length===135&&packet.meta.target==="1.40096","scope");
req(packet.meta.B===String(B)&&packet.meta.Q===String(Q)&&packet.meta.weightDenominator===String(W),"scale");
req(C(mul(R(4),pow(R(tMax,Q),2)),R(355,113))>0&&xMax*xMax>=60n*B*B,"domain bounds");
let pol=data.map(x=>x.polys.map(y=>y.map(P)));
for(let a of packet.added){req(Number.isInteger(a.id)&&a.id>=0&&a.id<28&&a.even.length===4,"added polynomial");pol[a.id].push(a.even.map(P))}
let rect=leaves.map(l=>l.r.map(BigInt)),area=0n,pairs=0;
for(let i=0;i<rect.length;i++){let [a,b,c,d]=rect[i];req(a>=0n&&b>a&&b<=rMax&&c>=0n&&d>c&&d<=xMax,"rectangle");area+=(b-a)*(d-c);for(let j=0;j<i;j++){let [a2,b2,c2,d2]=rect[j];req(b<=a2||b2<=a||d<=c2||d2<=c,"rectangle overlap");pairs++}}
req(area===rMax*xMax,"rectangle area");
const profile=[{a:one,A:e,ell:z,beta:z,pen:e,shift:z,delta:z},...data.map(g=>({a:g.transfer?sub(one,de):one,A:g.transfer?add(e0,mul(two,de)):e,ell:P(g.ell),beta:P(g.beta),pen:g.transfer?e0:e,shift:g.transfer?de:z,delta:P(g.delta)}))];
let cubics=0,bernsteinLeaves=0,subdivisions=0,maxDepth=0,chains=0,endpoints=0,used=0,elem=0,min=null,minBern=null;
function polyAt(co,x){return co.reduceRight((r,v)=>add(v,mul(r,x)),z)}
function bern(co,l,h,cap){
 cubics++;
 const d=sub(h,l),der=[co[1],mul(two,co[2]),mul(three,co[3])],lo=polyAt(co,l),hi=polyAt(co,h);
 const init=[lo,add(lo,div(mul(d,polyAt(der,l)),three)),sub(hi,div(mul(d,polyAt(der,h)),three)),hi];
 const walk=(b,depth)=>{req(depth<=30,"Bernstein depth");if(b.every(x=>C(x,cap)<=0)){bernsteinLeaves++;maxDepth=Math.max(maxDepth,depth);for(const x of b){let m=sub(cap,x);if(minBern===null||C(m,minBern)<0)minBern=m}return}
 req(C(b[0],cap)<=0&&C(b[3],cap)<=0,"Bernstein actual endpoint");
 subdivisions++;let a=avg(b[0],b[1]),c=avg(b[1],b[2]),d=avg(b[2],b[3]),ac=avg(a,c),cd=avg(c,d),mid=avg(ac,cd);
 walk([b[0],a,ac,mid],depth+1);walk([mid,cd,d,b[3]],depth+1)
 };walk(init,0)
}
for(let k=0;k<leaves.length;k++){
 const leaf=leaves[k],[r0,r1,x0,x1]=rect[k];req(leaf.cap.length===29&&leaf.poly.length===29&&leaf.chain.length>0,"leaf");
 let reach=0n,local=new Set;
 for(let j=0;j<leaf.chain.length;j++){
  const [i,h,w0,l0,h0]=leaf.chain[j],w=BigInt(w0),l=BigInt(l0)+(mutation==="gap"&&k===0&&j===0?1n:0n),u=BigInt(h0);
  req(Number.isInteger(i)&&Number.isInteger(h)&&i>=0&&h>=i&&h<29&&w>=0n&&w<=W&&l===reach&&u>l&&u<=tMax,"chain gap/index");
  reach=u;if(w<W)local.add(i);if(w>0n)local.add(h);chains++;
  const v=R(w,W),q=sub(one,v),mix=(a,b)=>add(mul(q,a),mul(v,b)),p=profile[i],p2=profile[h];
  const A=mix(p.A,p2.A),bb=mix(p.beta,p2.beta),a=mix(p.a,p2.a),ell=mix(p.ell,p2.ell);
  req(C(A,z)>0&&C(a,z)>0,"concavity/convexity");
  const cap=mix(R(BigInt(leaf.cap[i]),Q),R(BigInt(leaf.cap[h]),Q));
  const constant=sub(cap,mul(two,mix(div(pow(p.beta,2),p.pen),div(pow(p2.beta,2),p2.pen))));
  for(const t of [R(l,Q),R(u,Q)]){
   const q0=add(constant,sub(mul(a,pow(t,2)),mul(two,mul(ell,t))));
   // Direct discriminant of norm - q0 + A b^2 - 2 sqrt(2) bb b.
   const disc=sub(mul(mul(R(4),A),sub(norm,q0)),mul(R(8),pow(bb,2)));
   req(C(disc,z)>0,"strict endpoint discriminant");
   const margin=div(disc,mul(R(4),A));if(min===null||C(margin,min)<0)min=margin;endpoints++;
  }
 }
 req(reach===tMax,"chain end");
 for(let i of local){
  used++;let cap=R(BigInt(leaf.cap[i]),Q);if(mutation==="cap"&&k===0)cap=z;
  if(i===0){req(leaf.poly[i]===-1&&C(mul(e,pow(rho,2)),cap)<=0,"elementary cap");elem++;continue}
  let j=leaf.poly[i],p=profile[i];req(Number.isInteger(j)&&j>=0&&j<pol[i-1].length,"polynomial locator");
  let [a0,a2,a4,a6]=pol[i-1][j];req(C(a6,z)>=0&&C(p.delta,z)>=0,"moment signs");
  let A=add(add(a0,p.shift),eps),D=sub(mul(a2,pow(p.delta,2)),p.delta),L=pow(R(r0,B),2),H=pow(R(r1,B),2);
  for(const x of [R(x0,B),R(x1,B)]){
   let E=mul(mul(a4,pow(p.delta,4)),add(two,pow(x,2)));
   let F=mul(mul(a6,pow(p.delta,6)),sum([R(6),mul(R(9),pow(x,2)),mul(c,pow(x,3))]));
   bern([A,D,E,F],L,H,cap);
  }
 }
}
req(mutation!=="none"||fmt(min)===packet.meta.minStrictSlack,"exact minimum discrepancy");
return{rectangles:rect.length,nonoverlapPairs:pairs,area:String(area),chains,endpoints,used,elem,cubics,bernsteinLeaves,subdivisions,maxDepth,minStrictSlack:fmt(min),minBernsteinSlack:fmt(minBern)}
}
export {verify};
