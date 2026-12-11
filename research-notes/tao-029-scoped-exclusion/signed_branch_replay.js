"use strict";
function build(){
 const abs=n=>n<0n?-n:n,gcd=(a,b)=>b?gcd(b,a%b):abs(a),Q=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero");if(d<0n){n=-n;d=-d}let g=gcd(n,d);return[n/g,d/g]},add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),neg=x=>Q(-x[0],x[1]),sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),div=(x,y)=>Q(x[0]*y[1],x[1]*y[0]),cmp=(x,y)=>x[0]*y[1]-y[0]*x[1],sq=x=>mul(x,x),max=(x,y)=>cmp(x,y)>=0n?x:y,fmt=x=>`${x[0]}/${x[1]}`,ok=(v,m)=>{if(!v)throw Error(m)};
 const V=Q(9649499849332599n,800000000000000n),S2=Q(9,20),Supper=Q(671,1000),D=100000n,zero=Q(0),C0=Q(4,5);
 ok(cmp(sq(Supper),S2)>0n,"S upper");
 function above(k,t){let w=k*k;if(5n*w>=4n*D*D)return true;if(20n*w< D*D)return false;let p=t[1]*(15n*k**3n-6n*k*D*D)-8n*D**3n*t[0],T=4n*D*D-5n*w;return p>0n&&3n*p*p>t[1]**2n*T**3n}
 function endpoint(t){if(t[0]>=0n&&cmp(sq(t),S2)>=0n){let k=89443n;ok(5n*k*k>4n*D*D&&5n*(k-1n)**2n<4n*D*D,"global radius");return [Q(k,D),k,"global"]}ok(cmp(sq(t),S2)<=0n,"target outside global range");let lo=0n,hi=D;while(hi-lo>1n){let m=(lo+hi)/2n;if(above(m,t))hi=m;else lo=m}ok(above(hi,t)&&!above(hi-1n,t),"root outward bracket");return [Q(hi,D),hi,"inverse"] }
 const qbins=[[Q(0),Q(1),Q(0),Q(1)],[Q(1),Q(4),Q(1),Q(2)],[Q(4),Q(9),Q(2),Q(3)],[Q(9),V,Q(3),Q(34731,10000)]];
 ok(cmp(sq(Q(12,5)),mul(S2,V))>0n,"ratio cover");
 let rows=[],empty=[],raw=[];
 for(let i=0;i<qbins.length;i++){let [L,U,l0,u]=qbins[i];ok(cmp(sq(l0),L)<=0n&&cmp(sq(u),U)>=0n,"sqrt enclosure");
 for(let j=0;j<12;j++){let r0=Q(j,5),r1=Q(j+1,5);
  if(cmp(sq(r0),mul(S2,U))>0n){empty.push({i,j,L:fmt(L),U:fmt(U),r0:fmt(r0),r1:fmt(r1)});continue}
  let l=max(l0,div(r0,Supper));ok(cmp(l,u)<=0n,"sqrt interval");
  let s0=div(r0,u),s1=l[0]===0n?Supper:div(r1,l);ok(cmp(sq(s0),S2)<=0n,"lower skew");
  let [a,ak,am]=endpoint(neg(s0)),[bb,bk,bm]=endpoint(s1),c=sq(bb);
  ok(cmp(bb,a)>=0n,"signed ordering");
  let A=mul(a,u),B=mul(bb,u),delta=null,gamma=null;
  if(l[0]>0n){delta=div(sub(sq(bb),sq(a)),add(div(a,l),div(bb,u)));gamma=add(sq(a),div(mul(delta,a),l));
   ok(cmp(gamma,sub(sq(bb),div(mul(delta,bb),u)))===0n,"balanced endpoint");
   ok(cmp(delta,zero)>=0n&&cmp(gamma,sq(a))>=0n&&cmp(gamma,c)<=0n,"secant feasibility");
  }
  let row={i,j,q2:[fmt(L),fmt(U)],ratio:[fmt(r0),fmt(r1)],sqrt:[fmt(l),fmt(u)],skew:[fmt(s0),fmt(s1)],normalized_negative:fmt(a),normalized_positive:fmt(bb),inverse_grid:[ak.toString(),bk.toString()],inverse_mode:[am,bm],radius_sq:fmt(c),absolute_negative:fmt(A),absolute_positive:fmt(B),delta:delta?fmt(delta):null,gamma:gamma?fmt(gamma):null};
  rows.push(row);raw.push({i,j,L,U,r0,r1,l,u,a,bb,c,A,B,delta,gamma});
 }}
 // Independent adversarial enumeration of rational trace-zero spectra across the entire variance/skew cover.
 let spectra=0,components=0,weighted=0,secant=0,used=new Set(),globalSkew=0;
 for(let x=-6;x<=6;x++)for(let y=x;y<=6;y++)for(let z=y;z<=6;z++)for(let v=z;v<=6;v++){
  let w=-x-y-z-v;if(w<v||w>6)continue;let xs=[x,y,z,v,w].map(BigInt),n2=xs.reduce((a,t)=>a+t*t,0n),n3=xs.reduce((a,t)=>a+t**3n,0n);if(!n2)continue;
  for(let den=1n;den<=8n;den++){let q2=Q(n2,den**2n),q3=Q(n3,den**3n);if(cmp(q2,V)>0n)continue;let sign=n3<0n?-1n:1n,q3p=Q(abs(n3),den**3n),rr=div(q3p,q2);
   ok(cmp(sq(q3p),mul(S2,mul(q2,sq(q2))))<=0n,"global skew");globalSkew++;
   let eligible=raw.filter(row=>cmp(q2,row.L)>=0n&&cmp(q2,row.U)<=0n&&cmp(rr,row.r0)>=0n&&cmp(rr,row.r1)<=0n);
   ok(eligible.length>0,"branch coverage");spectra++;
   for(let row of eligible){used.add(`${row.i}:${row.j}`);for(let t of xs){let e=Q(sign*t,den);ok(cmp(sq(e),mul(row.c,q2))<=0n,"radius");components++;ok(cmp(sq(e),add(mul(sub(row.B,row.A),e),mul(row.A,row.B)))<=0n,"absolute secant");secant++;
    if(row.delta){ok(cmp(sq(e),add(mul(row.delta,e),mul(row.gamma,q2)))<=0n,"true-q2 secant");weighted++}
   }}
  }
 }
 // Localizer-level negative control: at zero Rayleigh quotient the old radius c*q2 permits equality, while the balanced secant with gamma<c rejects it.
 let example=raw.find(row=>row.i===2&&row.j===0),gap=sub(example.c,example.gamma);ok(cmp(gap,zero)>0n,"strict control");
 let strict=raw.filter(x=>x.gamma&&cmp(x.gamma,x.c)<0n).length;
 return {schema:"falsifai.tao29.signed-radius-branch-table.v1",variance_cap:fmt(V),ratio_max:"12/5",grid_den:D.toString(),rows,empty,checks:{total_rectangles:48,viable_rectangles:rows.length,empty_rectangles:empty.length,true_q2_secants:raw.filter(x=>x.gamma).length,strict_secants:strict,spectra,globalSkew,covered_rectangles:used.size,radius_component_checks:components,absolute_secant_checks:secant,true_q2_component_checks:weighted,negative_controls:1,example:{i:2,j:0,c:fmt(example.c),delta:fmt(example.delta),gamma:fmt(example.gamma),gap:fmt(gap)}}};
}
console.log(JSON.stringify(build(),null,2));
