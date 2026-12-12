'use strict';
const P=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const E=[[1,3,2,4,5],[0,3,2,5,4],[0,4,1,5,3],[0,1,4,5,2],[0,2,3,5,1],[1,2,3,4,0]];
function ok(x,m){if(!x)throw Error(m)}

function max3(n,d){ok(d>0n,"den");if(n < -d)return 1;if(2n*n < -d)return 2;if(3n*n < -d)return 3;if(n<0n)return 4;if(3n*n>=d){ok(5n*n<2n*d,"outside A3 table");return 9}if((7n*n+d)**2n>=8n*d*d)return 8;if(3n*n**3n-9n*n*n*d-3n*n*d*d+d**3n<=0n)return 7;return 6}

function single(q,d){return q>d?0:q===d?1:max3(d-2n*q,2n*(d-q))}

function cap(t,D,l,h,kind){
 if(t===-D)return 0;
 let [T,S,L,H]=[t,D,l,h].map(BigInt);
 let den=2n*S*(S*S-T*T),X=(L+H)**2n*(S-T),Y=(H-L)**2n*(S+T),q=X+Y;
 let m=single(q,den);if(kind==="oriented")return m;if(m===0)return 0;if(q===den)return 1;
 let sym=single(2n*L*L,S*(S+T)),cross=max3(den-2n*X+2n*Y,2n*(den-q));
 let k=Math.min(sym,2*m,cross);while(k>0&&2n*(BigInt(k*k)*X+BigInt(k%2)*Y)>BigInt(k*(k+1))*den)k--;
 return k
}

function check(N,D,box,r){
 ok(Number.isSafeInteger(N)&&N>=4&&N<=1000,"N");
 ok(Number.isSafeInteger(D)&&D>=2&&D<=1e9&&D%2===0,"D");
 ok(box.length===6&&box.every(z=>z.length===2&&z.every(Number.isSafeInteger)&&-D<=z[0]&&z[0]<=z[1]&&2*z[1]<=D),"box");
 ok([r.a,r.b,r.l,r.h].every(Number.isSafeInteger)&&-D<=r.a&&r.a<=r.b&&2*r.b<=D&&5*r.l>=2*D&&r.l<=r.h&&2*r.h<=D,"row");
 if(r.kind==="robust")ok(5*r.a>=2*D&&10000*r.h>=4999*D&&r.l===r.h&&[[2,1,1],[10,8,3],[5,5,1],[7,8,1]].some(x=>x.join()===r.c.join()),"robust scope");
 else ok(["union","oriented"].includes(r.kind)&&["F","G"].includes(r.form),"row kind")
}

function flags(mid2,D,r){return [mid2>=2*r.l?1:0,mid2>=2*r.h?1:0,mid2>=2*r.a&&mid2<=2*r.b?1:0]}

function states(lo,hi,D,r){
 let xs=[...new Set([lo,hi,...[r.l,r.h,r.a,r.b].filter(z=>lo<=z&&z<=hi)])].sort((a,b)=>a-b), m=new Map();
 const add=(mid2,right)=>{let f=flags(mid2,D,r);let M=f[2]&&r.kind!=="robust"?cap(right,D,r.l,r.h,r.kind):0,k=f.join();let old=m.get(k);if(!old||M>old[3])m.set(k,[...f,M]);};
 for(let i=0;i<xs.length;i++){add(2*xs[i],xs[i]);if(i+1<xs.length)add(xs[i]+xs[i+1],xs[i+1])}return [...m.values()]
}

function scalar(N,M,A,B,form){return form==="F"?2*M-(N-2)*(A+B):(M-1)*(A+B)-2*(N-3)*A*B}

function anchor(N,S,e,r){
 let T=S[e];if(!T[2])return 0;let [a,b,c,d,f]=E[e].map(i=>S[i]);
 if(r.kind==="robust"){let A=a[1]*b[1],B=c[1]*d[1],[u,v,w]=r.c;return v*(A+B)+(N-3)*(w-u*f[1])*A*B}
 if(r.kind==="oriented")return scalar(N,T[3],a[0]*b[1],c[0]*d[1],r.form)+scalar(N,T[3],a[1]*b[0],c[1]*d[0],r.form);
 let A=a[0]*b[0]*(a[1]||b[1]),B=c[0]*d[0]*(c[1]||d[1]);return scalar(N,T[3],A,B,r.form)
}

function compileCell(N,D,box,r){
 check(N,D,box,r);
 if(!box.some(([x,y])=>x<=r.b&&y>=r.a))return {upper:0,separate:0,states:0};
 let L=box.map(([x,y])=>states(x,y,D,r)),S=Array(6),upper=-Infinity,each=Array(6).fill(-Infinity),count=0;
 function rec(j){if(j===6){let sum=0;for(let e=0;e<6;e++){let v=anchor(N,S,e,r);sum+=v;each[e]=Math.max(each[e],v)}upper=Math.max(upper,sum);count++;return}for(let s of L[j]){S[j]=s;rec(j+1)}}
 rec(0);return {upper,separate:each.reduce((a,b)=>a+b,0),states:count}
}

function point(N,D,x,r){
 let M=Array.from({length:4},()=>Array(4).fill(D));P.forEach(([i,j],z)=>M[i][j]=M[j][i]=x[z]);
 let out=0;for(let [i,j] of P){let t=M[i][j];if(t<r.a||t>r.b)continue;let [k,m]=[0,1,2,3].filter(v=>v!==i&&v!==j);
 if(r.kind==="robust"){let A=+(M[i][k]>=r.h&&M[j][k]>=r.h),B=+(M[i][m]>=r.h&&M[j][m]>=r.h),C=+(M[k][m]>=r.h),[c,a,b]=r.c;out+=a*(A+B)+(N-3)*(b-c*C)*A*B;continue}
 let v=cap(t,D,r.l,r.h,r.kind);const I=(z,l,h)=>+(M[i][z]>=l&&M[j][z]>=h);
 if(r.kind==="oriented"){out+=scalar(N,v,I(k,r.l,r.h),I(m,r.l,r.h),r.form)+scalar(N,v,I(k,r.h,r.l),I(m,r.h,r.l),r.form)}
 else {let f=z=>+(Math.min(M[i][z],M[j][z])>=r.l&&Math.max(M[i][z],M[j][z])>=r.h);out+=scalar(N,v,f(k),f(m),r.form)}
 }return out
}

function configurations(D){
 let R=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let a of [-1,1])for(let b of [-1,1]){let x=Array(5).fill(0);x[i]=a;x[j]=b;R.push(x)}
 let G=R.map(v=>R.map(w=>D/2*v.reduce((s,x,i)=>s+x*w[i],0))),m=new Map();
 for(let a=0;a<40;a++)for(let b=a+1;b<40;b++)for(let c=b+1;c<40;c++)for(let d=c+1;d<40;d++){let z=[a,b,c,d],x=P.map(([i,j])=>G[z[i]][z[j]]),k=x.join();m.set(k,(m.get(k)||0)+1)}
 return [...m].map(([k,n])=>[k.split(",").map(Number),n])
}

function rows(D,ts){
 ok(D%10000===0,"demo row scale must be multiple of 10000");let out=[],bounds=ts.map((t,i)=>[i?(ts[i-1]+t)/2:-D,i+1<ts.length?(t+ts[i+1])/2:D/2]);
 for(let [a,b] of bounds){ok(Number.isInteger(a)&&Number.isInteger(b),"scale midpoint");
 for(let [l,h] of [[40,49],[40,50],[45,49],[45,50]])for(let kind of ["union","oriented"])for(let form of ["F","G"]){out.push({a,b,l:D*l/100,h:D*h/100,kind,form})}
 let aa=Math.max(a,2*D/5);if(aa<=b)for(let h of [4999*D/10000,D/2])for(let c of [[2,1,1],[10,8,3],[5,5,1],[7,8,1]])out.push({a:aa,b,l:h,h,kind:"robust",c})
 }return out
}

function test(W){
 let mono=0,capchecks=0;
 for(let l=40;l<=50;l++)for(let h=l;h<=50;h++)for(let kind of ["union","oriented"]){let last=0;for(let t=-100;t<=50;t++){let m=cap(t,100,l,h,kind);ok(m>=last,"monotonic");last=m;mono++;}}
 let D=20000,atoms=configurations(D),R=rows(D,[-D,-D/2,0,D/2]),pt=0,boxes=0,jointGain=0,statesCount=0,actual=0;
 for(let r of R){let sum=0,up=0;for(let [x,n] of atoms){let v=point(40,D,x,r),p=compileCell(40,D,x.map(t=>[t,t]),r);ok(p.upper===v,"singleton equality");pt++;sum+=v*n;let b=x.map(t=>[Math.max(-D,t-2),Math.min(D/2,t+2)]),q=compileCell(40,D,b,r);ok(q.upper>=v&&q.separate>=q.upper,"box envelope");if(q.separate>q.upper)jointGain++;statesCount+=q.states;boxes++;up+=q.upper*n}ok(sum>=0&&up>=sum,"D5 global");actual++}
 let seed=29;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n};
 let stress=0,loose=0,control=null;
 for(let z=0;z<300;z++){let r=R[rnd(R.length)],b=P.map(()=>{let x=-D+rnd(3*D/2+1),w=rnd(3000);return [Math.max(-D,x-w),Math.min(D/2,x+w)]});let q=compileCell(43,D,b,r),mid=b.map(([a,c])=>Math.floor((a+c)/2));let v0=point(43,D,mid,r);ok(q.upper>=v0,"center domination");if(q.separate>q.upper)jointGain++;for(let k=0;k<24;k++){let x=b.map(([a,c])=>a+rnd(c-a+1)),v=point(43,D,x,r);ok(q.upper>=v,"stress domination");if(v>v0&&!control)control={row:r,box:b,mid,midValue:v0,point:x,pointValue:v,upper:q.upper};stress++;}}
 ok(control,"nearest-center negative control");
 let historical=[];
 for(let [name,w] of W){let D=20000*w.den,scale=D/w.den,aa=w.support.map(a=>[a.slice(0,6).map(t=>t*scale),BigInt(a[6])]),ts=[...new Set(aa.flatMap(a=>a[0]))].sort((a,b)=>a-b),R=rows(D,ts),results=[];
 for(let radius of [0,D/20000,D/10000,D/1000]){let neg=0,negSep=0,worst=null,worstRow=null,cells=0,gains=0;
 for(let r of R){let v=0n,s=0n,base=0n;for(let [x,n] of aa){let b=x.map(t=>[Math.max(-D,t-radius),Math.min(D/2,t+radius)]);if(!b.some(([a,c])=>a<=r.b&&c>=r.a))continue;let q=compileCell(w.N,D,b,r),p=point(w.N,D,x,r);ok(q.upper>=p&&q.separate>=q.upper,"historical upper");if(radius===0)ok(q.upper===p,"historical singleton");v+=BigInt(q.upper)*n;s+=BigInt(q.separate)*n;base+=BigInt(p)*n;cells++;if(q.upper<q.separate)gains++}ok(v>=base&&s>=v,"weighted domination");if(v<0n)neg++;if(s<0n)negSep++;if(worst===null||v<worst){worst=v;worstRow=r}}
 results.push({radius:radius+"/"+D,rows:R.length,negativeJoint:neg,negativeSeparate:negSep,worst:String(worst),worstRow,cells,gains})}historical.push({name,atoms:aa.length,weightDen:w.weights_den,results})}
 return {monotonicityChecks:mono,D5:{quartets:atoms.reduce((s,a)=>s+a[1],0),distinctOrderedAtoms:atoms.length,rows:actual,singletonChecks:pt,boxChecks:boxes,enumeratedStates:statesCount},stressChecks:stress,jointTighterCases:jointGain,negativeControl:control,historical}
}
module.exports={compileCell,point,cap,rows,configurations};
if(require.main===module){const fs=require('fs');let W=process.argv.slice(2).map(f=>[require('path').basename(f).replace('_WITNESS.json',''),JSON.parse(fs.readFileSync(f,'utf8'))]);console.log(JSON.stringify(test(W),null,2));}
