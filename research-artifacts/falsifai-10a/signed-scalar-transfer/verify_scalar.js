'use strict';
// Independently authored directed Q256 scalar/LDL replay. No graph optimization.
function verifyScalar(H, C, W) {
 const Q=1n<<256n, zero=[0n,0n], one=[Q,Q];
 const fail=(v,m)=>{if(!v)throw Error(m)};
 const min=a=>a.reduce((x,y)=>x<y?x:y), max=a=>a.reduce((x,y)=>x>y?x:y);
 const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
 function frac(s){fail(typeof s==='string'&&/^-?(0|[1-9][0-9]*)(\/[1-9][0-9]*)?$/.test(s),'bad rational '+s);const t=s.split('/');return [BigInt(t[0]),t.length===2?BigInt(t[1]):1n]}
 function eq(a,b){a=frac(a);b=frac(b);return a[0]*b[1]===b[0]*a[1]}
 function floor(n,d){fail(d!==0n,'zero denominator');if(d<0n){n=-n;d=-d}const q=n/d;return n<0n&&n%d!==0n?q-1n:q}
 const ceil=(n,d)=>-floor(-n,d), rat=(n,d=1n)=>[floor(n*Q,d),ceil(n*Q,d)], I=n=>rat(BigInt(n)), R=s=>rat(...frac(s));
 const add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b));
 function mul(a,b){const v=a.flatMap(x=>b.map(y=>x*y));return [floor(min(v),Q),ceil(max(v),Q)]}
 function div(a,b){fail(b[1]<0n||b[0]>0n,'zero in divisor');const l=[],h=[];for(const x of a)for(const y of b){l.push(floor(x*Q,y));h.push(ceil(x*Q,y))}return [min(l),max(h)]}
 function isqrt(n){fail(n>=0n,'negative sqrt');if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){const y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
 function sqrt(a){fail(a[0]>=0n,'sqrt domain');return [isqrt(a[0]*Q),isqrt(a[1]*Q)+1n]}
 const sum=a=>a.reduce(add,zero), scale=(a,n)=>mul(a,I(n)), sq=a=>mul(a,a), ser=a=>a.map(String);
 function atan(q,n){const x=rat(1n,BigInt(q)),xx=sq(x);let term=x,s=zero;for(let k=0;k<n;k++){let a=div(term,I(2*k+1));s=k%2?sub(s,a):add(s,a);term=mul(term,xx)}let rem=div(term,I(2*n+1))[1];return add(s,n%2?[-rem,0n]:[0n,rem])}
 const pi=sub(scale(atan(5,112),16),scale(atan(239,48),4));
 const sqrt2pi=sqrt(div(I(2),pi)), erfcst=div(I(2),sqrt(pi));
 function cosine(x){fail(x[0]>=0n&&x[1]<2n*Q,'cos domain');let xx=sq(x),t=one,s=one;for(let k=1;k<=64;k++){t=div(mul(t,xx),I(2*k*(2*k-1)));s=k%2?sub(s,t):add(s,t)}return add(s,[-div(mul(t,xx),I(130*129))[1],0n])}
 function atanh2(z){fail(z[0]>=0n&&z[1]<Q,'atanh domain');const zz=sq(z);let p=z,s=zero;for(let k=0;k<112;k++){s=add(s,div(p,I(2*k+1)));p=mul(p,zz)}return scale(add(s,[0n,div(p,mul(I(225),sub(one,zz)))[1]]),2)}
 const log2=atanh2(rat(1n,3n));
 function minusLog(x){fail(x[0]>0n&&x[1]<Q,'log domain');let k=0,m=x;while(m[0]<Q/2n){m=scale(m,2);k++;fail(k<1024,'log scaling')};return add(scale(log2,k),atanh2(div(sub(one,m),add(one,m))))}
 function erf(x){fail(x[0]>=0n&&x[1]<=4n*Q,'erf domain');let xx=sq(x),t=x,s=zero;for(let k=0;k<192;k++){const a=div(t,I(2*k+1));s=k%2?sub(s,a):add(s,a);t=div(mul(t,xx),I(k+1))}return mul(erfcst,add(s,[0n,div(t,I(385))[1]]))}
 let counts={rows:0,caps:0,signPatterns:0,positiveLDL:0,pivots:0,panels:0,tangents:0,sourceReceiptReads:0};let globalPivot=null;
 function LDL(A){const n=A.length;fail(A.every(r=>r.length===n),'matrix shape');const L=Array.from({length:n},()=>Array(n).fill(zero)),D=[];for(let i=0;i<n;i++){L[i][i]=one;for(let j=0;j<i;j++){let v=A[i][j];for(let k=0;k<j;k++)v=sub(v,mul(mul(L[i][k],D[k]),L[j][k]));L[i][j]=div(v,D[j])}let d=A[i][i];for(let k=0;k<i;k++)d=sub(d,mul(sq(L[i][k]),D[k]));fail(d[0]>0n,'nonpositive LDL pivot '+i);D.push(d);counts.pivots++;globalPivot=globalPivot===null?d[0]:min([globalPivot,d[0]])}counts.positiveLDL++;return {L,D}}
 function triangular(F,v){const y=[];for(let i=0;i<v.length;i++){let a=v[i];for(let k=0;k<i;k++)a=sub(a,mul(F.L[i][k],y[k]));y.push(a)}return y}
 function inv(F,v,w=v){const a=triangular(F,v),b=triangular(F,w);return sum(a.map((x,i)=>div(mul(x,b[i]),F.D[i])))}
 // Independent antiperiodic sign enumeration with first sign fixed by global flip.
 function capMax(N,weights){fail(Number.isInteger(N)&&N>=3&&N<=15&&N%2===1&&weights.length===(N-1)/2,'cap shape');let w=weights.map(frac);let L=w.reduce((d,p)=>d*p[1]/gcd(d,p[1]),1n);w=w.map(([a,b])=>a*(L/b));let best=null;for(let mask=0;mask<2**(N-1);mask++){const s=Array.from({length:N},(_,i)=>i===0?1n:((mask>>(i-1))&1)?1n:-1n);let v=0n;for(let j=1;j<=w.length;j++)for(let i=0;i<N;i++)v+=w[j-1]*s[i]*s[(i+j)%N]*(i+j>=N?-1n:1n);best=best===null?v:max([best,v]);counts.signPatterns++}counts.caps++;return [best,L*BigInt(N)]}
 fail(H.degree===21&&Array.isArray(H.rows)&&H.rows.length===35,'source scope');
 const q=C.lower.q.map(R);fail(q.length===14&&eq(C.lower.q[0],'1')&&eq(C.lower.q[12],'0')&&eq(C.lower.q[13],'0')&&q.every(x=>x[0]>=-Q&&x[1]<=Q),'polynomial scope');
 const covers=C.lower.cover;fail(covers.length===22&&new Set(covers.map(x=>x.row)).size===22,'cover row set');
 fail(W.lower.cover.length===covers.length&&W.lower.cover.every(x=>covers.some(c=>c.row===x.row)),'source cover row set');
 const rows=[];let prev=[0n,1n],worst=0n,active=-1;const sPeano=sqrt(rat(13n,35n)),recip=R('56394851756937/100000000000000');
 for(const c of covers){const r=H.rows[c.row];fail(r&&r.index===c.row,'row index');const sc=R(c.scale),eta=c.repair.map(R);fail(sc[0]>0n&&eta.length===4&&eta.every(x=>x[0]>=0n),'repair or scale');
   const right=frac(c.right);fail(right[0]*prev[1]>prev[0]*right[1]&&right[0]<=right[1]&&Number.isSafeInteger(c.pieces)&&c.pieces>0&&c.pieces<=1000,'cover order');
   const start=rat(...prev),stop=rat(...right),step=div(sub(stop,start),I(c.pieces));
   let G=Array(42).fill(zero),B=zero;
   fail(r.angular.length===2&&new Set(r.angular.map(x=>x.N)).size===2,'cap count');
   for(const cap of r.angular){const {N,weights}=cap,[a,b]=capMax(N,weights);const wr=weights.map(frac),WL=wr.reduce((d,p)=>d*p[1]/gcd(d,p[1]),1n),wi=wr.map(([n,d])=>n*(WL/d));fail(wi[0]>=wi.slice(1).reduce((v,n)=>v+(n<0n?-n:0n),0n),'infinite angular tail dominance');B=add(B,rat(a,b));for(let j=1;j<=weights.length;j++){const co=cosine(div(scale(pi,j),I(N))),co2=sq(co),w=R(weights[j-1]);let p=co;for(let k=1;k<=41;k+=2){G[k]=add(G[k],mul(w,p));p=mul(p,co2)}}}
   G=G.map(x=>mul(sc,x));B=mul(sc,B);for(let k=23;k<=41;k+=2){const qq=k<=27?q[(k-1)/2]:zero;fail(G[k][0]>=max([qq[1],-qq[0]]),'signed high-degree domination row '+c.row+' degree '+k)}
   const mats=['H0','H1','K0','K1'].map(key=>{const M=r[key];fail(M.length===11&&M.every(row=>row.length===11),'block shape');return M.map((row,i)=>row.map((v,j)=>{fail(eq(v,M[j][i]),'source asymmetry');return mul(sc,R(v))}))});
   const beforeP=globalPivot;let rowMin=null;function checked(M){const F=LDL(M);const m=min(F.D.map(x=>x[0]));rowMin=rowMin===null?m:min([rowMin,m]);return F}
   mats.forEach(checked);
   function block(side,p,t,skip=0){const M=mats[2*side+p].slice(skip).map(a=>a.slice(skip));for(let j=skip;j<11;j++){const k=2*j+p+t;let d=zero;if(!(side===0&&k===1)){fail(k%2===1&&k<=41,'parity and total degree');let qq=k<=27?q[(k-1)/2]:zero;d=sub(side===0?qq:neg(qq),G[k])}M[j-skip][j-skip]=sub(add(M[j-skip][j-skip],eta[side*2+p]),d)}return M}
   for(let side=0;side<2;side++)for(let t=1;t<=21;t++)try{checked(block(side,1-t%2,t,side===0&&t===1?1:0))}catch(e){throw Error('row '+c.row+' side '+side+' t '+t+' '+e.message)}
   const HH=block(0,1,0),KK=block(1,1,0),D=checked(HH.slice(1).map(a=>a.slice(1))),K=checked(KK),g=HH[0].slice(1),lh=r.ell_h.map(x=>mul(sc,R(x))),lk=r.ell_k.map(x=>mul(sc,R(x)));
   const receipts=W.lower.fibre_receipts[c.row];fail(Array.isArray(receipts)&&receipts.length===3,'source receipt shape');counts.sourceReceiptReads+=3;
   const [base,e,t]=receipts.map(R);fail(sub(e,t)[0]>=0n&&t[0]>=0n,'analytic receipt order');
   const fibre=add(base,add(t,mul(sPeano,sub(e,t))));
   const aa=sum([mul(sc,[fibre[1],fibre[1]]),eta[1],B,inv(D,lh.slice(1)),inv(K,lk)]);
   const bb=mul(sub(scale(sub(lh[0],inv(D,g,lh.slice(1))),2),mul(sc,R(r.t))),sqrt2pi);
   const cc=mul(sum([one,neg(G[1]),neg(HH[0][0]),inv(D,g)]),div(I(2),pi));
   const charges=[zero,sub(eta[0],eta[1]),sub(eta[2],eta[1]),sub(eta[3],eta[1]),scale(sub(div(sum(eta),I(4)),eta[1]),2)],extra=[max(charges.map(a=>a[0])),max(charges.map(a=>a[1]))];
   let rowWorst=null,rowPanel=-1;
   for(let k=0;k<c.pieces;k++){const l=add(start,scale(step,k)),h=add(start,scale(step,k+1));let tangent=null;if(extra[1]>0n){const m=div(add(l,h),I(2)),z=minusLog(m),p=erf(sqrt(z)),dp=neg(div(one,sqrt(mul(pi,z))));tangent={m,p,dp};counts.tangents++}
     function endpoint(x){let v=add(aa,mul(x,add(bb,mul(cc,x))));if(tangent){const {m,p,dp}=tangent;v=add(v,mul(extra,add(p,mul(dp,sub(x,m)))))}return v[1]}
     const u=max([endpoint(l),endpoint(h)])+mul([0n,max([0n,-cc[0]])],div(sq(step),I(4)))[1];
     if(rowWorst===null||u>rowWorst){rowWorst=u;rowPanel=k}counts.panels++;
   }
   
   rows.push({row:c.row,pieces:c.pieces,panel:rowPanel,upperQ256:String(rowWorst),minPivotQ256:String(rowMin),aa:ser(aa),bb:ser(bb),cc:ser(cc),extra:ser(extra)});
   if(rowWorst>worst){worst=rowWorst;active=c.row}prev=right;counts.rows++;
 }
 fail(prev[0]===prev[1],'cover incomplete');
 const target=R(C.lower.norm_bound),frozen=frac(C.conditionalReciprocalLower12.includes('/')?C.conditionalReciprocalLower12:C.conditionalReciprocalLower12.replace('.','')+'/1000000000000');
 fail(worst<=target[0]&&worst<recip[0],'conditional target exceeded');fail(worst*frozen[0]<Q*frozen[1],'frozen reciprocal not established');
 return {scope:'conditional scalar/LDL transfer; graph base receipts not authenticated',counts,active,upperQ256:String(worst),minPivotQ256:String(globalPivot),pi:ser(pi),strictFrozenReciprocal:worst*frozen[0]<Q*frozen[1],targetPassed:true,upperDecimal55:String(ceil(worst*10n**55n,Q)),rows};
}
module.exports={verifyScalar};
if(require.main===module){
 const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto'),{losslessJSON,verifySourceLink}=require('./source_link.js');
 function pinned(file,sha){const b=fs.readFileSync(file);const h=crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');if(h!==sha)throw Error('Git blob mismatch '+file);return b.toString('utf8')}
 const [h,f,w]=process.argv.slice(2);if(!h||!f||!w)throw Error('usage: node verify_scalar.js lower_rows.json frozen_rows.json R2_witness.json');
 const H=JSON.parse(pinned(h,'c68a352cd9af31f7d741914d3dd888058f2b92e0')),F=losslessJSON(pinned(f,'8522103bc7277f5e0bea239b9ccc2d83fe409006')),W=JSON.parse(pinned(w,'e0e69c28cdb0a667d7e5229eb0cc2c0f81f11b4b'));
 const C=JSON.parse(fs.readFileSync(path.join(__dirname,'candidate_params.json'),'utf8'));
 const link=verifySourceLink(H,F),result=verifyScalar(H,C,W);console.log(JSON.stringify({link,result},null,2));
}
