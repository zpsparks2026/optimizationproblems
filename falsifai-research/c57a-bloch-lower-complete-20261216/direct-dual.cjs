function directDual(inputs){
 const Q=2n**36n,P=2n**120n,T=P/Q,E=1359140915n,ED=1000000000n;
 const abs=x=>x<0n?-x:x,sq=x=>x*x, floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b),assert=(b,m)=>{if(!b)throw Error(m)};
 const isqrt=n=>{assert(n>=0n,"sqrt");if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y;}};
 const norm=(x,y)=>{let n=x*x+y*y,s=isqrt(n);return s*s===n?s:s+1n};
 const cm=(a,b)=>[floor(a[0]*b[0]-a[1]*b[1],P),floor(a[0]*b[1]+a[1]*b[0],P)];
 const nums=s=>[...s.matchAll(/-?\d+/g)].map(m=>BigInt(m[0]));
 const t=inputs.Tables.content,bk=nums(t.match(/def bkTable[\s\S]*?:=\s*\[([\s\S]*?)\]/)[1]);
 assert(bk.length===113,"Cauchy size");
 for(let k=4;k<=112;k++){let j=BigInt(k);assert(bk[k]>0n&&4n*j**j*bk[k]**2n>=(j+2n)**(j+2n)*Q*Q,"Cauchy "+k);}
 let fact=1n,facSum=1n;for(let n=1n;n<=16n;n++){fact*=n;facSum=facSum*n+1n;}
 // e <= sum through 16 + (1/17!)/(1-1/18)
 assert((facSum*289n+18n)*ED<2n*E*fact*289n,"e/2 bound");
 const L=isqrt(P*P/3n),H=L+1n;assert(3n*L*L<P*P&&3n*H*H>P*P,"r0 interval");
 const caps=[],mins=[];
 let capBlock=t.split("def capLookup : Nat → CapBound")[1].split("def minPage0")[0];
 for(let m of capBlock.matchAll(/^\s*\|\s*(\d+) => ⟨([^⟩]+)⟩/gm)){let i=Number(m[1]);assert(i===caps.length,"cap index");caps.push(nums(m[2]));}
 for(let p of t.matchAll(/def minPage(\d+) : Nat → MinorantBound([\s\S]*?)(?=\ndef |\ntheorem )/g)){
   let page=Number(p[1]);for(let m of p[2].matchAll(/^\s*\|\s*(\d+) => ⟨([^⟩]+)⟩/gm)){let i=page*16+Number(m[1]);assert(i===mins.length&&Number(m[1])<16,"minorant index");mins.push(nums(m[2]));}
 }
 assert(caps.length===10&&caps.every(x=>x.length===6)&&mins.length===223&&mins.every(x=>x.length===9),"table lengths");
 for(let i=0;i<14;i++)assert(t.includes(`| ${i} => minPage${i} (i % 16)`),"lookup binding");
 let records={cap:[],min:[]},samples=0;
 for(const [name,o] of Object.entries(inputs)){
   if(name==="Tables")continue;let typ=name.includes("Cap")?"cap":"min";let pat=new RegExp(`def ${typ}Pts_(\\d+) : List \\(List DualSample\\) :=([\\s\\S]*?)theorem ${typ}Valid_(\\d+) : ([^\\n]+)`,"g");
   for(let m of o.content.matchAll(pat)){let id=Number(m[1]);assert(id===Number(m[3])&&!records[typ][id],"witness index");
    let pts=[...m[2].matchAll(/⟨([^⟩]+)⟩/g)].map(x=>nums(x[1]));
    let h=m[4].match(typ==="cap"?/checkCap bkTable (\d+) capPts_(\d+) \(capLookup (\d+)\)/:/checkMinorant bkTable (\d+) (\(?-?\d+\)?) (\(?-?\d+\)?) minPts_(\d+) \(minLookup (\d+)\)/);
    assert(h&&Number(h.at(-1))===id&&Number(h.at(-2))===id&&pts.length&&pts.every(x=>x.length===6),"source binding");
    records[typ][id]={K:Number(h[1]),pts,dir:typ==="min"?[nums(h[2])[0],nums(h[3])[0]]:null};samples+=pts.length;
   }
 }
 const dense=(a,n)=>a.length===n&&Array.from({length:n},(_,i)=>Object.hasOwn(a,i)&&Boolean(a[i])).every(Boolean);
 assert(dense(records.cap,10)&&dense(records.min,223),"witness counts");
 function modes(rec){
   let {K,pts,dir}=rec;assert(K>=4&&K<=112,"degree");
   const M=Array.from({length:K+1},()=>[0n,0n,0n]),W=[];
   let lam=0n,tail=0n;
   for(let [l,zx,zy,ux,uy,r] of pts){
     assert(l>=0n&&r>0n&&r<Q&&sq(zx)+sq(zy)<=sq(r)&&sq(ux)+sq(uy)<=sq(Q),"sample guards");
     const weight=l*(Q*Q-zx*zx-zy*zy)*(P/(Q**3n)),z=[zx*T,zy*T];let w=[ux*T,uy*T];
     lam+=l*T;
     const d=Q-r,n=BigInt(K+1);
     tail+=ceil(weight*E*r**n*(BigInt(K+3)*Q*d+r*Q),ED*Q**n*d*d);
     for(let k=0;k<=K;k++){
       M[k][0]+=floor(weight*w[0],P);M[k][1]+=floor(weight*w[1],P);
       M[k][2]+=2n+ceil(2n*BigInt(k)*weight,P);
       if(k<K)w=cm(w,z);
     }
   }
   let lo=L,hi=H;
   for(let k=0;k<=K;k++){
     if(dir){
       let a=floor(lo,BigInt(k+1)),b=ceil(hi,BigInt(k+1));
       W[k]=[floor(a*dir[0],Q),floor(-a*dir[1],Q),b-a+2n];
     }else W[k]=[0n,0n,0n];
     lo=floor(lo*L,P);hi=ceil(hi*H,P);
   }
   const B=M.map((m,k)=>[m[0]+W[k][0],m[1]+W[k][1],m[2]+W[k][2]]);
   let finite=0n;for(let k=4;k<=K;k++)finite+=ceil((norm(B[k][0],B[k][1])+B[k][2])*bk[k],Q);
   const objTail=dir?ceil(E*BigInt(K+3)*hi*P,ED*BigInt(K+2)*(P-H)):0n;
   return {B,finite,lam,tail,objTail};
 }
 function cap(rec,c){
   let {B,finite,lam,tail}=modes(rec),[z,a,b]=[B[0],B[2],B[3]];
   let base=lam-z[0]+z[2]+finite+tail;
   let v=base+abs(a[0]-c[0]*T)+a[2]+ceil(331n*(norm(b[0]-c[1]*T,-b[1]-c[2]*T)+b[2]),100n);
   let unc=base+norm(a[0],a[1])+a[2];
   return [c[3]*T-v,c[5]*T-unc,c[4]>0n?b[0]-b[2]-c[4]*T:(c[4]===0n?0n:-1n)];
 }
 function minor(rec,c){
   assert(rec.dir[0]===c[0]&&rec.dir[1]===c[1]&&sq(c[0])+sq(c[1])<=Q*Q,"direction");
   let {B,finite,lam,tail,objTail}=modes(rec),[z,a,b]=[B[0],B[2],B[3]];
   let err2=norm(a[0]-c[3]*T,-a[1]-c[4]*T)+a[2],err3=norm(b[0]-c[5]*T,-b[1]-c[6]*T)+b[2];
   let low=z[0]-z[2]-lam-finite-tail-objTail-err2-ceil(331n*err3,100n);
   return [low-c[2]*T,c[7]-norm(c[3],c[4]),c[8]-norm(c[5],c[6])];
 }
 let cs=records.cap.map((r,i)=>cap(r,caps[i])),ms=records.min.map((r,i)=>minor(r,mins[i]));
 const ok=a=>a.every(x=>x>=0n);
 assert(cs.every(ok),"cap failure "+cs.map((x,i)=>ok(x)?null:i));
 assert(ms.every(ok),"minorant failure "+ms.map((x,i)=>ok(x)?null:i));
 let cb=caps[0].slice();cb[3]=0n;let mb=mins[145].slice();mb[2]=Q;
 let bad={...records.min[145],pts:records.min[145].pts.map(x=>x.slice())};bad.pts[0][5]=Q;
 let rejected=false;try{minor(bad,mins[145])}catch(e){rejected=String(e).includes("sample guards");}
 assert(!ok(cap(records.cap[0],cb))&&!ok(minor(records.min[145],mb))&&rejected,"negative controls");
 const min=(a,k)=>a.reduce((x,y)=>y[k]<x?y[k]:x,a[0][k]);
 return {precisionBits:120,capCount:cs.length,minorantCount:ms.length,samples,cauchyEntries:109,eUpperVerified:true,rootBracket:[L,H],capMinMargins:[0,1,2].map(k=>min(cs,k)),minorantMinMargins:[0,1,2].map(k=>min(ms,k)),changedMinorant145:ms[145],controls:{zeroCapRhs:true,inflatedMinorant:true,outOfDisk:true},caps:cs,minorants:ms,sourceBlobs:Object.fromEntries(Object.entries(inputs).map(([k,v])=>[k,v.sha]))};
}
module.exports=directDual;
