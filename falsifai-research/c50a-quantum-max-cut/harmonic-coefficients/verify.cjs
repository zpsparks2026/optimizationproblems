function harmonicAudit(){
 const S=1n<<256n;
 const fl=(a,b)=>{if(b<=0n)throw Error("den");return a>=0n?a/b:-((-a+b-1n)/b)};
 const ce=(a,b)=>-fl(-a,b);
 const q=(a,b=1n)=>[fl(BigInt(a)*S,BigInt(b)),ce(BigInt(a)*S,BigInt(b))];
 const plus=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>plus(a,neg(b));
 const min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
 const mul=(a,b)=>{let p=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return [fl(min(p),S),ce(max(p),S)]};
 const div=(a,b)=>{if(b[0]<=0n)throw Error("nonpositive div");let pairs=[[a[0]*S,b[0]],[a[0]*S,b[1]],[a[1]*S,b[0]],[a[1]*S,b[1]]];return [min(pairs.map(([x,y])=>fl(x,y))),max(pairs.map(([x,y])=>ce(x,y)))]};
 const scale=(a,n,d=1)=>mul(a,q(n,d)), sq=a=>a[0]<=0n&&a[1]>=0n?[0n,ce(max([a[0]*a[0],a[1]*a[1]]),S)]:mul(a,a);
 const atan=(m,N)=>{let a=q(0);for(let j=0;j<N;j++)a=plus(a,q(j%2?-1:1,BigInt(2*j+1)*BigInt(m)**BigInt(2*j+1)));let e=q(1,BigInt(2*N+1)*BigInt(m)**BigInt(2*N+1));return [a[0]-(N%2?e[1]:0n),a[1]+(N%2?0n:e[1])]};
 const pi=sub(scale(atan(5,128),16),scale(atan(239,64),4));
 const P=[[q(1)],[q(0),q(1)]];
 for(let l=1;l<7;l++){let p=Array.from({length:l+2},()=>q(0));for(let j=0;j<P[l].length;j++)p[j+1]=plus(p[j+1],scale(P[l][j],2*l+1,l+1));for(let j=0;j<P[l-1].length;j++)p[j]=sub(p[j],scale(P[l-1][j],l,l+1));P.push(p)}
 const Jcache=new Map(), Icache=new Map();
 function J(c,h){let key=c+","+h;if(Jcache.has(key))return Jcache.get(key);let a;if(c>0)a=scale(J(c-1,h),2*c-1,2*c+h+1);else if(h===0)a=q(1);else if(h===1)a=scale(pi,1,4);else a=scale(J(0,h-2),h,h+1);Jcache.set(key,a);return a}
 const N=128;
 function I(p,h,oblate){if(p%2)return q(0);let key=[p,h,oblate].join(",");if(Icache.has(key))return Icache.get(key);let a=J(p/2,h);if(oblate){a=q(0);let c=q(1);for(let j=0;j<N;j++){a=plus(a,mul(c,J(p/2+j,h)));c=scale(c,BigInt(2*j+1)*51n,BigInt(2*j+2)*100n)}let tail=q(51n**BigInt(N)*100n,100n**BigInt(N)*49n);a=[a[0],a[1]+tail[1]]}Icache.set(key,a);return a}
 function moment(p,shift,h,obl){let a=q(0);for(let j=0;j<p.length;j++)a=plus(a,mul(p[j],I(j+shift,h,obl)));return a}
 function angular(f,l){let p=P[l],dp=p.slice(1).map((a,j)=>scale(a,j+1));let z=q(0),x=q(0);if(f==="U"){z=scale(moment(p,1,0,true),7,10);if(l)x=moment(dp,0,2,true)}if(f==="T"){z=moment(p,0,1,true);if(l)x=scale(moment(dp,1,1,true),7,10)}if(f==="R"&&l)x=moment(dp,0,1,false);
 let a=scale(sq(z),2*l+1);if(l)a=plus(a,scale(sq(x),2*l+1,l*(l+1)));return a}
 function half(t){let a=q(1);for(let j=1;j<=t;j++)a=scale(a,2*j-1,2);return a}
 function fac(n){let a=1n;for(let j=2;j<=n;j++)a*=BigInt(j);return a}
 function radial(l,k){let p=q(1);for(let j=0;j<k;j++)p=scale(p,l+2*j,2);let top=scale(sq(p),1n,fac(k));let bot=scale(half(k+l+1),1,2);
 if(l%2===0)top=mul(top,sq(half(l/2+1)));else{top=scale(top,fac((l+1)/2)**2n);bot=mul(bot,pi)}return div(top,bot)}
 const prior={U:[843775272478878,86648646257136,28270417865409,13214467566529],T:[720495566241476,135591426336315,46948152385052,23959632099996],R:[785398163397448,98174770424681,36815538909255,19174759848570]};
 let rows=[], angularRows=[], radialRows=[];
 for(let f of Object.keys(prior)){let parity=f==="T"?0:1;let A={};for(let l=parity;l<=7;l+=2){A[l]=angular(f,l);angularRows.push({f,l,lo:fl(A[l][0]*10n**18n,S).toString(),hi:ce(A[l][1]*10n**18n,S).toString()})}for(let j=0;j<4;j++){let n=2*j+parity,c=q(0);for(let l=parity;l<=n;l+=2){let k=(n-l)/2,w=radial(l,k);c=plus(c,mul(A[l],w));if(f==="U"||f==="T")radialRows.push({n,l,k,lo:fl(w[0]*10n**18n,S).toString(),hi:ce(w[1]*10n**18n,S).toString()})}let target=q(prior[f][j],10n**15n);let ok=c[0]>=target[1];rows.push({f,n,prior:prior[f][j].toString(),lo18:fl(c[0]*10n**18n,S).toString(),hi18:ce(c[1]*10n**18n,S).toString(),ok});}}
 const controls={phiDegree1:rows.find(r=>r.f==="R"&&r.n===1).lo18===fl(pi[0]*10n**18n,4n*S).toString(),phiDegree3:rows.find(r=>r.f==="R"&&r.n===3).lo18===fl(pi[0]*10n**18n,32n*S).toString(),constantRadialZero:radial(0,1)[0]===0n&&radial(0,1)[1]===0n,constantRadialOne:radial(0,0)[0]===S&&radial(0,0)[1]===S,raisedPriorRejected:BigInt(rows[0].hi18)<BigInt(rows[0].prior)*1000n+1000000n};
 return {method:"spherical harmonics + radial Laguerre projection, 256-bit directed intervals",rows,angularRows,radialRows,controls,allPassed:rows.every(r=>r.ok)&&Object.values(controls).every(Boolean),moments:Icache.size,beta:Jcache.size};
}
console.log(JSON.stringify(harmonicAudit(),null,2));
