const main = ()=>{
 const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a},mod=(a,b)=>(a%b+b)%b,abs=x=>x<0n?-x:x;
 const inv=(a,m)=>{let b=m,x=1n,y=0n;a=mod(a,m);while(b){let q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y]}if(a!==1n)throw Error('inverse');return mod(x,m)};
 let checks=0; const ok=(c,s)=>{if(!c)throw Error(s);checks++};
 const basis=(m,k,t)=>{const ell=mod(-k*t,m),b=(k*t+ell)/m,r=abs(t),sg=t<0n?-1n:1n;let u=mod(-sg*inv(b,r),r);if(2n*u>r)u-=r;const B=(b*u+sg)/t,L=m*B-k*u;ok(abs(b*u-B*t)===1n,'det');ok(ell>0n&&L>0n&&L<m,'ell');return [[ell,t,b],[L,u,B]]};
 const apply=(a,l)=>a.map((x,i)=>(i<l?2n:1n)*a[(i+a.length-l)%a.length]-x);
 let clocks=0,recurrences=0,denominators=0;
 for(let mn=9;mn<=40;mn++){
  let m=BigInt(mn),k=(1585n*m+999n)/1000n,D=2n**k-3n**m;if(gcd(m,k)!==1n||D<=0n)continue;
  let p;for(let t=2n;t<m/2n&&!p;t++){let ell=mod(-k*t,m),b=(k*t+ell)/m;if(gcd(b,t)===1n&&ell<m/2n)p=basis(m,k,t)}
  if(!p)continue;clocks++;
  const s=2n*m-k,rho=i=>Number(mod(BigInt(i)+s,m)),d=i=>BigInt(i)+s>=m?1n:2n;
  const f=Array.from({length:mn},(_,i)=>1n+BigInt(i>0&&i<=mn/2&&i%3===1?1:0));
  let C=0n,S=0n,i=0;for(let j=0;j<mn;j++){C=3n*C+(2n**S)*f[i];S+=d(i);i=rho(i)}
  let Y=Array(mn);Y[0]=C;i=0;for(let j=0;j<mn;j++){let N=3n*Y[i]+D*f[i];ok(N%2n**d(i)===0n,'rational division');let next=rho(i);if(next===0)ok(N/2n**d(i)===Y[0],'closure');else Y[next]=N/2n**d(i);ok(d(i)+f[next]-f[i]>=1n,'physical valuation');i=next}
  let delta=D/gcd(D,Y[0]); for(const q of [2,4,7,40,576]){
   let ds=[];
   for(const [l,t,b] of p){let h=Y.slice(),E=f.slice();for(let j=0;j<q;j++){h=apply(h,Number(l));E=apply(E,Number(l))}
    const c=abs(2n**abs(b)-3n**abs(t)),dd=delta/gcd(delta,c**BigInt(q));ds.push(dd);
    for(let i=0;i<mn;i++){ok((2n**d(i))*h[rho(i)]===3n*h[i]+D*E[i],'stencil recurrence');recurrences++;ok(D/gcd(D,h[i])===dd,'denominator');denominators++}
   }ok(ds[0]*ds[1]/gcd(ds[0],ds[1])===delta,'joint denominator')
  }
 }
 const t=2n**128n,b=(1585n*t/1000n)|1n,m=2n**4096n+inv(b,t),k=(m*b-1n)/t,p=basis(m,k,t),s=2n*m-k,T=64;
 const qs=[40,576],Q=p.reduce((a,x,i)=>a>BigInt(qs[i])*x[0]?a:BigInt(qs[i])*x[0],0n),rank=(j,h)=>mod(j+BigInt(h)*s,m),d=i=>i+s>=m?1n:2n;
 const good=j=>Array.from({length:T+1},(_,h)=>rank(j,h)).every(x=>x>Q&&!(x>=m-s&&x<=m-s+Q));
 let j;for(let a=1n;a<1000n;a++){let v=m*a/1000n;if(good(v)&&good(v+10000n)){j=v;break}}ok(j!==undefined,'good centers');
 const centers=[j,j+10000n],word=Array.from({length:T},(_,h)=>d(rank(j,h)));ok(word.every((x,h)=>x===d(rank(centers[1],h))),'shared word');
 const K=word.reduce((a,x)=>a+x,0n),M=2n**(K+1n);let C=0n,S=0n;for(const x of word){C=3n*C+2n**S;S+=x}const residue=mod((2n**K-C)*inv(3n**BigInt(T),M),M);
 const weights=q=>{let a=[1n];for(let u=1;u<=q;u++)a.push(-a[u-1]*BigInt(q-u+1)/BigInt(u));return a};
 const W=qs.map(weights),all=new Map,seen=new Set;let patches=[],corrections=0,trajectoryEdges=0,stencilZeros=0;
 const slope=M*2n**600n,base=2n*slope*m+residue;
 for(let a=0;a<2;a++){const center=centers[a],support=qs.map((q,v)=>Array.from({length:q+1},(_,u)=>center-BigInt(u)*p[v][0]));let seeds=new Map;for(const line of support)for(const x of line){const id=x.toString();if(!seeds.has(id))seeds.set(id,base-slope*x+M*BigInt(seeds.size%7))}
  ok(seeds.size===617,'support size');
  for(let v=0;v<2;v++){const line=support[v],h=line.reduce((a,x,u)=>a+W[v][u]*seeds.get(x.toString()),0n);ok(h%M===0n,'correction residue');let last=line.at(-1).toString();seeds.set(last,seeds.get(last)-h);if(h!==0n)corrections++}
  let values=new Map(seeds);for(let h=0;h<=T;h++){
   for(const [id,y] of values){const x=rank(BigInt(id),h),key=x.toString();ok(!seen.has(key),'disjoint ranks');seen.add(key);ok(y>0n&&y%2n===1n,'positive odd');if(h<T)ok(d(x)===word[h],'support clock')}
   for(let v=0;v<2;v++){const hz=support[v].reduce((a,x,u)=>a+W[v][u]*values.get(x.toString()),0n);ok(hz===0n,'zero stencil');stencilZeros++}
   if(h===T)break;for(const [id,y] of values){const N=3n*y+1n,P=2n**word[h];ok(N%P===0n&&(N/P)%2n===1n,'literal Collatz edge');values.set(id,N/P);trajectoryEdges++}
  }patches.push(seeds);
 }
 ok(corrections>0,'nonvacuous corrections');ok(W[0].at(-1)*M!==0n,'mutated endpoint detected');
 for(const q of [40n,576n])ok(2n*q*3n**(q-1n)+1n<2n**(q===40n?70n:924n),'height constants');
 ok(41n*577n*2n<2n**17n,'label factor');ok(1632n*16n<32768n,'label exponent');ok(998n*32n<32768n,'pair exponent');
 return {clocks,recurrences,denominators,syntheticClockBits:m.toString(2).length,trajectoryEdges,stencilZeros,distinctRanks:seen.size,corrections,checks,scope:'Exact algebra on small physical rational clocks and synthetic nonexceptional finite integer paths; no exceptional clock, full integer cycle or geometric estimate tested.'}
};
console.log(JSON.stringify(main(),null,2));
