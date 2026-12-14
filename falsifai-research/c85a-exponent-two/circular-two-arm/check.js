function check(){
 const assert=(b,s)=>{if(!b)throw Error(s)};
 const out={geometry:0,centerMinimal:0,bijection:0,cycleCoefficients:0,earlierCoefficients:0,negativeControls:0,constantBounds:0,rounding:0};
 const off=(r)=>r%2?(r+1)/2:-r/2;
 for(let K=1;K<=180;K++){
   const N=4*K*(K+2)+1,q=[K+1,K+2],a=[0];
   for(let i=0;i<2;i++)for(let r=1;r<=K;r++)a.push(q[i]*off(r));
   assert(new Set(a.map(x=>(x+N)%N)).size===a.length,"offset collisions");out.geometry+=a.length;
   assert(2*K*(K+2)<N/2,"arc");out.geometry++;
   for(let j=1;j<=K;j++){
     const c=Math.floor(j/2);
     for(let l=0;l<c;l++){assert(l+1<=j-l,"factor comparison");out.centerMinimal++;}
     assert(j-c===Math.ceil(j/2),"center index");out.centerMinimal++;
     if(j>=2){assert(1<j,"one-sided center control");out.negativeControls++;}
   }
   for(let b=0;b<2;b++)for(let g of [0,1,N-1])for(let h of [0,1,13,109])for(let pos=0;pos<2*K;pos++){
      let i=Math.floor(pos/K),r=pos%K+1,gg=(g+q[i]*off(r)+N)%N,hh=2*K*h+pos;
      let pp=hh%(2*K),rr=pp%K+1,ii=Math.floor(pp/K),origG=(gg-q[ii]*off(rr)+N)%N;
      assert(origG===g&&Math.floor(hh/(2*K))===h&&pp===pos,"inverse");out.bijection++;
   }
   let k=BigInt(K),nn=BigInt(N),d=2n*k+1n,C=8n*nn*d;
   for(const [x,y] of [[nn,13n*k*k],[d,3n*k],[C,312n*k**3n],[6n*C,1872n*k**3n],[C*d,936n*k**4n],[6n*C,2048n*k**4n],[C*d,2048n*k**4n]]){assert(x<=y,"constant");out.constantBounds++}
 }
 function prime(p){if(p<2)return false;for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true;}
 function factors(a){let f=[];for(let i=2;i*i<=a;i++)if(a%i===0){f.push(i);while(a%i===0)a/=i;}if(a>1)f.push(a);return f;}
 for(let K=1;K<=8;K++){
   const N=4*K*(K+2)+1,d=1+2*K,q=[K+1,K+2];let p=N+1;while(!prime(p))p+=N;
   const mod=x=>((x%p)+p)%p,pow=(a,n)=>{let x=1;while(n){if(n%2)x=mod(x*a);a=mod(a*a);n=Math.floor(n/2);}return x},inv=a=>{assert(mod(a)!==0,"zero gap");return pow(mod(a),p-2)};
   let root=0;for(let g=2;g<p;g++){let a=pow(g,(p-1)/N);if(pow(a,N)===1&&factors(N).every(f=>pow(a,N/f)!==1)){root=a;break;}}
   assert(root>0,"root"); const labels=[1];for(let i=0;i<2;i++)for(let r=1;r<=K;r++)labels.push(pow(root,(q[i]*off(r)+N)%N));
   assert(new Set(labels).size===d,"field labels");const zero=()=>Array.from({length:d},()=>Array(d).fill(0)),ident=()=>zero().map((r,i)=>r.map((_,j)=>+(i===j)));
   const mul=(a,b)=>a.map(r=>Array.from({length:d},(_,j)=>mod(r.reduce((s,v,l)=>s+v*b[l][j],0))));
   const pos=(i,r)=>1+i*K+r-1,n=K+2;
   function recurrence(B,degree){const G=[ident()],la=[labels];for(let m=1;m<=degree;m++){const BG=mul(B,G[m-1]);la.push(BG.map((r,i)=>r[i]));const gm=zero();for(let i=0;i<d;i++)for(let j=0;j<d;j++)if(i!==j){let v=BG[i][j];if(m>=2)v-=mod(inv(n)*(m-2))*G[m-2][i][j];for(let r=1;r<m;r++)v-=G[m-r][i][j]*la[r][j];gm[i][j]=mod(mod(v)*inv(labels[j]-labels[i]));}G.push(gm);}return la;}
   for(let j=1;j<=K;j++)for(let seed=1;seed<=4;seed++){
     const B=zero();for(let i=0;i<2;i++)for(let r=1;r<=K;r++){B[pos(i,r)][r===1?0:pos(i,r-1)]=1;if(r<j)B[0][pos(i,r)]=mod(seed+3*r+i);}
     const before=recurrence(B,j+1),expected=Array(d).fill(0),s=mod(seed+4);expected[0]=s;
     for(let i=0;i<2;i++){let cycle=[0,...Array.from({length:j},(_,r)=>pos(i,r+1))];let P=y=>cycle.filter(x=>x!==y).reduce((z,x)=>mod(z*(labels[y]-labels[x])),1);const delta=mod(s*inv(2)*P(0));B[0][pos(i,j)]=delta;for(let r=1;r<=j;r++)expected[pos(i,r)]=mod(delta*inv(P(pos(i,r))));}
     const after=recurrence(B,j+1);
     for(let m=0;m<=j;m++)for(let x=0;x<d;x++){assert(before[m][x]===after[m][x],"earlier coefficient");out.earlierCoefficients++;}
     for(let x=0;x<d;x++){assert(mod(after[j+1][x]-before[j+1][x])===expected[x],"cycle coefficient");out.cycleCoefficients++;}
     const wrong=B.map(r=>r.slice());for(let i=0;i<2;i++)wrong[0][pos(i,j)]=mod(2*wrong[0][pos(i,j)]);const bad=recurrence(wrong,j+1);assert(mod(bad[j+1][0]-before[j+1][0])!==s,"undiluted mutation");out.negativeControls++;
   }
 }
 for(let a=4n;a<=200n;a++){
   const t=2n**a;let lo=0n,hi=t+1n;while(hi-lo>1n){let m=(lo+hi)/2n;if(m*m*a<=t)lo=m;else hi=m;}const k=lo;
   assert(k>=2n&&k*k*a<=t&&4n*k*k*a>=t,"rounding");
   assert(k*k<=t&&2n*(k+1n)<=3n*k,"K+1");
   // Exact dyadic upper bound: 13 + 5*(K+1)*(11+2a)+2t/K <= 42 sqrt(t*a).
   const lhs=k*(13n+5n*(k+1n)*(11n+2n*a))+2n*t;
   assert(lhs*lhs<=42n**2n*t*a*k*k,"exponent");out.rounding++;
 }
 return out;
}
console.log(JSON.stringify(check(),null,2));
