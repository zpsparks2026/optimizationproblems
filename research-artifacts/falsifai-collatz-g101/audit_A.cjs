function auditG101(){
 const ok=(x,m)=>{if(!x)throw Error(m)};
 const count={coefficientChecks:0,scalarChecks:0,maskControls:0,shiftSupportChecks:0,globalSupportTransfer:0,operatorIdentityRows:0,reconstructedPrefixSuffixRows:0,overlapChecks:0,rationalRecurrenceRows:0,crossingControls:0,nonzeroCrossings:0};
 const p=Array(63).fill(0n); for(const [i,v] of [[62,3],[0,3],[32,-3],[30,-3],[60,-4],[2,-4],[42,4],[20,4]])p[i]+=BigInt(v);
 let H=p.slice();
 for(let j=0;j<6;j++){let q=Array(H.length-1).fill(0n);q[q.length-1]=H[H.length-1];for(let i=q.length-2;i>=0;i--)q[i]=H[i+1]+q[i+1];ok(H[0]===-q[0],"division remainder");H=q;count.coefficientChecks++;}
 ok(H.length===57&&H.every(x=>x>=0n)&&H.reduce((s,x)=>s+x,0n)===806400n,"H positive");
 let back=H.slice();for(let j=0;j<6;j++){let q=Array(back.length+1).fill(0n);for(let i=0;i<back.length;i++){q[i]-=back[i];q[i+1]+=back[i]}back=q}
 for(let i=0;i<p.length;i++){ok(p[i]===back[i],"coefficient reverse");count.coefficientChecks++;}
 // All geometric guards checked conservatively with a/m <= 2^-60 for J>=64.
 let D=1n<<60n; const lt=(a,b,c,d)=>{ok(BigInt(a)*BigInt(d)<BigInt(c)*BigInt(b),"scalar rational");count.scalarChecks++}
 lt(109n*D+250n*2882n,250n*D,1,1);
 lt((52n*2n+109n)*D+250n*60n,250n*D,1,1);
 lt(109n*D+250n*2882n,250n*D,83,100);
 lt(2880,D,83,200);
 lt(716800n*241920n,1,1n<<38n,1);
 lt(2560n*241920n,1,1n<<88n,1);
 lt(4n*1440n*1440n,1,3n*(1n<<38n),1);
 for(let j=512;j<520;j++){lt((1n<<38n)*BigInt(j),1,1n<<BigInt(Math.floor(j/8)),1)}
 const gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t}return a};
 const shift=(v,d)=>v.map((_,i)=>i>=d?v[i-d]:2n*v[i-d+v.length]);
 const sub=(v,w)=>v.map((x,i)=>x-w[i]);
 const diff=(v,d)=>sub(v,shift(v,d));
 const geo=(v,d,n)=>{let m=v.length;ok(d*n<m,"geo wrap");let u=Array(m).fill(0n),get=i=>i>=0?v[i]:2n*v[i+m];for(let i=0;i<d;i++){let z=0n;for(let j=0;j<n;j++)z+=get(i-j*d);u[i]=z}for(let i=d;i<m;i++)u[i]=v[i]+u[i-d]-get(i-d*n);return u};
 const st=(v,a,h)=>{let P=diff(diff(v,30*a),32*a),S=shift(diff(diff(v,18*a),40*a),2*a),Q=sub(P,shift(S,h)),C=diff(diff(v,1440*a),1440*a);return {P,S,Q,C}};
 const nz=v=>v.reduce((n,x)=>n+(x!==0n?1:0),0);
 let seed=10101;const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed};
 for(const [m,a] of [[10007,1],[14009,1],[22003,2],[40009,3]]){
  let k=Math.ceil(1584963*m/1000000);while(gcd(k,m)!==1)k++;let h=2*m-k,B=Math.floor(435618001*m/1e9);
  ok(k*125>=198*m&&k*200<=317*m&&2*h>B+2882*a&&h+B+60*a<m&&B+2882*a<m&&h>2880*a,"toy geometry");
  for(let mode=0;mode<6;mode++){
   let f=Array.from({length:m},(_,i)=>1n+BigInt(i>0&&i<=B&&(mode===0?false:mode===1?i%2===0:mode===2?i%30<15:mode===3?i<Math.floor(B/2):mode===4?(rand()>>>31)!==0:i===B)));
   let {P,S,Q,C}=st(f,a,h),s=nz(Q),c=nz(C);count.maskControls++;
   ok(c<=5040*s,"global support cardinality");count.globalSupportTransfer++;
   let Pknown=P.map((_,i)=>i<h?Q[i]:0n),Sknown=S.map((_,i)=>i+h<m&&i+h>B+62*a?-Q[i+h]:0n);
   let UC=geo(geo(P,30*a,48),32*a,45),VC=geo(geo(S,18*a,80),40*a,36),Cshift=shift(C,2*a);
   let Up=geo(geo(Pknown,30*a,48),32*a,45),Vs=geo(geo(Sknown,18*a,80),40*a,36);
   for(let i=0;i<m;i++){
    ok(P[i]>=-2n&&P[i]<=2n&&S[i]>=-2n&&S[i]<=2n&&C[i]>=-2n&&C[i]<=2n,"forcing bounds");
    ok((i<=B+62*a||P[i]===0n)&&(i<=B+60*a||S[i]===0n),"support");count.shiftSupportChecks++;
    ok(UC[i]===C[i]&&VC[i]===Cshift[i],"U V identities");count.operatorIdentityRows++;
    ok(i<h?C[i]===Up[i]:i<m-2*a?C[i]===Vs[i+2*a]:C[i]===0n,"support restricted reconstruction");count.reconstructedPrefixSuffixRows++;
    ok(Q[i]>=-4n&&Q[i]<=4n,"Q bound");
    if(Q[i]>2n||Q[i]<-2n){ok(i>=h&&i<=B+62*a,"overlap confinement");let j=i+h;ok(j<m&&j>B+62*a&&j+h>=m&&Q[j]===-S[i],"next-rank geometry");count.overlapChecks++;}
   }
   if(m===10007&&(mode===0||mode===4)){
    let R=(1n<<BigInt(k))-3n**BigInt(m);ok(R>0n,"positive rational clock");
    let i=0,A=0n,pow=1n;for(let t=0;t<m;t++){A=3n*A+pow*f[i];let j=(i+h)%m,d=(k+j-i)/m;pow<<=BigInt(d);i=j}
    ok(i===0&&pow===(1n<<BigInt(k)),"clock return");
    let y=Array(m);y[0]=A;i=0;
    for(let t=0;t<m;t++){let j=(i+h)%m,d=(k+j-i)/m,num=3n*y[i]+R*f[i],den=1n<<BigInt(d);ok(num%den===0n,"rank numerator");if(j===0)ok(num/den===A,"period");else y[j]=num/den;i=j;}
    let gy=st(y,a,h);
    for(let i=0;i<m;i++){let j=(i+h)%m,d=(k+j-i)/m;for(let key of ["P","S","Q","C"]){ok((gy[key][j]<<BigInt(d))===3n*gy[key][i]+R*({P,S,Q,C}[key][i]),"filtered rational transition");count.rationalRecurrenceRows++;}}
   }
  }
 }
 // Exhaustive one-edge sign controls include both d values and all bounded q; q=+/-3 must be the only nonpositive/nonnegative exit.
 for(let g=-20;g<=20;g++)for(let q=-4;q<=4;q++)for(let d=1;d<=2;d++){
  let n=3*g+q,D=2**d;if(n%D)continue;let t=n/D;count.crossingControls++;
  if(g>0&&t<=0){ok(g===1&&t===0&&q===-3,"positive crossing");count.nonzeroCrossings++}
  if(g<0&&t>=0){ok(g===-1&&t===0&&q===3,"negative crossing");count.nonzeroCrossings++}
  if(Math.abs(q)<=2&&g!==0)ok(Math.sign(g)===Math.sign(t),"sign lemma");
 }
 return count;
}
console.log(JSON.stringify(auditG101(),null,2));
