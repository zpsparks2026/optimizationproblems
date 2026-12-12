/* Original weighted single-root split evaluator. Upstream source data are not embedded. */
function structure(x){
 const need=(v,m)=>{if(!v)throw Error(m)},n=x.n,q=x.q,m=x.m,D=x.D,K=x.K,W=x.W_sum;
 need(x.schema==="C89a_K4_RAMSEY_WEIGHTED_GRAPHON_V1"&&n===192&&q===40&&m===7680&&D===16777216&&K===13&&W===503316504,"schema");
 need(x.Cc_r.length===n&&x.nb.length===n&&x.W_q.length===n&&x.F_q.length===n,"outer dims");
 const I=Array.from({length:n},()=>new Int16Array(n).fill(-1)),weights=[],groupWeights=[],degree=new Int32Array(m);let matrixChecks=0;
 for(let a=0;a<n;a++){need(x.Cc_r[a].length===n&&x.nb[a].length===K&&x.W_q[a].length===q&&x.F_q[a].length===K,"inner dims");
  let s=0;for(let w of x.W_q[a]){need(Number.isInteger(w)&&w>0,"weight");weights.push(w);s+=w}groupWeights.push(s);
  for(let b=0;b<n;b++)need((x.Cc_r[a][b]===0||x.Cc_r[a][b]===1)&&x.Cc_r[a][b]===x.Cc_r[b][a],"coarse symmetry");
  for(let k=0;k<K;k++){let b=x.nb[a][k];need(Number.isInteger(b)&&b>=0&&b<n&&b!==a&&I[a][b]===-1,"neighbor");I[a][b]=k;need(x.F_q[a][k].length===q,"fractional rows")}}
 need(weights.reduce((s,w)=>s+w,0)===W&&W*D<2**53,"total and limb safety");
 for(let a=0;a<n;a++)for(let k=0;k<K;k++){let b=x.nb[a][k],rk=I[b][a];need(rk>=0,"reciprocity");for(let s=0;s<q;s++){let row=x.F_q[a][k][s];need(row.length===q,"fractional cols");for(let t=0;t<q;t++){let v=row[t];need(Number.isInteger(v)&&v>=0&&v<=D&&v===x.F_q[b][rk][t][s],"fractional symmetry/range");if(v>0&&v<D)degree[a*q+s]++;matrixChecks++}}}
 function row(i){let a=Math.floor(i/q),s=i%q,R=new Uint32Array(m);for(let b=0;b<n;b++){let k=I[a][b];if(k<0)R.fill(D*x.Cc_r[a][b],b*q,(b+1)*q);else R.set(x.F_q[a][k][s],b*q)}return R}
 return {n,q,m,D,W,weights,groupWeights,I,degree,row,matrixChecks};
}
function weightedSplit(x,requestedRoots){
 const S=structure(x),{n,q,m,D,W,weights,groupWeights,I,degree,row,matrixChecks}=S,d=BigInt(D),need=(v,m)=>{if(!v)throw Error(m)};
 const H=BigInt(W)**4n*d**6n,DN=BigInt(x.claimed_c4_num),DD=BigInt(x.claimed_c4_den);need(DN*H%DD===0n,"upstream numerator scaling");const B=DN*H/DD;
 const cap=v=>Math.min(v,D-v),F=(a,b)=>BigInt(a)*BigInt(b)+BigInt(D-a)*BigInt(D-b);
 const frac=Array.from(degree),min=frac.reduce((a,v,i)=>v>1&&(a<0||v<frac[a])?i:a,-1),max=frac.reduce((a,v,i)=>v>frac[a]?i:a,0);
 const roots=requestedRoots.map(i=>i==="min"?min:i==="max"?max:i).filter((v,i,a)=>a.indexOf(v)===i);
 function literalQ(ri,rj,rk,jk){let a=0n,b=0n;for(let l=0;l<m;l++){let w=BigInt(weights[l]),u=BigInt(ri[l]),v=BigInt(rj[l]),z=BigInt(rk[l]);a+=w*u*v*z;b+=w*(d-u)*(d-v)*(d-z)}return BigInt(jk)*a+(d-BigInt(jk))*b}
 function rooted(ri,rj,rk,ia,ja,ka,jk){
   let rh=0,rm=0,rl=0,bh=0,bm=0,bl=0,terms=0;
   for(let g=0;g<n;g++){
     let o=g*q;if(I[ia][g]<0&&I[ja][g]<0&&I[ka][g]<0){let u=ri[o],v=rj[o],z=rk[o];if(u===D&&v===D&&z===D)rh+=groupWeights[g]*D;else if(u===0&&v===0&&z===0)bh+=groupWeights[g]*D;continue}
     for(let l=o;l<o+q;l++){
       let u=ri[l],v=rj[l],z=rk[l],w=weights[l];
       if(u&&v&&z){let p=u*v,h=Math.floor(p/D),lo=p-h*D,a=h*z,b=lo*z,ah=Math.floor(a/D),bh0=Math.floor(b/D),mid=a-ah*D+bh0,c=mid>=D?1:0;rh+=(ah+c)*w;rm+=(mid-c*D)*w;rl+=(b-bh0*D)*w}
       u=D-u;v=D-v;z=D-z;
       if(u&&v&&z){let p=u*v,h=Math.floor(p/D),lo=p-h*D,a=h*z,b=lo*z,ah=Math.floor(a/D),bh0=Math.floor(b/D),mid=a-ah*D+bh0,c=mid>=D?1:0;bh+=(ah+c)*w;bm+=(mid-c*D)*w;bl+=(b-bh0*D)*w}
       terms++;
     }
   }
   need([rh,rm,rl,bh,bm,bl].every(Number.isSafeInteger),"weighted limb bound");
   return [BigInt(jk)*(BigInt(rh)*d*d+BigInt(rm)*d+BigInt(rl))+BigInt(D-jk)*(BigInt(bh)*d*d+BigInt(bm)*d+BigInt(bl)),terms];
 }
 function eigJacobi(A,V,maxSweeps=30){let n=A.length;for(let sweep=0;sweep<maxSweeps;sweep++){let max=0;
   for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let b=A[i][j];max=Math.max(max,Math.abs(b));if(Math.abs(b)<1e-13)continue;let tau=(A[j][j]-A[i][i])/(2*b),t=(tau>=0?1:-1)/(Math.abs(tau)+Math.hypot(1,tau)),c=1/Math.hypot(1,t),s=t*c;let x=A[i][i],y=A[j][j];A[i][i]=x-t*b;A[j][j]=y+t*b;A[i][j]=A[j][i]=0;
    for(let k=0;k<n;k++)if(k!==i&&k!==j){let a=A[k][i],b0=A[k][j];A[k][i]=A[i][k]=c*a-s*b0;A[k][j]=A[j][k]=s*a+c*b0}for(let k=0;k<n;k++){let a=V[k][i],b0=V[k][j];V[k][i]=c*a-s*b0;V[k][j]=s*a+c*b0}}
   if(max<1e-11)break}
  let j=0;for(let i=1;i<n;i++)if(A[i][i]<A[j][j])j=i;return {value:A[j][j],vector:V.map(v=>v[j])}}
 function lanczos(A){
   let n=A.length,seed=105,rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/2**32-.5},dot=(x,y)=>x.reduce((s,v,i)=>s+v*y[i],0),norm=x=>Math.sqrt(dot(x,x)),Q=[],alpha=[],beta=[],v=Float64Array.from({length:n},rand),z=norm(v);v=v.map(x=>x/z);let prev=null;
   for(let k=0;k<Math.min(100,n);k++){Q.push(v);let w=Float64Array.from(A,a=>dot(a,v));if(prev)for(let j=0;j<n;j++)w[j]-=beta[k-1]*prev[j];let a=dot(v,w);alpha.push(a);for(let j=0;j<n;j++)w[j]-=a*v[j];for(let pass=0;pass<2;pass++)for(let u of Q){let d=dot(u,w);for(let j=0;j<n;j++)w[j]-=d*u[j]}let b=norm(w);if(b<1e-10)break;beta.push(b);prev=v;v=w.map(x=>x/b)}
   let l=alpha.length,T=Array.from({length:l},(_,i)=>Float64Array.from({length:l},(_,j)=>i===j?alpha[i]:Math.abs(i-j)===1?beta[Math.min(i,j)]:0)),V=Array.from({length:l},(_,i)=>Float64Array.from({length:l},(_,j)=>i===j?1:0));let e=eigJacobi(T,V);return {value:e.value,vector:Float64Array.from({length:n},(_,j)=>e.vector.reduce((s,v,i)=>s+v*Q[i][j],0)),krylov:l};
 }
 function calc(i,J,Q,amp,R){let L=0n,M=0n,wi=BigInt(weights[i]);for(let u=0;u<J.length;u++){let a=BigInt(amp[u]);need(Math.abs(amp[u])<=cap(R[i][J[u]]),"capacity");if(a===0n)continue;let j=J[u],wj=BigInt(weights[j]);for(let v=0;v<J.length;v++){let b=BigInt(amp[v]);if(b===0n)continue;let k=J[v],wk=BigInt(weights[k]);L+=12n*wi*wj*wk*a*b*Q[u][v];M+=6n*wi*wi*wj*wk*a*a*b*b*F(R[i][i],R[j][k])}}return {L,M,delta:L+M}}
 let results=[];
 for(let i of roots){need(Number.isInteger(i)&&i>=0&&i<m,"root");let ri=row(i),J=Array.from({length:m},(_,j)=>j).filter(j=>cap(ri[j])>0),N=J.length;need(N===degree[i]&&N>1,"root support");let R={};R[i]=ri;for(let j of J)R[j]=row(j);let Q=J.map(()=>J.map(()=>0n)),literal=0,terms=0,rootedPairs=0;
   for(let u=0;u<N;u++)for(let v=u;v<N;v++){let j=J[u],k=J[v],jk=R[j][k],[z,t]=rooted(ri,R[j],R[k],Math.floor(i/q),Math.floor(j/q),Math.floor(k/q),jk);Q[u][v]=Q[v][u]=z;terms+=t;rootedPairs++;if((u*N+v)%997===0){need(z===literalQ(ri,R[j],R[k],jk),"literal weighted Q");literal++}}
   let scale=Math.max(...J.map((j,u)=>Number(Q[u][u])*weights[j]**2));let A=J.map((j,u)=>Float64Array.from(J,(k,v)=>Number(Q[u][v])*weights[j]*weights[k]/scale)),e=lanczos(A);
   let mx=Infinity;for(let u=0;u<N;u++)if(Math.abs(e.vector[u])>1e-13)mx=Math.min(mx,cap(ri[J[u]])/Math.abs(e.vector[u]));
   let best={L:0n,M:0n,delta:0n},amp=J.map(()=>0),bestK=0;
   for(let k=1;k<=64;k++){let a=J.map((j,u)=>Math.trunc(e.vector[u]*mx*k/64)),z=calc(i,J,Q,a,R);if(z.delta<best.delta){best=z;amp=a;bestK=k}}
   let bestNumerator=B+best.delta;results.push({root:i,degree:N,rootedPairs,terms,literal,eigenScaled:e.value,krylov:e.krylov,bestK,L:String(best.L),M:String(best.M),delta:String(best.delta),deltaApprox:Number(best.delta)/Number(H),numerator:String(bestNumerator),denominator:String(H),strictImprovement:best.delta<0n,amplitudes:J.map((j,u)=>[j,amp[u]]).filter(x=>x[1]!==0)});
 }
 return {matrixChecks,weightSum:W,m,D,minDegree:frac[min],minRoot:min,maxDegree:frac[max],maxRoot:max,fractionalOrderedEntries:frac.reduce((s,v)=>s+v,0),B:String(B),H:String(H),results};
}
module.exports={structure,weightedSplit};
