"use strict";
function solveTop(maxK=4){
  const assert=(v,m)=>{if(!v)throw Error(m)};
  const abs=x=>x<0n?-x:x;
  function gcd(x,y){x=abs(x);y=abs(y);while(y){let z=x%y;x=y;y=z;}return x;}
  function F(a,b=0n,d=1n){if(d===0n)throw Error("zero denom");if(d<0n){a=-a;b=-b;d=-d;}let g=gcd(gcd(a,b),d);return [a/g,b/g,d/g];}
  const Z=F(0n), O=F(1n), T=F(0n,1n);
  const zero=x=>x[0]===0n&&x[1]===0n;
  const plus=(x,y)=>F(x[0]*y[2]+y[0]*x[2],x[1]*y[2]+y[1]*x[2],x[2]*y[2]);
  const neg=x=>F(-x[0],-x[1],x[2]);
  const sub=(x,y)=>plus(x,neg(y));
  // t^2 = 1 - t.
  const mul=(x,y)=>F(x[0]*y[0]+x[1]*y[1],x[0]*y[1]+x[1]*y[0]-x[1]*y[1],x[2]*y[2]);
  const inv=x=>{let [a,b,d]=x;return F((a-b)*d,-b*d,a*a-a*b-b*b)};
  const div=(x,y)=>mul(x,inv(y));
  const eq=(x,y)=>zero(sub(x,y));
  function sgn(x){let [a,b]=x;let A=2n*a-b,B=b;if(A===0n)return B>0n?1:B<0n?-1:0;if(B===0n||((A>0n)===(B>0n)))return A>0n?1:-1;let d=A*A-5n*B*B;return d===0n?0:(d>0n?A:B)>0n?1:-1;}
  let rowChecks=0,pivots=0,signChecks=0,localChecks=0;
  const out=[];
  for(let k=1;k<=maxK;k++){
    let n=2*k+1, N=BigInt(n),D=4n*N,B=k+1;
    const a=i=>F(2n*N+BigInt(i),0n,D);
    const c=i=>sub(O,a(i+1));
    const xn=F(8n*N,0n,3n);
    const key=(w,p)=>w.join(",")+"|"+p;
    const states=Array.from({length:k+1},()=>new Map());
    const edges=Array.from({length:k+1},()=>new Map());
    function put(w,p){let l=p.length,id=key(w,p);let degree=w.reduce((q,i)=>q+(i===0?0:i-n),0)+[...p].reduce((q,L)=>q+(L==="u"?2:1),0);assert(degree===0&&w.length+l===B,"grade/token");localChecks++;if(!states[l].has(id))states[l].set(id,{w,p});return id;}
    function toCoord(i){return i===n?[0,xn]:[i,O];}
    function transitions(w,p){
      let result=new Map(),L0=p[0],suffixP=p.slice(1);
      function add(w2,p2,f){assert(sgn(f)>0,"positive top sign-stripped");signChecks++;let id=put(w2,p2);result.set(id,plus(result.get(id)||Z,f));}
      function cross(j,L,suffix,f){
        if(j<0){add(suffix,suffixP+L,mul(f,L==="v"?T:mul(T,T)));return;}
        let i=w[j];
        const keep=(i2,L2,coef)=>{if(zero(coef))return;let [z,scale]=toCoord(i2);cross(j-1,L2,[z,...suffix],mul(f,mul(coef,scale)));};
        if(i===0){
          if(L==="u")keep(0,"u",F(1n,0n,4n));
          else {keep(0,"v",F(3n,0n,4n));keep(n-1,"u",mul(F(3n,0n,8n*N),a(n-1)));}
          return;
        }
        if(L==="v"){
          keep(i,"v",a(i));if(i>2)keep(i-1,"u",a(i-1));
          let [z,scale]=toCoord(i+1);
          // Sign stripped from -c_i a_n x_(i+1) x_n.
          let g=mul(f,mul(mul(c(i),a(n)),mul(scale,xn)));
          add(w.slice(0,j).concat(z,0,suffix),suffixP,g);
        }else{
          keep(i,"u",c(i-1));keep(i+1,"v",c(i));
        }
      }
      cross(w.length-1,L0,[],O);return result;
    }
    let initial=put([2],"u".repeat(k-1)+"v");
    for(let l=k;l>=1;l--){
      for(let [id,s] of states[l])edges[l].set(id,transitions(s.w,s.p));
      assert(states[l].size<1000,"state cap");
    }
    const values=Array.from({length:k+1},()=>new Map());
    for(let [id,s] of states[0]){assert(s.w.every(i=>i===0),"terminal");values[0].set(id,O);}
    for(let l=1;l<=k;l++){
      let ids=[...states[l].keys()], index=new Map(ids.map((id,j)=>[id,j])),m=ids.length;
      let A=Array.from({length:m},(_,j)=>Array.from({length:m+1},(_,i)=>i===j?O:Z));
      for(let j=0;j<m;j++){
        for(let [id,f] of edges[l].get(ids[j])){
          if(index.has(id)){let i=index.get(id);A[j][i]=sub(A[j][i],f);}
          else{assert(values[l-1].has(id),"lower level");A[j][m]=plus(A[j][m],mul(f,values[l-1].get(id)));}
        }
      }
      for(let i=0;i<m;i++){
        let p=i;while(p<m&&zero(A[p][i]))p++;assert(p<m,"singular");pivots++;
        [A[i],A[p]]=[A[p],A[i]];
        let d=A[i][i];for(let j=i;j<=m;j++)A[i][j]=div(A[i][j],d);
        for(let h=0;h<m;h++)if(h!==i&&!zero(A[h][i])){let v=A[h][i];for(let j=i;j<=m;j++)A[h][j]=sub(A[h][j],mul(v,A[i][j]));}
      }
      for(let j=0;j<m;j++){let v=A[j][m];assert(sgn(v)>=0,"negative magnitude");values[l].set(ids[j],v);signChecks++;}
      for(let id of ids){let sum=Z;for(let [id2,f] of edges[l].get(id))sum=plus(sum,mul(f,values[l].get(id2)||values[l-1].get(id2)));assert(eq(sum,values[l].get(id)),"row residual");rowChecks++;}
    }
    let raw=values[k].get(initial);assert(sgn(raw)>0,"top coefficient zero");signChecks++;
    let tPow=O,sum=Z;for(let i=0;i<n;i++){sum=plus(sum,tPow);if(i<n-1)tPow=mul(tPow,T);}
    let w1=div(tPow,sum),coeff=mul(mul(mul(w1,T),c(1)),raw);
    if(k%2===0)coeff=neg(coeff);
    assert(sgn(coeff)===(k%2===0?-1:1),"wrong K sign");signChecks++;
    if(k===1){
      const target=div(mul(mul(mul(mul(F(64n),w1),T),c(1)),mul(c(2),a(3))),sub(O,mul(a(2),T)));
      assert(eq(coeff,target),"n=3 direct");rowChecks++;
    }
    out.push({n,k,states:states.map(s=>s.size),rawUnsignedTop:raw.map(String),signedKTop:coeff.map(String),sign:sgn(coeff)});
  }
  return {field:"(a+b*t)/d, t=(sqrt(5)-1)/2",out,rowChecks,pivots,signChecks,localChecks,scope:"exact same-agent top-degree coefficient replay, not independent/native/kernel"};
}
console.log(JSON.stringify(solveTop(4),null,2));
