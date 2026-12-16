"use strict";
function replay(){
  const prime=1009,mod=x=>((x%prime)+prime)%prime;
  function inv(x){x=mod(x);let y=1,p=prime-2;while(p){if(p&1)y=mod(y*x);x=mod(x*x);p>>=1;}return y;}
  const k=(i,j)=>i+","+j, pair=s=>s.split(",").map(Number);
  function put(M,i,j,v){let key=k(i,j),z=mod((M.get(key)||0)+v);if(z)M.set(key,z);else M.delete(key);}
  function plus(A,B,s=1){let C=new Map(A);for(let [key,v]of B){let [i,j]=pair(key);put(C,i,j,s*v);}return C;}
  function mul(A,B){let rows=new Map();for(let[key,v]of B){let[i,j]=pair(key);if(!rows.has(i))rows.set(i,[]);rows.get(i).push([j,v]);}let C=new Map();for(let[key,v]of A){let[i,j]=pair(key);for(let[l,w]of rows.get(j)||[])put(C,i,l,v*w);}return C;}
  const comm=(F,A)=>plus(mul(F,A),mul(A,F),-1);
  function assert(x,msg){if(!x)throw Error(msg);}
  function eq(A,B){return plus(A,B,-1).size===0;}
  function build(n,h){let v=[{j:1,g:0,p:-1,t:0}],F=new Map(),edges=[];for(let i=0;i<v.length;i++){let x=v[i];if(x.g>=h+1||x.j===n)continue;let q=mod(2*4**x.j),den=inv(q*q+1),a=mod(2*q*den),s=mod((q*q-1)*den);assert(den!==0,"bad prime");for(let [j,w,t]of [[1,a,1],[x.j+1,s,-1]]){let c=v.length;v.push({j,g:x.g+1,p:i,t});put(F,c,i,w);edges.push({p:i,c,t,j:x.j});}}return{v,F,edges};}
  function anc(v,i,L){for(let z=0;z<L&&v[i].p>=0;z++)i=v[i].p;return i;}
  function restrict(A,v,L){let B=new Map();for(let[key,x]of A){let[i,j]=pair(key);if(v[i].g===v[j].g&&anc(v,i,L)===anc(v,j,L))B.set(key,x);}return B;}
  let seed=9051612;function rnd(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed;}
  let out={graphs:0,terminalClusters:0,signSplits:0,commutatorEntries:0,offblockEntries:0,diagonalFlowChecks:0,coefficientChecks:0,c030Rows:0,c030Controls:0,negativeControls:0};
  for(let n=3;n<=7;n++)for(let h=3;h<=8;h++){
    let {v,F,edges}=build(n,h);out.graphs++;
    for(let L=1;L<=Math.min(n-1,h);L++){
      let groups=new Map();for(let i=0;i<v.length;i++)if(v[i].g<=h){let key=v[i].g+":"+anc(v,i,L);if(!groups.has(key))groups.set(key,[]);groups.get(key).push(i);}
      for(let group of groups.values()){assert(group.filter(i=>v[i].j===n).length<=1,"terminal uniqueness");out.terminalClusters++;}
      for(let sym of [false,true]){
        let A=new Map();for(let group of groups.values())for(let i of group)for(let j of group){if(sym&&j<i)continue;let x=(rnd()%31)-15;put(A,i,j,x);if(sym&&i!==j)put(A,j,i,x);}
        let A0=restrict(A,v,L-1),O=plus(A,A0,-1),C=comm(F,A),C0=comm(F,A0),FO=mul(F,O),OF=mul(O,F);
        let sign=i=>v[anc(v,i,L-1)].t===-1?-1:1;
        let signed=new Map();for(let[key,x]of C){let[i,j]=pair(key),left=v[i].p<0?1:sign(v[i].p);put(signed,i,j,left*sign(j)*x);}
        let odd=plus(C,signed,-1),even=plus(C,signed);
        let two=M=>{let z=new Map();for(let[key,x]of M)z.set(key,mod(2*x));return z;};
        assert(eq(odd,two(FO)),"odd extraction");assert(eq(even,two(plus(C0,OF,-1))),"even extraction");out.signSplits+=2;out.commutatorEntries+=C.size;out.offblockEntries+=FO.size;
        for(let[key,x]of O){let[i,j]=pair(key);assert(anc(v,i,L)===anc(v,j,L)&&anc(v,i,L-1)!==anc(v,j,L-1),"support");if(sym)assert(!(v[i].j===n&&v[j].j===n),"QOQ");}
      }
    }
    for(let rep=0;rep<10;rep++){
      let x=v.map(z=>z.g<=h?rnd()%23:0),T=x.reduce((a,b)=>a+b,0),R=0,Es=0,Ef=0;
      for(let i=0;i<v.length;i++)if(v[i].j===1)R+=x[i];
      for(let e of edges){let d=Math.abs(x[e.p]-x[e.c]);if(e.t===-1)Es+=d;else if(e.j<=2)Ef+=d;}
      assert(R<=Ef+Es,"root divergence");assert(T<=n*(R+Es),"chain sum");assert(T<=n*(Ef+2*Es),"combined");out.diagonalFlowChecks+=3;
    }
    for(let j=1;j<n;j++){let q=2n*4n**BigInt(j),a=2n*q,s=q*q-1n,d=q*q+1n;let lhs=j<=2?d*d*(s*s+4n*a*a):4n*d*d*a*a;assert(lhs<289n*a*a*s*s,"17 coefficient");out.coefficientChecks++;}
  }
  {let {v,F}=build(4,5),group=[];for(let i=0;i<v.length;i++)if(v[i].g===3&&v[i].j===4)group.push(i);let t=group[0],g=anc(v,t,2),j=v.findIndex((x,i)=>x.g===3&&x.j===2&&anc(v,i,2)===g);assert(j>=0,"negative path");let A=new Map([[k(t,j),1]]);assert(mul(F,A).size===0&&mul(A,F).size>0,"nonselfadjoint terminal negative");out.negativeControls++;
   let p=v.findIndex(x=>x.g===2),q=v.findIndex((x,i)=>x.g===2&&x.p!==v[p].p);let B=new Map([[k(p,q),1]]);assert(restrict(B,v,1).size===0&&mul(B,F).size>0,"nonlocal sibling negative");out.negativeControls++;
   let C=new Map([[k(p,p),1]]);assert(comm(F,C).size>0,"boundary omitted negative");out.negativeControls++;}
  for(let n=3;n<=500;n++){let den=4*n;for(let i=2;i<=n;i++){let a=2*n+i,c=den-a,val=a*a+c*c+(i<n?a*(c-1):0)+(i>2?(a-1)*c:0);assert(val<=den*(den-1),"C030 weighted row");if(i>2&&i<n){assert(val===den*(den-1)&&a*a+c*c+2*a*c>den*(den-1),"C030 control");out.c030Controls++;}out.c030Rows++;}assert(49152*n*n+258*n<=50000*n*n,"C030 product");out.c030Rows++;}
  for(let i=1;i<=512;i++){assert(BigInt(65*(2*i+10))<=2n**BigInt(i+9),"C030 tail");out.c030Rows++;}
  return out;
}
console.log(JSON.stringify(replay(),null,2));
