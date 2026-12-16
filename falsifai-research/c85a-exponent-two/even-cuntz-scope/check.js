'use strict';
function runChecks(){
  const result={arithmetic:0,tail:0,geometry:0,dyadic:0,prefix:0,negative:0,smallThresholdSkipped:0};
  const assert=(x,m)=>{if(!x)throw Error(m)};
  const mod=(x,p)=>((x%p)+p)%p;
  const ceilLog2=x=>x<=1n?0:(x-1n).toString(2).length;
  const flLog2=x=>BigInt(x).toString(2).length-1;
  function params(m,minimum){
    const p=m-1,inv=(p+1)/2;
    const n=minimum+BigInt(mod(inv-Number(minimum%BigInt(p)),p));
    const t=ceilLog2(n),a=flLog2(t),base=Math.ceil(4*t/a);
    const K=base+mod(inv-base,p),N=8*K+1+2*mod(-2,p);
    return {p,n,t,a,base,K,N};
  }
  for(let m=2;m<=80;m+=2)for(let T of [...Array.from({length:241},(_,i)=>16+i),512,1024,2048,4096,8192,16384])for(let offset of [-17n,0n,13n]){
    const minimum=(1n<<BigInt(T))+offset;
    const {p,n,t,a,base,K,N}=params(m,minimum);
    assert(n>=minimum&&n<minimum+BigInt(p),"n round");
    assert(K>=base&&K<base+p,"K round");
    assert(mod(2*K-1,p)===0&&mod(N-1,p)===0&&(2n*BigInt(N)*n-1n)%BigInt(p)===0n,"leaf congruence");
    assert(N%2===1&&N>=8*K+1,"N odd lower");
    result.arithmetic+=4;
    if(N>9*K){result.smallThresholdSkipped++;continue;}
    assert(BigInt(K+1)<=n&&K*K>=t&&K*a>=4*t,"tail exponent");
    const ell=ceilLog2(BigInt(N)),B=7680n*n*10000000000n*BigInt(K*K*ell);
    assert(2n*BigInt(ceilLog2(B))<=n,"residual");
    result.tail+=2;
  }
  for(let K=1;K<=60;K++)for(let N of [...new Set([8*K+1,9*K-(1-9*K%2),8*K+1+2*Math.floor((K-1)/4)])]){
    if(N<8*K+1||N>9*K||N%2!==1)continue;
    const off=[0];
    for(let j=1;j<=K;j++){let h=Math.ceil(j/2),s=j%2?1:-1;off.push(s*2*h,s*(2*h-1));}
    assert(new Set(off.map(x=>mod(x,N))).size===2*K+1,"distinct");result.geometry++;
    for(let x of off)for(let y of off)if(x!==y){let gap=Math.abs(x-y);assert(gap>=1&&2*gap<N&&gap<=4*K,"diameter");result.geometry++}
    const ell=ceilLog2(BigInt(N));
    assert(1+ceilLog2(BigInt(4*K))<=ell&&N<=10*K&&N<=12*K,"harmonic");result.dyadic++;
  }
  for(let m=2;m<=30;m++)for(let j=1;j<=5;j++){
    const leaves=[];for(let i=0;i<j;i++)for(let k=0;k<m-1;k++)leaves.push(Array(i).fill(m-1).concat(k));
    leaves.push(Array(j).fill(m-1));
    assert(leaves.length===1+j*(m-1),"count");
    let sum=0n;
    for(let a of leaves){sum+=BigInt(m)**BigInt(j-a.length);for(let b of leaves)if(a!==b){assert(!(a.length<=b.length&&a.every((x,i)=>x===b[i])),"prefix");result.prefix++;}}
    assert(sum===BigInt(m)**BigInt(j),"full Kraft sum");result.prefix+=2;
    assert(sum-1n<BigInt(m)**BigInt(j),"missing last leaf");result.negative++;
  }
  for(let m=3;m<=81;m+=2){const p=m-1;for(let k=1;k<=80;k++){assert(mod(2*k-1,p)!==0,"odd m parity");result.negative++;}}
  for(let K=3;K<=100;K+=5){ // 2K=1 mod 5, fixed N=8K+1 is 0 mod 5
    assert((2*K-1)%5===0&&(8*K+1)%5===0,"fixed N failure");result.negative++;
  }
  return result;
}
console.log(JSON.stringify(runChecks(),null,2));
