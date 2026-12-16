"use strict";
function cylinderChecks(){
  let counts={partition:0,matrixUnits:0,pullback:0,pushforward:0,periodicRecurrence:0,prefix:0,negative:0};
  const assert=(x,m)=>{if(!x)throw Error(m)}, same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  for(let K=1;K<=8;K++){
    let d=2*K,N=8*K+1,mod=x=>(x%N+N)%N;
    let off=p=>{let j=p%K+1,k=Math.ceil(j/2);return (j%2?1:-1)*(p<K?2*k:2*k-1)};
    const T=(b,p,x)=>x&&x[0]===b?(p===-1?x:[1-b,mod(x[1]+off(p)),d*x[2]+p]):null;
    const adj=(b,p,x)=>!x?null:p===-1?(x[0]===b?x:null):(x[0]===1-b&&x[2]%d===p?[b,mod(x[1]-off(p)),Math.floor(x[2]/d)]:null);
    const M=(b,i,j,x)=>T(b,i,adj(b,j,x));
    const value=(x,m)=>x?(x[0]+2*x[1]+3*(x[2]%d**m))%101:0;
    for(let b=0;b<=1;b++)for(let g=0;g<N;g++)for(let h=0;h<2*d+3;h++){
      let x=[b,g,h];
      for(let color=0;color<2;color++){
        let found=0;
        for(let p=-1;p<d;p++){
          let y=adj(color,p,x);
          if(y){found++;assert(same(T(color,p,y),x),"partition inverse");}
          counts.partition++;
        }
        assert(found===1,"partition cover");
        for(let i=-1;i<d;i++)for(let j=-1;j<d;j++){
          let y=adj(color,j,x);
          assert(same(adj(color,i,T(color,j,y)),i===j?y:null),"orthogonal initial");
          let k=(h+g+i+1)%(d+1)-1,l=(h+j+1)%(d+1)-1;
          assert(same(M(color,i,j,M(color,k,l,x)),j===k?M(color,i,l,x):null),"matrix unit multiply");
          counts.matrixUnits+=2;
        }
      }
      for(let p=0;p<d;p++)for(let m=0;m<=3;m++){
        let y=T(b,p,x),xh=[b,g,h+d**m],yh=[y[0],y[1],y[2]+d**(m+1)];
        assert(value(T(b,p,x),m)===value(T(b,p,xh),m),"pullback periodicity");counts.pullback++;
        assert(value(adj(b,p,y),m)===value(adj(b,p,yh),m),"pushforward periodicity");counts.pushforward++;
      }
      // A finite polynomial stage followed by an exact parent transport.
      const local=(y,m)=>{let z=0;for(let p=-1;p<d;p++){let a=value(T(y[0],p,y),m);z=(z+a*a+(p+1)*a)%101;}return z;};
      const parent=y=>adj(1-y[0],y[2]%d,y);
      for(let m=1;m<=3;m++){
        let F=y=>(local(y,m)+2*local(parent(y),m))%101;
        assert(F(x)===F([b,g,h+d**(m+1)]),"parent plus polynomial closure");
        counts.periodicRecurrence++;
      }
    }
    let test=[1,mod(off(d-1)),d-1];
    assert(adj(0,d-1,test)!==null&&Array.from({length:d-1},(_,p)=>adj(0,p,test)).every(y=>y===null),"omitted range control");counts.negative++;
    let x=[0,0,1],y=T(0,0,x),bad=[0,mod(y[1]-off(0)+1),Math.floor(y[2]/d)];
    assert(!same(T(0,0,bad),y),"wrong label control");counts.negative++;
  }
  // Complete binary prefix family: 1, 01, ..., 0^(m-2)1, 0^(m-1).
  for(let m=2;m<=80;m++){
    let words=Array.from({length:m},(_,i)=>"0".repeat(i)+(i===m-1?"":"1"));
    let sum=0n;
    for(let i=0;i<m;i++){sum+=1n<<BigInt(m-1-words[i].length);for(let j=0;j<m;j++)if(i!==j){assert(!words[j].startsWith(words[i]),"prefix");counts.prefix++;}}
    assert(sum===1n<<BigInt(m-1),"Kraft equality");counts.prefix++;
    assert(sum-(1n<<BigInt(m-1-words[m-1].length))<1n<<BigInt(m-1),"missing complement control");counts.negative++;
  }
  return counts;
}
console.log(JSON.stringify(cylinderChecks(),null,2));
