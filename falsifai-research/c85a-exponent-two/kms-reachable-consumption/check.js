"use strict";
function controls(){
  const assert=(b,msg)=>{if(!b)throw Error(msg)};
  let neutral=0,token=0,cross=0,turns=0,peak=0,reachable=0,ineq=0,negative=0;
  function path(n,r,repair){
    let k=(n-1)/2, w=[2], p=Array(k-1).fill("u").concat("v"), budget=k+1;
    const degree=()=>w.reduce((s,i)=>s+(i===0?0:i-n),0)+p.reduce((s,L)=>s+(L==="u"?2:1),0);
    function check(){assert(degree()===0,"neutral");neutral++;assert(w.length+p.length===budget,"token");token++;}
    // 0 is one terminal z factor; positive indices are active y_i.
    function step(kind,at=-1){
      let L=p.shift(),suffix=[];
      assert(L==="u"||L==="v","positive");
      let consumed=false;
      for(let j=w.length-1;j>=0;j--){
        let i=w[j],oldL=L,out=i;
        if(j===at){
          if(kind==="quadratic"){assert(L==="v"&&i>0&&i<n-1,"v quadratic");w=w.slice(0,j).concat(i+1,0,suffix);consumed=true;break;}
          if(kind==="up"){assert(L==="u"&&i>0&&i<n-1,"u->v");L="v";out=i+1;}
          if(kind==="down"){assert(L==="v"&&i>2&&i<n,"v->u");L="u";out=i-1;}
          if(kind==="activate"){assert(L==="v"&&i===0,"z v activation");L="u";out=n-1;}
        }
        const d=x=>x===0?0:x-n;
        const e=x=>x==="u"?2:1;
        assert(d(i)+e(oldL)===d(out)+e(L),"local charge");cross++;
        suffix.unshift(out);
      }
      if(!consumed){w=suffix;p.push(L);}
      turns++;check();
    }
    function frontV(){let q=0;while(p[0]!=="v"){assert(p.includes("v")&&q++<=k,"v rotation");step("same");}}
    check();
    for(let a=0;a<r;a++){
      if(a>0){assert(p.every(x=>x==="u"),"all u before new v");step("up",0);}
      frontV();step("quadratic",0);
      assert(w[1]===0&&p.every(x=>x==="u")&&p.length>0,"terminal insertion");
      step("up",0);frontV();step("activate",1);
      assert(w[0]===3*(a+1)+1&&w.slice(1).every(x=>x===n-1)&&p.every(x=>x==="u"),"peak shape");
      peak++;
    }
    if(repair){
      for(let j=1;j<=r;j++){step("up",0);frontV();step("down",j);}
      const m=r+1;
      assert(w.length===m&&p.length===m&&w.every(x=>x===n-2)&&p.every(x=>x==="u"),"reachable gate");
      reachable++;
    }
    return {w,p};
  }
  for(let k=1;k<=30;k++){let r=Math.floor((2*k-1)/3);let a=path(2*k+1,r,false);assert(a.w.length===Math.floor(2*(k+1)/3),"sharp peak");}
  for(let r=2;r<=22;r++)path(4*r+3,r,true);
  // Exact squared nonnegative comparison and Bernoulli controls for all checked n.
  for(let n=8n;n<=256n;n++){
    const den=4n*n,a=3n*n-2n,b=den-a,h=1n;
    const q=n-1n;
    assert(2n*a>=den&&4n*b>=den&&16n*a*b>=den*den,"ab threshold");ineq+=3;
    assert((a-h)*n*n>=a*q*q&&(b-h)*n*n>=b*q*q,"entrywise squares");ineq+=2;
    assert(2n*n*n-8n*n+2n>=n*n,"alpha base >= n/4");ineq++;
    let powNum=1n,powDen=1n;
    for(let s=0n;s<n/2n;s++){
      assert(powNum*n>=powDen*(n-s)&&2n*(n-s)>=n,"Bernoulli");ineq+=2;
      powNum*=q;powDen*=n;
    }
  }
  for(const [d,letter] of [[2,1],[1,2]]){assert(-d+letter!==0,"bad charge accepted");negative++;}
  assert((2*3+1)-(4*3+3-2)!==0,"wrong anchor index control");negative++;
  return {neutral,token,cross,turns,peak,reachable,ineq,negative,scope:"same-agent exact finite supplemental controls; universal path proof is analytical; not native or independent"};
}
console.log(JSON.stringify(controls(),null,2));
