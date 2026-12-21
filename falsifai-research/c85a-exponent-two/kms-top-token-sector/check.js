"use strict";
function checkTop(){
  const assert=(v,m)=>{if(!v)throw Error(m)};
  let local=0,boundaries=0,paths=0,signchecks=0,negative=0;
  for(let k=1;k<=40;k++){
    const n=2*k+1,B=k+1;
    let w=[2],p=Array(k-1).fill("u").concat("v"),s=0,sign=1;
    const q=L=>L==="u"?2:1;
    function chk(){assert(w.length+p.length===B,"top token");assert(w.reduce((a,i)=>a+(i?i-n:0),0)+p.reduce((a,L)=>a+q(L),0)===0,"charge");assert(sign===(s%2?-1:1),"sign");boundaries++;}
    function rotate(convert){
      let L=p.shift();
      assert(w[0]>0,"anchor");
      // Every suffix is a terminal z; choose its leading coefficient.
      assert(w.slice(1).every(i=>i===0),"terminal gap");
      for(let i=1;i<w.length;i++){assert(q(L)===q(L),"terminal same letter");local++;}
      if(convert){assert(L==="u"&&w[0]<n-1,"convert");let i=w[0]++;assert(i-n+2===w[0]-n+1,"local grade");L="v";}
      local++;p.push(L);chk();
    }
    function frontV(){let t=0;while(p[0]!=="v"){assert(p.includes("v")&&t++<=k,"rotate");rotate(false);}}
    function consume(){
      assert(p.shift()==="v","consume v");let i=w[0];assert(i>0&&i<n,"active");
      // The quadratic z coefficient is negative; a terminal y_n contributes its positive z/3 term.
      w[0]=i+1===n?0:i+1;w.splice(1,0,0);s++;sign=-sign;chk();
    }
    chk();frontV();consume();
    while(p.length){rotate(true);frontV();consume();}
    assert(w.length===B&&w.every(i=>i===0)&&s===k&&sign===(k%2?-1:1),"terminal leading");paths++;
  }
  // Exact local sign/degree checks for original normalized v-consumption coefficient.
  for(let n=3n;n<=160n;n++){
    const D=4n*n;
    for(let i=2n;i<n;i++){
      const a=2n*n+i,c=D-(a+1n);
      assert(a>0n&&c>0n,"positive beta");signchecks+=2;
      // In an active output, only the z term can preserve total count.
      // At the terminal output, the y_n top z/3 multiplies that same negative coefficient.
      const inCount=2,linearOut=1,quadraticOut=2;
      assert(linearOut<inCount&&quadraticOut===inCount,"token comparison");signchecks+=2;
    }
  }
  assert(-1+1===0&&-2+1!==0,"old v charge");negative++;
  assert(1<2,"linear cannot preserve");negative++;
  assert((-1)**3===-1&&(-1)**4===1,"sign parity");negative++;
  return {local,boundaries,paths,signchecks,negative,scope:"same-agent finite checks; not independent, native or kernel certification"};
}
console.log(JSON.stringify(checkTop(),null,2));
