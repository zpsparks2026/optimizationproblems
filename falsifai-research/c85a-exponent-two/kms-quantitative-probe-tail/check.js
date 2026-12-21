"use strict";
const run=function(){
let checks=0,negative=0;
const A=(x,y)=>{checks++;if(!x)throw Error(y)};
const N=(x,y)=>{if(x)throw Error("negative accepted "+y);negative++};
const abs=x=>x<0n?-x:x;
for(let n=4n;n<=512n;n++){
 const den=4n*n*n,num=(3n*n-2n)*(n-2n)+3n*(n+2n);
 A(16n*num>=5n*den,"jump lower");A(4n*num<=3n*den,"jump upper");
 const q=256n, ar=3n*n-2n,cr=n+2n,ad=4n*n;
 const F=(j)=>[(2n*j+q)*(3n*q*(n-1n)-n*(2n*j+q)),3n*q*q*n];
 const fp=(j)=>[2n*(3n*q*(n-1n)-2n*n*(2n*j+q)),3n*q*n];
 for(let k=0n;k<=q;k++){
   const [f,fd]=F(k),[f1,fpd]=fp(k);
   A(abs(f)<=3n*fd,"F");A(2n*abs(f1)<=5n*fpd,"F prime");
   if(k<=q/4n){
     const [g,gd]=F(4n*k),[g1,g1d]=fp(4n*k);
     const v=f*ad*n*3n*q+ar*(n-2n)*(8n*k+q)*fd-cr*g*n*3n*q;
     const vd=fd*ad*n*3n*q;
     A(abs(v)<=5n*vd,"left density");
     const dv=f1*ad*n*3n+ar*(n-2n)*8n*fpd-cr*4n*g1*n*3n;
     const dvd=fpd*ad*n*3n;
     A(abs(dv)<=9n*dvd,"left derivative");
     if(k===q/4n) A((v*fd-f*vd)*den===num*vd*fd,"actual jump identity");
   }
 }
}
A(649n*32n<3n*8192n,"projection variation");
A(3n*16n>9n*5n,"t>=3/5 implies t>9/16");
A(3n*16n>8n,"1-t>=3/8>1/16");
A(25n<48n,"t<=5/8<sqrt(3/4)");
A(8n<9n,"sqrt2<3/2");
A(3n<7n,"annulus geometric factor <1");
A(9n*4n+3n*5n<7n*8n,"upper approximation constant");
A(7n<8n,"finite window upper");
N(0n*16n>=5n,"omit actual jump");
N(649n*32n<3n*1024n,"oversized interval variation");
return {checks,negative,dimensions:[4,512],grid_denominator:256,scope:"same-agent exact sampled controls; universal proof analytical"};
};
console.log(JSON.stringify(run(),null,2));
