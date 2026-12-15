function tailCheck(){
 let sizing=0,tail=0,negative=0;
 const assert=x=>{if(!x)throw Error("failed")};
 for(let t=16;t<=100000;t++){
   const d=31-Math.clz32(t),K=Math.floor((4*t+d-1)/d);
   assert(K*d>=4*t&&K<=t&&K*K>=t&&d*d<=16*t);sizing+=4;
   assert(16*8000<8000*(8000-1));tail++;
   const mutant=Math.floor(t/d);
   assert(mutant*d<4*t);negative++;
 }
 return {sizing,tail,negative};
}
console.log(JSON.stringify(tailCheck(),null,2));
