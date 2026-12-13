console.log(JSON.stringify((function scalarRepair(){
 const ok=(v)=>{if(!v)throw Error("scalar guard")};let checks=0;
 for(const v of [4n*(1n<<14n)<3n*(1n<<15n),8*8<7*32768,28*9<8*32768,19*18<7*32768,27*36<19*32768,151*9<32768,16*20<3*32768,270383n**200n>(1n<<287n)*100000n**200n,3n*270383n*10000n*1000000000n<8114940414n*100000n*9998n]){ok(v);checks++}
 return {exactScalarChecks:checks};
})(),null,2));
