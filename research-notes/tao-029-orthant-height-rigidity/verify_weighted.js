const D=16;let strict=0,less=0,equal=0,greater=0,three=0,two=0,weighted=0;
for(let a=0;a<=8;a++)for(let b=0;b<=8;b++)for(let c=0;c<=8;c++)for(let d=0;d<=8;d++){let x=[a,b,c,d],q=D*D-x.reduce((s,v)=>s+v*v,0);if(2*q<=D*D)continue;strict++;let sum=a+b+c+d,z=x.filter(v=>!v).length;if(sum<D)less++;else if(sum===D)equal++;else greater++;
for(let i=0;i<4;i++){if(q<=x[i]*x[i])throw Error("three-support strict comparison");three++}
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){if(2*q<=D*D)throw Error("two-support strict comparison");two++}
let bins=0;for(let m=0;m<16;m++)if(x.every((v,i)=>!v||m&(1<<i)))bins++;if(bins!==2**z)throw Error("bin multiplicity");weighted++}
if(!less||!equal||!greater)throw Error("branch controls");
console.log(JSON.stringify({denominator:D,strict,less,equal,greater,three,two,weighted,allThreeBranchesObserved:true}));
