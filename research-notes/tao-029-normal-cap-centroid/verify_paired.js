const D=20,dd=D*D;
if(40000-4*81*100-4*81*81/4!==1039)throw Error("small height rational margin"); // common denominator 40000: 1-4q-4q²
if(63+80-30!==113||113<=100)throw Error("b0 lower bound");
let grid=0,ep0=0,ep1=0,ep2=0,lowPairs=0,multiplicity=0;
for(let a=0;a<=10;a++)for(let b=a;b<=10;b++)for(let c=b;c<=10;c++)for(let d=c;d<=10;d++){
 const q=dd-a*a-b*b-c*c-d*d,L=a+b+c+d;
 if(2*q<=dd||5*L<4*D)continue;
 grid++;
 // a_normal>7/10, L>=4/5, m<=1/2. sqrt(19)/20>1/5.
 if(100*q<=49*dd||5*L<4*D||2*d>D||19<=16)throw Error("endpoint0 assumptions");ep0++;
 // endpoint .5: a_normal>1-(L-m)/D when right side positive.
 const v=D-L+d;if(v>=0&&q<=v*v)throw Error("endpoint1");ep1++;
 if(2*q<=dd)throw Error("endpoint2");ep2++;
}
for(let A=0;A<=81;A++)for(let B=0;B<=81;B++){
 // denominators 400. Each sqrt(1-4A/400)>=sqrt(19/100)> 81/200.
 // Square both sides with common denominator 40000.
 if(100*(400-4*A)<=4*81*81/4||100*(400-4*B)<=4*81*81/4)throw Error("pair lower");
 // sqrt(AB)/400<=81/400.
 if(A*B>81*81)throw Error("normal product");lowPairs++;
}
for(let i=0;i<81;i++){
 let v=[],x=i;for(let k=0;k<4;k++){v.push((x%3)-1);x=Math.floor(x/3)}
 let count=0;for(let m=0;m<16;m++)if(v.every((s,k)=>s===0||s===((m>>k&1)?1:-1)))count++;
 if(count!==2**v.filter(s=>s===0).length)throw Error("multiplicity");multiplicity++;
}
// x=(5,3,0,0)/10 with squared height 66/100: unit and mutual opposite-height dot -32/100.
if(25+9+66!==100||25+9-66!==-32||5+3!==8||66<=50)throw Error("local pair");
if(!grid)throw Error("empty high controls");
console.log(JSON.stringify({denominator:D,highProjectionPatterns:grid,endpoint0:ep0,endpoint1:ep1,endpoint2:ep2,smallHeightPairs:lowPairs,signMultiplicity:multiplicity,exactLocalPair:true,pairedBinsForLocalPair:4,positiveMargin:"1039/40000"}));
