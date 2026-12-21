// Exact integer checks, rational grid y=Y/den,z=Z/den.
let checks=0,negative=0;
function assert(b){if(!b)throw Error("failed");checks++}
function test(Y,Z,d){
 // D=(d+3Z-Y)/(4d), ratio=(4Z+2d)/(d+3Z-Y)
 let q=d+3n*Z-Y,p=4n*Z+2n*d;
 assert(16n*q>=12n*d); // D>=3/16
 assert(p>=0n&&p<=4n*q);
 // alpha/t=p/(6q), ct/t=1/3
 let b=2n*q-p; assert(p+(b<0n?-b:b)<=6n*q);
}
for(let i=0n;i<=128n;i++){
 test(4n*i,128n+3n*i,512n);
 test(128n+3n*i,i,512n);
 for(let j=0n;j<=128n;j++)test(i,j,512n);
}
assert(353n*108n*7n===63n*353n*12n);
assert(290n*108n*7n===63n*290n*12n);
assert(25n*16n*8n*27n===50n*576n*3n);
assert(128n*353n===45184n);
// t>3/5 via t^2+t=1; 5t/3>1
if(3n*3n+3n*5n<5n*5n)negative++;
if(1n+3n*0n-1n===0n)negative++;
if(negative!==2)throw Error("negative controls");
console.log(JSON.stringify({checks,negative,grid:128}));
