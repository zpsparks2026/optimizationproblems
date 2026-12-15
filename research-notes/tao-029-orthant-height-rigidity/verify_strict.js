// Reconstruct the sharp 40-point boundary example using exact scaled integer dots.
const anchors=[],equator=[],sparse=[];
for(let i=0;i<4;i++)for(let s of [-1,1]){let a=[0,0,0,0,0];a[i]=2*s;anchors.push(a)}
for(let m=0;m<16;m++)equator.push(Array.from({length:4},(_,i)=>m&(1<<i)?1:-1).concat(0));
for(let b of [-1,1])for(let j of [0,2])for(let s of [-1,1])for(let t of [-1,1]){let a=[0,0,0,0,b];a[j]=s;a[j+1]=t;sparse.push(a)}
const points=anchors.concat(equator,sparse);
function dot4(a,b){return a.slice(0,4).reduce((v,x,i)=>v+x*b[i],0)+2*a[4]*b[4]}
let pairs=0;for(let i=0;i<points.length;i++){if(dot4(points[i],points[i])!==4)throw Error("norm");for(let j=i+1;j<points.length;j++){if(dot4(points[i],points[j])>2)throw Error("packing");pairs++}}
let bins=0;for(let m=0;m<32;m++){let s=Array.from({length:5},(_,i)=>m&(1<<i)?1:-1);let compatible=a=>a.every((x,i)=>x*s[i]>=0);let q=equator.filter(compatible).length,p=sparse.filter(compatible).length;if(q!==1||p!==2||2*q+p!==4)throw Error("mass");bins++}
console.log(JSON.stringify({points:points.length,pairs,bins,equator:equator.length,sparse:sparse.length,strictHigh:0,allBinsMassOne:true}));
