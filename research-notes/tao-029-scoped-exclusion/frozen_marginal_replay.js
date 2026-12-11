function evaluate(w){
const comb=(n,k)=>{let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n-j+1)/BigInt(j);return z};
const combos=(a,k)=>{let R=[];function f(i,c){if(c.length===k){R.push(c.slice());return}for(let j=i;j<=a.length-k+c.length;j++){c.push(a[j]);f(j+1,c);c.pop()}}f(0,[]);return R};
const det=(A)=>{if(!A.length)return 1n;if(A.length===1)return A[0][0];let z=0n;for(let j=0;j<A.length;j++)z+=(j%2?-1n:1n)*A[0][j]*det(A.slice(1).map(row=>row.filter((_,i)=>i!==j)));return z};
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,rat=(a,b)=>{let g=gcd(a,b);return `${a/g}/${b/g}`};
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],I=[0,1,2,3],N=w.N,d=BigInt(w.den),W=BigInt(w.weights_den);
const bounds={1:{1:[549,1171]},2:{1:[1339,2101],2:[4485,11030]},3:{1:[2199,2961],2:[16126,29215],3:[39412,96097]},4:{1:[3129,3751],2:[36723,52753],3:[191534,329758],4:[374614,773001]}};
let T={},weight=0n;
for(const row of w.support){let a=BigInt(row[6]);if(a<=0n)throw Error("nonpositive weight");weight+=a;let G=I.map(i=>I.map(j=>i===j?d:0n));E.forEach(([i,j],k)=>G[i][j]=G[j][i]=BigInt(row[k]));
const gram=A=>det(A.map(i=>A.map(j=>G[i][j])));
for(let s=1;s<=3;s++)for(const A of combos(I,s)){
let g=gram(A);if(g<0n)throw Error("non-PSD anchor");let bin=combos(A,2).map(([i,j])=>Number(G[i][j])).sort((a,b)=>a-b).join(","),rem=I.filter(i=>!A.includes(i));
for(let k=1;k<=4-s;k++){let key=`${s}/${k}/${bin}`,q=T[key]||{a:0n,b:0n,s,k,bin};q.a+=a*g;for(let B of combos(rem,k)){let v=gram(A.concat(B));if(v<0n)throw Error("non-PSD extension");q.b+=a*v}T[key]=q}
}}
if(weight!==W)throw Error("normalization");
let groups={},fail=[],zeros=0;
for(const q of Object.values(T)){let {a,b,s,k,bin}=q;if(!a){if(b!==0n)throw Error("singular transfer");zeros++;continue}let n=comb(N-s,k)*b,D=comb(4-s,k)*d**BigInt(k)*a,[lo,hi]=bounds[5-s][k].map(BigInt);let g1=100n*n-lo*D,g2=hi*D-100n*n;let label=`${s}/${k}`,val=Number(n)/Number(D),z=groups[label]||{bins:0,below:0,above:0,min:{value:Infinity},max:{value:-Infinity}};z.bins++;if(val<z.min.value)z.min={value:val,bin,exact:rat(n,D)};if(val>z.max.value)z.max={value:val,bin,exact:rat(n,D)};if(g1<0n){z.below++;fail.push({s,k,bin,side:"lower",ratio:rat(n,D),margin:rat(g1,100n*D),anchor_weighted_minor:rat(a,W*d**BigInt(s))})}if(g2<0n){z.above++;fail.push({s,k,bin,side:"upper",ratio:rat(n,D),margin:rat(g2,100n*D),anchor_weighted_minor:rat(a,W*d**BigInt(s))})}groups[label]=z}
return {atoms:w.support.length,groups,singular_zero_bins:zeros,failures:fail};
}
if(require.main===module){const fs=require('fs');for(const path of process.argv.slice(2))console.log(JSON.stringify(evaluate(JSON.parse(fs.readFileSync(path,'utf8'))),null,2));}
module.exports={evaluate};
