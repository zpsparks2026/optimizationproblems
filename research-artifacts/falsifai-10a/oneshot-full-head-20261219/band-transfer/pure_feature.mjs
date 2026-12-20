function pureFeature(){
const k=(i,j)=>i+","+j, parse=s=>s.split(",").map(Number), add=(a,b)=>{const z=new Map(a);for(const [s,v] of b)z.set(s,(z.get(s)||0n)+v);return new Map([...z].filter(x=>x[1]!==0n));}, mul=(a,b)=>{let z=new Map();for(const [s,v] of a)for(const [t,w] of b){const [i,j]=parse(s),[l,m]=parse(t),u=k(i+l,j+m);z.set(u,(z.get(u)||0n)+v*w);}return new Map([...z].filter(x=>x[1]!==0n));}, mon=(i,j,v)=>new Map([[k(i,j),BigInt(v)]]), scale=(a,v)=>mul(a,mon(0,0,v)), deriv=(a,axis)=>{let z=new Map();for(const [s,v] of a){let [i,j]=parse(s);if(axis===0&&i)z.set(k(i-1,j),v*BigInt(i));if(axis===1&&j)z.set(k(i,j-1),v*BigInt(j));}return z;}, sum=(...a)=>a.reduce(add,new Map());
const one=mon(0,0,1),t=mon(1,0,1),x=mon(0,1,1),om=add(one,scale(t,-1)),omsq=add(one,mon(2,0,-1));
const polys=[null,one];
for(let p=1;p<4;p++)polys.push(sum(mul(omsq,deriv(polys[p],0)),scale(mul(mul(om,x),deriv(polys[p],1)),-1),mul(add(scale(t,2*p-1),mul(om,x)),polys[p])));
const expected=[null,[[0,0,1]],[[1,0,1],[0,1,1],[1,1,-1]],[[0,0,1],[2,0,2],[0,1,-2],[1,1,6],[2,1,-4],[0,2,1],[1,2,-2],[2,2,1]],[[1,0,9],[3,0,6],[0,1,9],[1,1,-27],[2,1,36],[3,1,-18],[0,2,-6],[1,2,21],[2,2,-24],[3,2,9],[0,3,1],[1,3,-3],[2,3,3],[3,3,-1]]];
function eq(a,b){return add(a,scale(b,-1)).size===0;}
function bin(n,j){let v=1n;for(let i=1;i<=j;i++)v=v*BigInt(n-i+1)/BigInt(i);return v;}
const rows=[];
for(let p=1;p<=4;p++){
const E=sum(...expected[p].map(([i,j,v])=>mon(i,j,v)));if(!eq(E,polys[p]))throw Error("coefficient mismatch");
const deg=p-1;let fac=1n;
for(let j=1;j<p;j++){fac*=BigInt(j);const A=Array.from({length:deg+1},(_,i)=>(E.get(k(i,0))||0n)-fac*(E.get(k(i,j))||0n));const B=Array(deg+1).fill(0n);
for(let l=0;l<=deg;l++)for(let i=l;i<=deg;i++)B[l]+=A[i]*bin(i,l)*BigInt(p-1)**BigInt(i-l)*BigInt(p)**BigInt(deg-i);
// B is p^deg times difference at t=(p-1+s)/p. Convert to Bernstein basis on [0,1] with common denominator deg!.
let ff=1n;for(let i=2;i<=deg;i++)ff*=BigInt(i);
const C=B.map((_,j)=>B.slice(0,j+1).reduce((u,v,l)=>u+v*bin(j,l)*(ff/bin(deg,l)),0n));
if(C.some(v=>v<0n))throw Error("dominance");
rows.push({p,j,shift_power:B.map(String),scaled_bernstein:C.map(String),scale:(BigInt(p)**BigInt(deg)*ff).toString()});
}
}
let bad=add(polys[4],mon(1,1,1));if(eq(bad,sum(...expected[4].map(([i,j,v])=>mon(i,j,v)))))throw Error("mutation missed");
return {polynomial_matches:4,dominance_inequalities:rows.length,mutation_rejected:true,rows};}
console.log(JSON.stringify(pureFeature(),null,2));
