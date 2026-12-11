const D=100000000n,U=D*D;
const ceil=(a,b)=>(a+b-1n)/b;
function root(a){if(a<2n)return a;let x=a,y=(x+1n)/2n;while(y<x){x=y;y=(x+a/x)/2n}return x}
function replay(p,q,rounds=8,err=0){p=BigInt(p);q=BigInt(q);const C=q*q-p*p,S=2n*p*q,A=q*q+p*p,H=ceil((D+2n*BigInt(err))*A,2n*(C-S)), E=[0n,D/5n,3n*D/10n,H];if(!(C>S&&2n*C*S<=A*A&&4n*S*S<=3n*A*A))throw Error("anchor");let V=new Map(),feas=0,candidates=0;
for(let n=0;n<243;n++){let k=n,L=[],R=[];for(let i=0;i<5;i++){let z=k%3;k=Math.floor(k/3);L.push(E[z]);R.push(E[z+1])}
for(let r=0;r<rounds;r++)R=R.map((x,i)=>{let h=ceil(A*(D+2n*BigInt(err))+2n*S*R[(i+1)%5],2n*C);return x<h?x:h});
let l=L.map(x=>x*x),h=R.map(x=>x*x);if(l.some((x,i)=>x>h[i])||l.reduce((a,b)=>a+b,0n)>U||h.reduce((a,b)=>a+b,0n)<U)continue;feas++;
for(let j=0;j<5;j++)for(let m=0;m<16;m++){let v=Array(5).fill(0n),s=0n,b=0;for(let i=0;i<5;i++)if(i!==j){v[i]=(m>>b++&1)?h[i]:l[i];s+=v[i]}v[j]=U-s;candidates++;if(v[j]>=l[j]&&v[j]<=h[j]){let z=v.map(root);V.set(z.join(","),z)}}}
let v=[...V.values()],best=U,checks=0;for(let i=0;i<v.length;i++)for(let j=i;j<v.length;j++){let s=0n;for(let k=0;k<5;k++)s+=v[i][k]*v[j][k];if(s<best)best=s;checks++}return {p:String(p),q:String(q),rounds,boxes:243,feasible_boxes:feas,vertex_candidates:candidates,unique_lower_vertices:v.length,pair_checks:checks,lower_dot_numerator:String(best),denominator:String(U),passes:2n*best>U}}
const good=replay(9,125,8,5000),bad=replay(9,125,8,10000);
if(!good.passes||bad.passes||good.lower_dot_numerator!=="5004698232265212")throw Error("control");
console.log(JSON.stringify({good,bad},null,2));
