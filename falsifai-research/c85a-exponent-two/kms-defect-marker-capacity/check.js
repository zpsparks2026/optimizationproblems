function run(){
const assert=(b,msg)=>{if(!b)throw Error(msg)};
const add=([a,b],[c,d])=>[a+c,b+d],neg=([a,b])=>[-a,-b],sub=(x,y)=>add(x,neg(y)),mul=([a,b],[c,d])=>[a*c+b*d,a*d+b*c-b*d];
const I=[1n,0n],t=[0n,1n],ti=[1n,1n],zero=[0n,0n];
function sign([a,b]){const p=2n*a-b,q=b;if(!q)return p===0n?0:p>0n?1:-1;if(!p)return q>0n?1:-1;if((p>0n)===(q>0n))return p>0n?1:-1;const c=p*p-5n*q*q;return c===0n?0:c>0n?(p>0n?1:-1):(q>0n?1:-1)}
const eq=(x,y)=>sign(sub(x,y))===0;
const pos=[I],inv=[I];for(let i=1;i<=1024;i++){pos.push(mul(pos[i-1],t));inv.push(mul(inv[i-1],ti))}
const pow=k=>k>=0?pos[k]:inv[-k];
let capacityChecks=0,thresholdChecks=0,negative=0,wordChecks=0,termChecks=0;
for(let i=4;i<=512;i++){let sum=zero;for(let a=0;a<=i-3;a++){sum=add(sum,pow(-a));const lhs=mul(pow(i-3),sum),rhs=mul(pow(i-5-a),sub(I,pow(a+1)));assert(eq(lhs,rhs),"geometric capacity");capacityChecks++;if(a<=i-5 || i===4&&a===0){assert(sign(sub(I,lhs))>0,"strict threshold");thresholdChecks++}if(i>=6&&a===i-4){assert(sign(sub(I,lhs))<0,"larger count cannot use capacity");negative++}}}
assert(eq(add(t,mul(t,t)),I),"Cuntz partition boundary");negative++;
const mm=(a,b)=>[a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3]],ma=(a,b)=>a.map((x,i)=>x+b[i]),ms=(a,b)=>a.map((x,i)=>x-b[i]),scale=(a,c)=>a.map(x=>x*c),mi=[1n,0n,0n,1n],mz=[0n,0n,0n,0n];
const D=[1n,2n,-1n,0n],X=[0n,-1n,3n,2n],R=ms(ms(mm(D,X),mm(X,D)),mi),M={D,X,R};
function value(w){let a=mi;for(const c of w)a=mm(a,M[c]);return a}
const memo=new Map();
function norm(w){if(memo.has(w))return memo.get(w);const i=w.lastIndexOf("R"),j=w.indexOf("DX",i+1);let result=new Map();if(j<0)result.set(w,1n);else for(const r of ["XD","","R"])for(const [v,c] of norm(w.slice(0,j)+r+w.slice(j+2)))result.set(v,(result.get(v)||0n)+c);memo.set(w,result);return result}
function test(w){let a=mz;const K=(w.slice(w.lastIndexOf("R")+1).match(/D/g)||[]).length;for(const [v,c] of norm(w)){const s=v.slice(v.lastIndexOf("R")+1);assert(v.includes("R")&&/^X*D*$/.test(s)&&(s.match(/D/g)||[]).length<=K,"suffix normal form");termChecks++;a=ma(a,scale(value(v),c))}assert(a.every((x,i)=>x===value(w)[i]),"exact matrix identity");wordChecks++}
function words(w,l){test("R"+w);if(l>0){words(w+"D",l-1);words(w+"X",l-1)}}words("",9);
return {capacityChecks,thresholdChecks,negativeControls:negative,wordChecks,termChecks,scope:"exact Q(t), t^2=1-t, and finite algebraic rewrite controls; not native or independent"}
}
console.log(JSON.stringify(run(),null,2));
