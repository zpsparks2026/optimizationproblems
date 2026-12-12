function verify(){
const A=(x,y)=>x.map((z,i)=>z+y[i]), neg=x=>x.map(z=>-z), scale=(x,s)=>x.map(z=>z*s);
const mul=(x,y)=>{let z=[0n,0n,0n,0n];for(let i=0;i<4;i++)for(let j=0;j<4;j++)z[(i+j)%4]+=(i+j<4?1n:-1n)*x[i]*y[j];return z};
const zero=[0n,0n,0n,0n], one=[1n,0n,0n,0n], root=[0n,1n,0n,-1n], T2=[0n,2n,0n,0n], I=[one,zero,zero,one];
const gates=[[root,root,root,neg(root)],[scale(one,2n),zero,zero,T2]];
const mm=(g,m)=>[A(mul(g[0],m[0]),mul(g[1],m[2])),A(mul(g[0],m[1]),mul(g[1],m[3])),A(mul(g[2],m[0]),mul(g[3],m[2])),A(mul(g[2],m[1]),mul(g[3],m[3]))];
const abs=x=>x<0n?-x:x, sq=x=>x*x, fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b);
const isqrt=n=>{let l=0n,h=1n;while(h*h<=n)h*=2n;while(h-l>1n){let m=(l+h)/2n;if(m*m<=n)l=m;else h=m}return l};
const Q=1n<<64n, R=isqrt(Q*Q/2n);if(!(2n*R*R<=Q*Q&&2n*(R+1n)*(R+1n)>Q*Q))throw Error("sqrt bracket");
function coords(m){let nums=[],errs=[];for(const [a,b,c,d] of m){nums.push(a*Q+(b-d)*R,c*Q+(b+d)*R);errs.push(abs(b-d),abs(b+d))}return {nums,errs}}
function key(m,l,g){let {nums,errs}=coords(m),D=Q*(1n<<BigInt(l));if(errs.some(x=>4n*g*x>D))throw Error("approx tolerance");return nums.map(x=>fl(g*x,D).toString()).join(",")}
function bound(a,b,l,g,k){const p=coords(a),q=coords(b),D=Q*(1n<<BigInt(l));const N=p.nums.reduce((s,x,i)=>s+sq(abs(x-q.nums[i])+p.errs[i]+q.errs[i]),0n);return N*g*g<=BigInt(k*k)*D*D}
function eq(a,b,l){return a.every((x,i)=>x.every((v,j)=>v===b[i][j]*(1n<<BigInt(l))))}
if(!eq(mm(gates[0],mm(gates[0],I)),I,2))throw Error("H^2");let t=I;for(let i=0;i<8;i++)t=mm(gates[1],t);if(!eq(t,I,8))throw Error("T^8");
let collisions=0,nonidentical=0,reach=0,peak=0;
for(const g of [2n,4n,8n,64n]){let reps=[I],pairs=[[I,I]];for(let l=1;l<=10;l++){let map=new Map;for(const r of reps)for(const gate of gates){let m=mm(gate,r),k=key(m,l,g);if(map.has(k)){collisions++;let p=map.get(k);if(JSON.stringify(p,(_,v)=>typeof v==="bigint"?v.toString():v)!==JSON.stringify(m,(_,v)=>typeof v==="bigint"?v.toString():v))nonidentical++;if(!bound(m,p,l,g,5))throw Error("collision")}else map.set(k,m)}
const next=[];for(const [w,r] of pairs)for(const gate of gates){let W=mm(gate,w),R0=mm(gate,r),rep=map.get(key(R0,l,g));if(!rep||!bound(W,rep,l,g,5*l))throw Error("reachability");next.push([W,rep]);reach++}pairs=next;reps=[...map.values()];peak=Math.max(peak,reps.length)}}
// Negative controls: identity vs -identity has F^2=8; at width 1/64 cannot collide or pass 5h.
const minus=I.map(neg);if(key(I,0,64n)===key(minus,0,64n)||bound(I,minus,0,64n,5))throw Error("negative collision");
const deltaDen=100000000n;let budget=0;for(let L=1n;L<=1048576n;L*=2n){const hDen=64n*L*deltaDen;if(5n*L*deltaDen*12n>=hDen)throw Error("budget");budget++}
return {collisionChecks:collisions,nonidenticalCollisions:nonidentical,wordReachabilityChecks:reach,peakRepresentatives:peak,exactGateIdentities:2,budgetChecks:budget,negativeControls:1,scope:"exact small H/T word diagnostic; universal proof in PROOF.md; no native or kernel execution"}
}
console.log(JSON.stringify(verify(),null,2));
