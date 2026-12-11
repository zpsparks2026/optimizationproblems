// Local exact rational replay of the transfer arithmetic; not native verification.
// Usage: node transfer.cjs /path/to/pinned/continued.json
const fs=require('fs'), crypto=require('crypto'), assert=require('assert/strict');
const raw=fs.readFileSync(process.argv[2]); assert.equal(crypto.createHash('sha256').update(raw).digest('hex'),'dddf49a4e1e131b4ac1a3d1bd2c6fec9c4978f280bc5167bf327efa2716333f0');
const d=JSON.parse(raw);
function f(t){let [a,b='1']=String(t).split('/');return [BigInt(a),BigInt(b)]}
function mul(a,b){return[a[0]*b[0],a[1]*b[1]]}
function add(a,b){return[a[0]*b[1]+b[0]*a[1],a[1]*b[1]]}
function sub(a,b){return add(a,[-b[0],b[1]])}
function div(a,b){return[a[0]*b[1],a[1]*b[0]]}
function lt(a,b){return a[0]*b[1]<b[0]*a[1]}
function eq(a,b){return a[0]*b[1]===b[0]*a[1]}
function abs(a){return[a[0]<0n?-a[0]:a[0],a[1]]}
function ceil(a){return(a[0]+a[1]-1n)/a[1]}
const scale=1000000n;let sum=0n,pol=0n,der=0n;
assert.equal(d.gauss.length,1130);assert.equal(d.psi.length,21);
for(let row of d.gauss){let [a,s,c]=row.slice(0,3).map(f);assert(!lt(a,f(2))&&!lt(f(2048),a)&&!lt(s,f(0))&&!lt(f(75),s));assert(row.length===3||Number(row[3])===0);sum+=ceil(mul(abs(c),[scale,1n]))}
for(let k=0;k<d.psi.length;k++){let a=abs(f(d.psi[k]));pol+=ceil(mul(a,[scale*3n**BigInt(2*k),5n**BigInt(2*k)]));if(k)der+=ceil(mul(a,[scale*BigInt(2*k)*3n**BigInt(2*k-1),5n**BigInt(2*k-1)]))}
assert(sum<2200000n*scale&&pol<250000n*scale&&der<500000n*scale);
assert.equal(d.pm.length,1);assert(eq(f(d.pm[0][0]),f(d.r))&&eq(f(d.pm[0][1]),f('199/200')));
const r=f(d.r),delta=f('1/1000000000'),R=add(r,delta),s=add(r,f('9/10000000000'));
assert(eq(r,f('2752003/5000000'))&&lt(r,s)&&lt(s,R)&&lt(R,f('3/5')));
assert(lt(f(1+4*2200000+1+250000),f(10000000)));
assert(lt(f(1600*2200000+500000+5),f(4000000000)));
assert(lt(mul(f(4*1000),f('27/10000')),f(11)));
assert(lt(add(add(f(11),mul(f(4000000000),delta)),mul(f(5),delta)),f(16)));
assert(lt(add(mul(f('6/5'),f(5)),f(32)),f(40)));
const oldRho=f('3126/1000000000000'); // <3.126e-9; inherited published moment-sum bound
const scaleFactor=div(f(1),sub(f(1),mul(f(120),div(delta,r))));
assert(lt(scaleFactor,f('1000001/1000000')));
let fact=1n;for(let i=1n;i<=122n;i++)fact*=i;
const tail=[24000000n*3n**122n,fact];assert(lt(tail,[1n,10n**100n]));
const rhoNew=add(add(mul(oldRho,scaleFactor),tail),mul(f(40),delta));
const e=f('5/100000000'),m=f('3/2000000');
assert(lt(rhoNew,e));
assert(lt(add(mul(f('944/1000'),f('944/1000')),mul(f(4),sub(mul(R,R),mul(r,r)))),mul(f('945/1000'),f('945/1000'))));
const compact=sub(f('1/100000'),mul(f(8040),delta));
const infinity=sub(f('23/10000'),mul(f(40),delta));
const rhs=div(mul(mul(f(2),R),e),f('55/1000'));
assert(lt(m,compact)&&lt(m,infinity)&&lt(rhs,m));
assert(lt(mul(r,r),mul(s,s)));
assert(eq(mul(s,s),f('30294082147108108081/100000000000000000000')));
assert(!lt(m,sub(f('1/100000'),mul(f(8040),f('2/1000000000'))))); // fails larger shift
assert(!lt(rhs,f('1/10000000'))); // too small a margin
assert(!lt(mul(r,r),mul(r,r))); // equality is not improvement
console.log(JSON.stringify({sumScaled:String(sum),polScaled:String(pol),derScaled:String(der),strictEndpoint:'30294082147108108081/100000000000000000000',excludedRadius:'0.550400601',negativeControls:3,scope:'conditional transfer; inherited source interval facts not replayed; local only'}));
