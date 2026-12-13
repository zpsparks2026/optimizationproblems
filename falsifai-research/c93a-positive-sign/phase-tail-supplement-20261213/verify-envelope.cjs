// Author-side audit; pin inputs by Git blob, not a native receipt.
function audit(d,v){
const S=BigInt(v.scale),abs=x=>x<0n?-x:x,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y),R=(a,b=1n)=>[fl(a*S,b),ce(a*S,b)],Z=R(0n),O=R(1n),rat=t=>{let[a,b="1"]=String(t).split("/");return[BigInt(a),BigInt(b)]},parse=t=>R(...rat(t)),add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[1],a[1]-b[0]],mul=(a,b)=>{let x=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[fl(min(x),S),ce(max(x),S)]},scale=(a,k)=>k>=0n?[a[0]*k,a[1]*k]:[a[1]*k,a[0]*k],divi=(a,k)=>[fl(a[0],k),ce(a[1],k)],sq=a=>{let hi=max(a.map(abs)),lo=a[0]<=0n&&a[1]>=0n?0n:min(a.map(abs));return[fl(lo*lo,S),ce(hi*hi,S)]},pow=(a,k)=>{let b=O;while(k){if(k%2)b=mul(b,a);k=Math.floor(k/2);if(k)a=sq(a)}return b},isqrt=z=>{if(z<2n)return z;let x=1n<<BigInt(Math.ceil(z.toString(2).length/2));for(;;){let y=(x+z/x)/2n;if(y>=x)return x;x=y}};
if(S!==10n**200n||v.omega!=="785"||v.order!==48||v.endpointNormalized.length!==48||d.gauss.length!==1130||d.r!=="2752003/5000000"||d.pm[0][1]!=="199/200")throw Error("shape");
let h=v.endpointNormalized.map(a=>a.map(BigInt)),rem=BigInt(v.remainderUpperScaled),dpoint=R(199n,200n),A=[],B=[],groups=new Map(),weightSum=0n;
for(let [a,s,c,k] of d.gauss){let [an,ad]=rat(a),[sn,sd]=rat(s),[cn,cd]=rat(c);if(an<2n*ad||an>2048n*ad||sn<0n||sn>75n*sd||k!==0)throw Error("domain");let w=ce(abs(cn)*S,cd);weightSum+=w;groups.set(a,(groups.get(a)??0n)+w)}
for(let j=0;j<24;j++){let sg=j%2?-2n:2n;A.push(divi(scale(h[2*j+1],sg),785n));B.push(divi(scale(h[2*j],sg),785n))}
function expnegUpper(x){if(x<0n)throw Error("domain");if(x>=200n*S)return ce(S,2n**200n);let term=S,total=S;for(let k=1n;k<=160n;k++){term=fl(term*x,S*k);total+=term}return ce(S*S,total)}
function gaussian(Y){if(Y<90n)throw Error("Y");let loss=ce(2n*weightSum,2n**200n); // translated centers: (Y-75)^2*2*3.14 >= 1413 > 200.
for(let [a,w] of groups){let [an,ad]=rat(a),x=fl(157n*Y*Y*ad*S,50n*an),root=isqrt(fl(an*S*S,ad)),amp=ce(2n*S*S,root),e=expnegUpper(x);loss+=ce(ce(w*amp,S)*e,S)}return loss}
function hor(a,z){let x=Z;for(let j=a.length-1;j>=0;j--)x=add(mul(x,z),a[j]);return x}
function cover(Y,target){let umax=R(125n,Y)[1],G=gaussian(Y),remY=ce(rem*pow([umax,umax],48)[1],S),th=sub(sub(sub(O,[G,G]),[remY,remY]),target);if(th[0]<=0n)return{Y:String(Y),pass:false,reason:"global envelope budget negative",G:String(G),rem:String(remY)};
let q=[[0n,umax,0]],accepted=0,maxDepth=0,minSlack=null;
while(q.length){let [a,b,dep]=q.pop(),u=[a,b],z=sq(u),norm=add(sq(sub(mul(z,hor(A,z)),dpoint)),sq(mul(u,hor(B,z)))),slack=sq(th)[0]-norm[1];
if(slack>0n){accepted++;maxDepth=Math.max(maxDepth,dep);minSlack=minSlack===null?slack:min([minSlack,slack]);continue}
if(norm[0]>=sq(th)[1]||dep>=20){return{Y:String(Y),pass:false,reason:norm[0]>=sq(th)[1]?"envelope lower exceeds target budget":"depth limit",cell:[String(a),String(b)],depth:dep,accepted,G:String(G),rem:String(remY)}}
let mid=(a+b)/2n;q.push([a,mid,dep+1],[mid,b,dep+1]);}
return{Y:String(Y),pass:true,accepted,maxDepth,minSlack:String(minSlack),G:String(G),rem:String(remY),uMax:String(umax)}}
let rows=[];for(let Y of [125n,120n,115n,112n,110n,109n,108n,107n,106n,105n,104n,103n,102n,101n,100n,99n,98n,97n,96n,95n]){let r=cover(Y,R(1n,2000n));rows.push({...r,target:"1/2000"});if(!r.pass){let s=cover(Y,R(1n,100000n));rows.push({...s,target:"1/100000"});if(!s.pass&&Y<105n)break}}
let neg=cover(125n,R(6n,1000n));if(neg.pass)throw Error("negative control");
return{scale:String(S),groups:groups.size,weightSum:String(weightSum),rows,negative:neg,scope:"conditional on pinned prior endpoint and derivative remainder intervals; exact directed integer recombination; no native or external replay"};
}
const fs=require('fs'),crypto=require('crypto'); function read(p,sha){let b=fs.readFileSync(p);let h=crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');if(h!==sha)throw Error('source pin '+p);return JSON.parse(b)};console.log(JSON.stringify(audit(read(process.argv[2],'20619f5bca2f11c91b847f197a8cb15171502e87'),read(process.argv[3],'2e8f70a0dd427c09859bd5b3b106ecab5567319e')),null,2));
