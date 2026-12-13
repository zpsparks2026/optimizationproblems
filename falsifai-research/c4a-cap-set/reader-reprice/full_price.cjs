function fullPrice(base,delta,transfer,matching,sizes){
const D=1n<<176n,M=1n<<80n,p2=n=>1n<<BigInt(n),max=(a,b)=>a>b?a:b,assert=(x,s)=>{if(!x)throw Error(s)};
const memo=new Map;function gu(a,e){if(a>e)[a,e]=[e,a];if(!a)return[D,D];let k=a+","+e;if(memo.has(k))return memo.get(k);let [l,u]=gu(a-1,e),[x,y]=gu(a,e-1),z=[l+(x>>BigInt(a)),u+((y+p2(a)-1n)>>BigInt(a))];memo.set(k,z);return z}
function choose(n,k){let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z}
const modes=["same","upper","lower"],specs=new Map,polys=new Map,parsed={};let maxBase=0,maxH=0;
function register(keys){if(!keys.length)return "";let key=keys.map(x=>x.join(",")).sort().join(";");if(specs.has(key))return key;specs.set(key,keys);if(keys.length===2)for(let k of keys)register([k]);let H=Math.max(...keys.map(x=>x[1]));maxH=Math.max(maxH,H);let out=(1<<H)-keys.reduce((s,[j,l])=>s+(1<<(H-j)),0),coeff=new Map([[out,1n]]);
for(let [j,l] of keys){let m=1<<(l-j-1),step=1<<(H-l),next=new Map;for(let v=0;v<=m;v++){let f=choose(m,v)*p2(v);if((m-v)%2)f=-f;for(let [a,c] of coeff){let z=a+v*step;next.set(z,(next.get(z)||0n)+c*f)}}coeff=new Map([...next].filter(([a,c])=>c!==0n))}
for(let a of coeff.keys())maxBase=Math.max(maxBase,a);polys.set(key,{H,coeff:[...coeff]});return key}
for(let mode of modes){let old=new Map(base[mode].map(([k,v])=>[k,BigInt(v)])),dif=new Map(delta.modes[mode].bins.map(([k,v])=>[k,BigInt(v)]));for(let [k,v] of dif)assert((old.get(k)||0n)+v>=0n,"negative updated bin");
parsed[mode]=[...new Set([...old.keys(),...dif.keys()])].map(key=>{let legs=[[],[]];if(key)for(let x of key.split(";")){let [leg,j,l]=x.split(",").map(Number);legs[leg].push([j,l])}return{key0:register(legs[0]),key1:register(legs[1]),old:old.get(key)||0n,diff:dif.get(key)||0n}})}
let q=new Map([...specs.keys()].map(k=>[k,[]]));let powers=Array.from({length:maxBase+1},(_,i)=>BigInt(i)**16n);let maxN=Math.max(...sizes)-16;
for(let n=16;n<=maxN;n++){let R=Array(maxH+1).fill(1n);for(let H=1;H<=maxH;H++)R[H]=R[H-1]*(p2(n)-p2(H-1));let all=Array.from({length:maxH+1},(_,H)=>p2(H*n));for(let [key,{H,coeff}] of polys){let good=0n;for(let [a,c] of coeff)good+=c*powers[a];let x=max(0n,(good-all[H]+R[H])*D/R[H]);assert(x<=D,"avoidance >1");q.get(key)[n]=x}
for(let [key,keys] of specs)if(keys.length===2){let s=q.get(keys[0].join(","))[n]+q.get(keys[1].join(","))[n]-D;q.get(key)[n]=max(q.get(key)[n],s)}
for(let a=0;a<powers.length;a++)powers[a]*=BigInt(a)}
function mass(mode,n0,n1){let old=0n,df=0n;for(let x of parsed[mode]){let w=(x.key0?q.get(x.key0)[n0]:D)*(x.key1?q.get(x.key1)[n1]:D)/D;old+=x.old*w;df+=x.diff*w}return[old,old+df]}
let short=Array(15).fill(0n),spill=Array(8).fill(0n);for(let line of matching.trim().split("\n").slice(1)){let [r,w,h,t]=line.split("\t");if(+r!==7||+w!==15)continue;let mask=parseInt(h,16),H=Array.from({length:15},(_,i)=>i+1).filter(i=>mask&(1<<(i-1))),i=H.length,v=+t-H.filter(x=>x<+t).length,ds=H.reduce((a,x,j)=>a+x-j-1,0)+v+(7-i)*(15-i);let weight=D>>BigInt(ds);spill[7-i]+=weight;if(i===7)for(let j=Math.max(+t,...H);j<15;j++)short[j]+=weight}
const wd=new Map(transfer.W_delta.map(x=>[x.m,BigInt(x.delta)])),wm=new Map;function W(m){if(wm.has(m))return wm.get(m);let old=m<15?short[m]:spill.reduce((s,v,j)=>m>=15+j?s+v*gu(j,m-15-j)[0]/D:s,0n),z=[old,old+wd.get(Math.min(m,15))];wm.set(m,z);return z}
const etaNum=3254911033690990776061278018232125n,etaDen=10384593717069655257060992658440192n;
function vertex(b,s){if(s<7){let f=p2(s+1)-1n,all=p2(b),z=D*(etaNum*all-etaDen*f)/(etaDen*(all-f));return[z,z]}let c=s-7,d=b-s,tot=[0n,0n];for(let j=0;j<=(c?Math.min(d,21):0);j++){let pre=c?gu(c-1,j)[0]:D;let ww=W(7+d-j);for(let i=0;i<2;i++)tot[i]+=(pre*ww[i]/D)>>BigInt(9*j)}return tot.map(v=>D*v*p2(d)/(gu(s,d)[1]*(p2(d)-1n)))}
function edge(b,k){let g=gu(k,b-k)[1],w=choose(b,k);if(Math.min(k,b-k)<9)return Array.from({length:4},()=>[0n,0n]);if(Math.min(k,b-k)<16)return Array.from({length:4},()=>[w*(D*D/g),w*(D*D/g)]);return[["same",k,b-k],["upper",k,b-k],["lower",b-k,k],["same",b-k,k]].map(([m,a,b])=>mass(m,a,b).map(z=>w*(D*z/(M*g))))}
function lex(a,b){return a.B>b.B||a.B===b.B&&a.eta>b.eta}
let outputs=[];for(let b of sizes){let verts=Array.from({length:b},(_,h)=>[vertex(b,h),vertex(b,b-1-h)].map(z=>z.map(x=>x*choose(b-1,h))));let edges=Array.from({length:b+1},(_,k)=>edge(b,k));
function score(path,which){let B=0n,eta=0n;for(let h=0;h<b;h++){eta+=verts[h][path[h]][which];if(h>=3)B+=edges[h-1][2*path[h-3]+path[h]][which]}return{B,eta}}
function solve(which){let path=Array(b);for(let start=0;start<3;start++){let st=null;for(let h=start;h<b;h+=3){let v=verts[h];if(!st){st=[0,1].map(e=>({B:0n,eta:v[e][which],path:[e]}));continue}let ed=edges[h-1];st=[0,1].map(e=>{let cand=st.map((x,i)=>({B:x.B+ed[2*i+e][which],eta:x.eta+v[e][which],path:[...x.path,e]}));return lex(cand[0],cand[1])?cand[0]:cand[1]})}let z=lex(st[0],st[1])?st[0]:st[1];for(let i=0;i<z.path.length;i++)path[start+3*i]=z.path[i]}return{path,...score(path,which)}}
let old=solve(0),newer=solve(1),fixed=score(old.path,1),denB=D*p2(b),denE=D*p2(b-1);let oldFloors=[old.eta*10n**12n/denE,old.B*10n**12n/denB].map(String);
let expected={144:"328092514121",182:"328035264355",183:"328032524173",252:"327984670844",641:"327904358794"};assert(oldFloors[0]==="313436531305"&&oldFloors[1]===expected[b],"baseline floor mismatch "+oldFloors);
function vals(x){return{etaNumerator:String(x.eta),BNumerator:String(x.B),etaFloor18:String(x.eta*10n**18n/denE),BFloor18:String(x.B*10n**18n/denB)}}
outputs.push({b,oldFloors,old:vals(old),new:vals(newer),fixedOldPath:vals(fixed),oldPath:old.path.join(""),newPath:newer.path.join(""),changedOrientations:old.path.filter((x,i)=>x!==newer.path[i]).length,deltaFixed:[Number(fixed.eta-old.eta)/Number(denE),Number(fixed.B-old.B)/Number(denB)],deltaOptimized:[Number(newer.eta-old.eta)/Number(denE),Number(newer.B-old.B)/Number(denB)],denE:String(denE),denB:String(denB)})}
return{specs:specs.size,maxBase,maxH,maxN,outputs,scope:"exact C.3-C.5 lower certificate; baseline original source; modified rank-seven patch and reader assignments; short-rank floors unchanged"}
} 
module.exports=fullPrice;
