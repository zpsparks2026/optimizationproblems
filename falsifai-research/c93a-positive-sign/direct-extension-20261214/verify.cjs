'use strict';
// Zach Sparks / falsIF.ai; GPT-6.2-assisted author-side source-dependent scalar transfer.
function verify(src,manifest,phase,norm,direct){
const S=10n**80n,C=(a,b)=>{if(a<0n||b<=0n)throw Error("positive arithmetic");return(a+b-1n)/b},u=(a,b=1n)=>C(a*S,b),l=(a,b=1n)=>a*S/b,mul=(a,b)=>C(a*b,S),div=(a,b)=>C(a*S,b),min=(a,b)=>a<b?a:b,rat=s=>{let x=s.split("/").map(BigInt);if(x.length!==2||x[1]<=0n)throw Error("rational");return x},eq=(a,b)=>{const[x,y]=rat(a),[z,w]=rat(b);return x*w===z*y},lt=(a,b)=>{const[x,y]=rat(a),[z,w]=rat(b);return x*w<z*y};
if(BigInt(src.scale)!==S||BigInt(manifest.scale)!==10n**50n||BigInt(phase.scale)!==10n**200n||BigInt(norm.scale)!==S||norm.maxShift!==24000||norm.target!=="928795/1000000"||BigInt(norm.normGap[0])<=0n||norm.endpoint!=="302940844561487529759376")throw Error("pinned norm or source scope");
const rr=u(2752003n,5000000n),rl=l(2752003n,5000000n),tp=u(44n,7n),d=u(199n,200n),K=u(92879506n,100000000n);
const R0=550400624000n,Rmax=550400640000n,K0=u(9287949n,10000000n),eta=BigInt(norm.error[1]),trace=BigInt(norm.trace8[1]);
if(eta<0n||trace<0n||K0<=eta||(K0-eta)**8n<=trace*S**7n)throw Error("trace norm");
const rmax=u(Rmax,10n**12n),lip=2n*(S+mul(u(88n,7n),mul(rmax,rmax))),extension=mul(lip,u(Rmax-R0,10n**12n));
if(K0+extension>=K)throw Error("norm extension");

let bands=[],cursor="2752003/5000000",cells=0;
if(manifest.groups.map(g=>g.name).join(",")!=="low,osc-a,osc-b,direct-a,direct-b,direct-c")throw Error("groups");
for(let g of manifest.groups){if(!eq(cursor,g.lo)||!lt(g.lo,g.hi)||BigInt(g.minLowerScaled)<=BigInt(manifest.scale)/100000n)throw Error("coverage");const [a,b]=rat(g.hi);bands.push({name:g.name,y:u(a,b),v:l(BigInt(g.minLowerScaled),BigInt(manifest.scale))});cursor=g.hi;cells+=g.cells}
if(!eq(cursor,"106/1")||cells!==1353)throw Error("cover");
const T=BigInt(phase.scale),m0=T/100000n,rows=phase.rows.filter(x=>x.pass).sort((a,b)=>Number(a.Y)-Number(b.Y));
if(rows.map(x=>x.Y).join(",")!=="106,107,108,109,110,111,112")throw Error("phase rows");
let record=0n,selected=[];
for(const row of rows){const Y=BigInt(row.Y),gap=BigInt(row.minSquaredEnvelopeSlack),ph=BigInt(row.minPhaseSlack);
if(gap<=2n||ph<=1n||row.envelopeCells<=0||row.phaseCells<=0)throw Error("slack");
let inc=min((gap-2n)/2n,ph-1n);
if(inc*2n>=gap||inc>=ph||inc<=0n||inc>=T)throw Error("transfer");
let v=(m0+inc)*S/T;if(v>record){selected.push({Y,v});record=v}}
if(selected[0].Y!==106n)throw Error("scope");
const dr=direct.band;if(direct.source!=="20619f5bca2f11c91b847f197a8cb15171502e87"||direct.grid!=="27a5b049b3633f4f211d2004e3767b14a7b7c74e"||dr.scale!==String(10n**50n)||dr.Ymin!==106||dr.Ymax!==108||dr.den!==1||dr.start!==0||dr.end!==4||dr.results.length!==4||direct.error.Y!=="108"||dr.qerr!==direct.error.selected.uniformErrorsScaled[0])throw Error("direct scope");
for(let i=0;i<4;i++){const c=dr.results[i];if(c.i!==i||c.lo!==`${212+i}/2`||c.hi!==`${213+i}/2`||!c.coverage.pass||BigInt(c.certifiedLower)!==BigInt(c.coverage.minlow)-BigInt(c.error)||BigInt(c.certifiedLower)<=10n**45n)throw Error("direct cell");bands.push({name:`direct-${c.lo}-${c.hi}`,y:u(BigInt(213+i),2n),v:l(BigInt(c.certifiedLower),10n**50n)})}
selected=selected.filter(x=>x.Y>=108n);if(selected[0].Y!==108n)throw Error("tail scope");
for(let i=0;i<selected.length;i++){let a=selected[i],b=selected[i+1]?.Y??125n;bands.push({name:`${a.Y}-${b}`,y:u(b),v:a.v})}
bands.push({name:"125-1000",y:u(1000n),v:l(1n,2000n)});
const H0=BigInt(src.h0[1]),H1=BigInt(src.h1[1]),H2=BigInt(src.globalH2[1]),old=BigInt(src.oldResidual[1]),tail=BigInt(src.absoluteTail[0]);
function test(n){if(!Number.isSafeInteger(n)||n<0||n>40000)throw Error("outside norm domain");const de=u(BigInt(n),10n**12n),R=rr+de;const B=H0+mul(H1,de)+C(mul(H2,mul(de,de)),2n)+5n*de;const L=mul(de,mul(mul(tp,d),mul(rr,rr))+2n*B);const den=S-div(120n*de,rl);const e=div(old,den)+10n+L;const rhs=div(mul(2n*R,e),S-K);let slacks=bands.map(b=>({name:b.name,slack:b.v-mul(mul(mul(tp,d),b.y),de)-L-rhs}));slacks.push({name:"1000-infinity",slack:tail-L-rhs});slacks.sort((a,b)=>a.slack<b.slack?-1:a.slack>b.slack?1:0);return{n,pass:slacks[0].slack>0n,L:String(L),rho:String(e),rhs:String(rhs),slacks:slacks.map(a=>({name:a.name,slack:String(a.slack)}))}}
let lo=25011,hi=40000;if(!test(lo).pass||test(hi).pass)throw Error("bracket");while(hi-lo>1){let m=(lo+hi)>>1;if(test(m).pass)lo=m;else hi=m}const good=test(lo),bad=test(hi);let ep=(550400600000n+BigInt(lo)-1n)**2n;if(ep<=302940848011398637500100n)throw Error("no gain");return {scale:String(S),selected:selected.map(x=>({Y:String(x.Y),margin:String(x.v)})),good,bad,normExtension:{R0:String(R0),Rmax:String(Rmax),K0:String(K0),K:String(K),lip:String(lip),extension:String(extension),strictGap:String(K-K0-extension)},endpoint:String(ep),denominator:String(10n**24n),gain:String(ep-302940848011398637500100n),scope:"source-dependent author-side exact transfer; direct extension and inherited compact/phase evidence; no new native or independent receipt"};}
const fs=require('node:fs'),crypto=require('node:crypto');
const pins=["71173d91f6bd3537662dfe9a612a74e29f05c083","3f2a39b7ffb6b7bc89854014d9effb77b88d9198","97fe38bcd54c78ef72dfb1994cb7f426da3f6750","d53b7f0a7710da9809fff3201a94a10f35c13d26","e70b2e5d40d4a67e205ddb42785942ae411b4f78"];
if(process.argv.length!==7)throw Error('usage: node verify.cjs SHIFT COMPACT PHASE NORM DIRECT');
const inputs=process.argv.slice(2).map((p,i)=>{const b=fs.readFileSync(p);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==pins[i])throw Error('pin');return JSON.parse(b)});const out=verify(...inputs);if(JSON.stringify(out)!==JSON.stringify(verify(...inputs)))throw Error('repeat');const bad=JSON.parse(JSON.stringify(inputs[4]));bad.band.results[0].hi='214/2';let neg=false;try{verify(...inputs.slice(0,4),bad)}catch(e){neg=String(e).includes('direct cell')}if(!neg)throw Error('gap control');const bad2=JSON.parse(JSON.stringify(inputs[4]));bad2.band.results[0].certifiedLower='1';let neg2=false;try{verify(...inputs.slice(0,4),bad2)}catch(e){neg2=String(e).includes('direct cell')}if(!neg2)throw Error('margin control');out.controls={directGapRejected:neg,directMarginRejected:neg2,repeat:true};console.log(JSON.stringify(out,null,2));
