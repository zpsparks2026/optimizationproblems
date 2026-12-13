/*
93a: independent author-side verification of the inherited tail and contraction, NOT the full 93a theorem.
Zach Sparks (falsIF.ai), GPT-6.2 assistance, 2026-12-13.
Source: kelvinfkr/tao-93a-certificate-20261207 @ b297386770dc3bec3042062442ee39325517ec00 / continued.json
Git blob 20619f5bca2f11c91b847f197a8cb15171502e87; exact UTF-8 SHA256 dddf49a4e1e131b4ac1a3d1bd2c6fec9c4978f280bc5167bf327efa2716333f0 independently checked in code mode.
Run: node verify-tail.cjs /path/to/pinned/continued.json
No original data redistributed. This source reconstructs from original input. This is author-side directed BigInt arithmetic, not native falsIF.ai or external replay.

h=1-v+psi, phi=h 1_{[-r,r]}, W=1-v+hat(phi). Here r=2752003/5000000 and point weight d=199/200.
For y>=1000, |v-d*cos| < 1e-10: every Gaussian factor decays at least exp(-1000), using 2<=a<=2048, 0<=s<=75 and pi>3; total weight<2.2e6 and exp(1000)>2^1000.
Eight integrations by parts bound |hat(phi)| by 2 sum_{k=0}^7 |h^(k)(r)|/(2*pi*y)^(k+1) + ||h^(8)||_1/(2*pi*y)^8.
Use omega=6000 < 2*pi*y. Endpoint Taylor coefficients computed by n*c_n=A*c_{n-1}+2*B*c_{n-2} for exp(A t+B t^2), with complex recurrence for oscillatory Gaussian.
All real elementary intervals use integer directed operations, Machin pi, alternating exp/sin/cos series and integer sqrt.
For each translated Gaussian, entire-line eighth derivative L1 <= (pi*a)^(7/2) sqrt(pi) sqrt(2^8*8!). This follows by Cauchy-Schwarz and the standard Hermite orthogonality integral (from eight integrations by parts). Both translates bounded by 12852*91*(4a)^3. 
For g=exp(-pi*x^2/a), Fourier inversion gives |g^(k)| <= (2 sqrt(pi/a))^k Gamma((k+1)/2)/sqrt(pi) <= 3^k k!, k=0..8; the moment recurrence proves the last bound. Leibniz with cos frequency<=44s/7, amplitude<=2 and interval length<6/5 gives the second L1 component. Polynomial derivative integrated termwise in absolute value on [-3/5,3/5]. Point cosine uses frequency<44*3/35 and interval length<6/5. Each rational contribution rounded upward.
Hence W >= 1/200 - endpoint - remainder - 1e-10 > 0.0014 on the whole tail; no tail-cell sampling and no inherited Arb tail receipt needed. h(r)<4 independently.
For b=r or r+1e-9, ||K_b||_HS^2=2b^2(1+sum_{k>=0}(-1)^k(4*pi*b^2)^(2k)/((2k)!(2k+1)^2)). Integrate the cos^2 identity on [-b,b]^2; alternating remainder valid for t<4. Direct verified norm<.944 at both radii.
Using original coarse |h_r'|<4e9 and |h_R-h_r|<5 delta, shells have |h_R|<9; interior L1 change<6 delta, shells<18 delta; total<24 delta, stronger than previous 40 delta. The existing inherited compact W>=1e-5 and residual moment sum still need independent full verification. This is a sufficient replacement for ONLY the tail and contraction parts of the public transfer argument. No new numerical record claimed. 
Observed exact result follows (not a substituted execution receipt):
{
  "result": {
    "scale": "100000000000000000000000000000000000000000000000000",
    "derivativeIntervals": [
      [
        "301587546223237703829500658762583838080013042248239",
        "301587546223237703829500658762585014847555174031995"
      ],
      [
        "2640664847871363351843767904003183287502238480654146127",
        "2640664847871363351843767904003184042670230853894248510"
      ],
      [
        "-3761318534334070024811000885350421447215984123470440674084",
        "-3761318534334070024811000885350419648347237563150856883592"
      ],
      [
        "3662025794154113461022510864870125263031203380134765191494268",
        "3662025794154113461022510864870142940663729725855055472511012"
      ],
      [
        "-2648634977966881861233388889358060445169179437749287135984907904",
        "-2648634977966881861233388889357822756421725828322643557028485432"
      ],
      [
        "1400197220209819632663251365101720968209273304661256142209074869280",
        "1400197220209819632663251365105041972922881494276785407612924593280"
      ],
      [
        "-481818039484060214562650633779028922374124915379337095568660932606320",
        "-481818039484060214562650633732326885369619229529243988881763718628560"
      ],
      [
        "47748680068100894111508006485652854524869918406968430131726482386153680",
        "47748680068100894111508007143469663108433873544656216877045699739511760"
      ]
    ],
    "pi": [
      "314159265358979323846264338327950288419716939936592",
      "314159265358979323846264338327950288419716939938364"
    ],
    "weightSumScaled": "2117373212484950000000000000000000000",
    "polynomialSumScaled": "242323854065311845205401797848154767",
    "derivativeSumScaled": "481927965037454711496343848510394749",
    "L1Scale": "1000000000000000000000000000000",
    "L1Components": [
      "12922553218475063252843344281600000000000000000000000",
      "1071731215861296656724197130313653667920797020026798327206",
      "749648085886788686565594863695505771136",
      "48871022052546153258133281617179848"
    ],
    "endpointUpperScaled": "288455837222466838149002182840538642220862747039",
    "remainderUpperScaled": "63808878839836911087840728509777026453644762673",
    "tailLowerScaled": "147735273937696250763157088649684331325492490288",
    "normOldSquared": [
      "89113199428546088792569456911845036833119229492270",
      "89113199428546088792569456911845036833119229493540"
    ],
    "normNewSquared": [
      "89113199613007850171853472800688353619545606660790",
      "89113199613007850171853472800688353619545606662062"
    ],
    "shiftCompactLowerScaled": "197600000000000000000000000000000000000000000",
    "shiftTailLowerScaled": "147732873937696250763157088649684331325492490288",
    "endpointApprox": 0.0028845583722246684,
    "remainderApprox": 0.000638088788398369,
    "tailLowerApprox": 0.0014773527393769624,
    "normNewUpperApprox": 0.9439978793038035,
    "controls": {
      "exp0": [
        "100000000000000000000000000000000000000000000000000",
        "100000000000000000000000000000000000000000000000000"
      ],
      "cos0": [
        [
          "0",
          "0"
        ],
        [
          "100000000000000000000000000000000000000000000000000",
          "100000000000000000000000000000000000000000000000000"
        ]
      ],
      "sinPi": [
        "-26066",
        "25250"
      ]
    }
  },
  "negativeControls": [
    [
      "wrong radius",
      "Error: shape"
    ],
    [
      "wrong width",
      "Error: domain"
    ],
    [
      "wrong point weight",
      "Error: shape"
    ],
    [
      "unsupported 0.002 tail margin",
      "Error: tail margin"
    ]
  ]
}
*/
function verifyTail(d,limit=1400000000n){
const S=10n**50n, abs=x=>x<0n?-x:x,fl=(a,b)=>{if(b<=0n)throw Error("denominator");return a>=0n?a/b:-((-a+b-1n)/b)},ce=(a,b)=>-fl(-a,b),min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y),R=(a,b=1n)=>[fl(a*S,b),ce(a*S,b)],Z=R(0n),O=R(1n),rat=t=>{let [a,b="1"]=String(t).split("/");return [BigInt(a),BigInt(b)]},parse=t=>R(...rat(t)),add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>{let x=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[fl(min(x),S),ce(max(x),S)]},scale=(a,n)=>n>=0n?[a[0]*n,a[1]*n]:[a[1]*n,a[0]*n],divi=(a,n)=>[fl(a[0],n),ce(a[1],n)],inv=a=>{if(a[0]<=0n)throw Error("inverse");return[fl(S*S,a[1]),ce(S*S,a[0])]},div=(a,b)=>mul(a,inv(b)),mag=a=>max(a.map(abs)),sq=a=>{let hi=mag(a),lo=a[0]<=0n&&a[1]>=0n?0n:min(a.map(abs));return[fl(lo*lo,S),ce(hi*hi,S)]},pow=(a,n)=>{let b=O;for(let j=0;j<n;j++)b=mul(b,a);return b},fac=n=>{let x=1n;for(let i=1;i<=n;i++)x*=BigInt(i);return x},bin=(n,k)=>{let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x},isqrt=n=>{if(n<0n)throw Error("sqrt");if(n===0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}},sqrt=a=>{if(a[0]<0n)throw Error("sqrt interval");let lo=isqrt(a[0]*S),hi=isqrt(a[1]*S);return[lo,hi+(hi*hi===a[1]*S?0n:1n)]},clip=a=>[max([a[0],-S]),min([a[1],S])];
function atanInv(m){let a=Z;for(let k=0;k<90;k++){let t=R(1n,BigInt(2*k+1)*m**BigInt(2*k+1));a=add(a,k%2?neg(t):t)}let t=R(1n,181n*m**181n);return[a[0],a[1]+t[1]]}
const pi=sub(scale(atanInv(5n),16n),scale(atanInv(239n),4n));if(pi[0]<=3n*S||pi[1]*7n>=22n*S)throw Error("pi");
function expPoint(x){if(x<0n)throw Error("negative exp argument");if(x>=128n*S)return[0n,ce(S,2n**128n)];let t=divi([x,x],128n),a=O,p=O;for(let k=1;k<=64;k++){p=divi(mul(p,t),BigInt(k));a=add(a,k%2?neg(p):p)}let err=divi(mul(p,t),65n)[1];a=[max([0n,a[0]-err]),min([S,a[1]])];for(let j=0;j<7;j++)a=sq(a);return a}
function exneg(a){if(a[0]<0n)throw Error("exp domain");return[expPoint(a[1])[0],expPoint(a[0])[1]]}
function sincos(a){let t=divi(a,512n),t2=sq(t);if(mag(t)>S)throw Error("trig domain");let s=t,c=O,ps=t,pc=O;for(let k=1;k<=32;k++){ps=divi(mul(ps,t2),BigInt((2*k)*(2*k+1)));pc=divi(mul(pc,t2),BigInt((2*k-1)*(2*k)));s=add(s,k%2?neg(ps):ps);c=add(c,k%2?neg(pc):pc)}let es=mag(divi(mul(ps,t2),66n*67n)),ec=mag(divi(mul(pc,t2),65n*66n));s=[s[0]-es,s[1]+es];c=[c[0]-ec,c[1]+ec];for(let j=0;j<9;j++){let ns=scale(mul(s,c),2n),nc=sub(sq(c),sq(s));s=clip(ns);c=clip(nc)}return[s,c]}
function gauss(w,a){let p=mul(pi,a),A=scale(mul(p,w),-2n),B=scale(p,-2n),v=[exneg(mul(p,sq(w)))];for(let k=1;k<=7;k++)v.push(divi(add(mul(A,v[k-1]),k>1?mul(B,v[k-2]):Z),BigInt(k)));return v}
function oscillatory(r,p,f){let [s,c]=sincos(mul(r,f)),e=exneg(mul(p,sq(r))),Ar=scale(mul(p,r),-2n),B=scale(p,-2n),vr=[mul(e,c)],vi=[mul(e,s)];for(let k=1;k<=7;k++){let re=add(sub(mul(Ar,vr[k-1]),mul(f,vi[k-1])),k>1?mul(B,vr[k-2]):Z),im=add(add(mul(Ar,vi[k-1]),mul(f,vr[k-1])),k>1?mul(B,vi[k-2]):Z);vr.push(divi(re,BigInt(k)));vi.push(divi(im,BigInt(k)))}return vr}
const r=parse(d.r),h=Array.from({length:8},(_,k)=>k===0?O:Z);if(d.gauss.length!==1130||d.psi.length!==21||d.pm.length!==1||d.r!=="2752003/5000000"||String(d.pm[0][0])!==d.r||d.pm[0][1]!=="199/200")throw Error("shape");
const sc=10n**30n;let gaussL1=0n,fourierL1=0n,polyL1=0n,weightSum=0n,polSum=0n,polDer=0n;
for(const row of d.gauss){const [a,s,c]=row.slice(0,3).map(parse),[an,ad]=rat(row[0]),[sn,sd]=rat(row[1]),[cn,cd]=rat(row[2]);if(a[0]<2n*S||a[1]>2048n*S||s[0]<0n||s[1]>75n*S||row.length>3&&row[3]!==0)throw Error("domain");let gp=gauss(sub(r,s),a),gm=gauss(add(r,s),a),v=oscillatory(r,div(pi,a),scale(mul(pi,s),2n)),amp=scale(inv(sqrt(a)),2n);for(let k=0;k<8;k++)h[k]=sub(h[k],mul(c,sub(add(gp[k],gm[k]),mul(amp,v[k]))));weightSum+=ce(sc*abs(cn),cd);
gaussL1+=ce(sc*abs(cn)*12852n*91n*(4n*an)**3n,cd*ad**3n);
for(let k=0;k<=8;k++)fourierL1+=ce(sc*abs(cn)*12n*bin(8,k)*3n**BigInt(k)*fac(k)*(44n*sn)**BigInt(8-k),5n*cd*(7n*sd)**BigInt(8-k));
}
let mass=oscillatory(r,Z,scale(mul(pi,r),2n)),weight=parse(d.pm[0][1]);for(let k=0;k<8;k++){h[k]=sub(h[k],mul(weight,mass[k]));for(let j=0;j<d.psi.length;j++)if(2*j>=k)h[k]=add(h[k],scale(mul(parse(d.psi[j]),pow(r,2*j-k)),bin(2*j,k)))}
for(let k=0;k<d.psi.length;k++){let [p,q]=rat(d.psi[k]);let n=2*k;polSum+=ce(sc*abs(p)*3n**BigInt(n),q*5n**BigInt(n));if(n)polDer+=ce(sc*abs(p)*BigInt(n)*3n**BigInt(n-1),q*5n**BigInt(n-1));if(n>=8){let fall=1n;for(let j=0;j<8;j++)fall*=BigInt(n-j);polyL1+=ce(sc*abs(p)*fall*2n*3n**BigInt(n-7),q*BigInt(n-7)*5n**BigInt(n-7))}}
if(weightSum>=2200000n*sc||polSum>=250000n*sc||polDer>=500000n*sc||3213n**2n<=256n*fac(8)||91n**2n<=8192n||3n*1000n**2n<=1000n*2048n||4n*2200000n*10n**10n>=2n**1000n)throw Error("analytic premises");
const cosL1=ce(sc*2n*3n*199n*(44n*3n)**8n,5n*200n*(7n*5n)**8n),total=gaussL1+fourierL1+polyL1+cosL1;
let deriv=h.map((x,k)=>scale(x,fac(k))),omega=6000n,endpoint=deriv.reduce((z,x,k)=>z+ce(2n*mag(x),omega**BigInt(k+1)),0n),rem=ce(total*S,sc*omega**8n),gaussianLoss=ce(S,10n**10n),margin=R(1n,200n)[0]-endpoint-rem-gaussianLoss;
if(mag(deriv[0])>=4n*S||endpoint>=R(29n,10000n)[0]||rem>=R(64n,100000n)[0]||margin<=R(limit,10n**12n)[1])throw Error("tail margin");
function norm2(b){let t=scale(mul(pi,sq(b)),4n);if(t[1]>=4n*S)throw Error("Si ratio");let u=Z;for(let k=0;k<32;k++){let v=divi(pow(t,2*k),fac(2*k)*BigInt(2*k+1)**2n);u=add(u,k%2?neg(v):v)}let next=divi(pow(t,64),fac(64)*65n**2n);u=[u[0],u[1]+next[1]];return scale(mul(sq(b),add(O,u)),2n)}
const newR=add(r,R(1n,1000000000n)),normOld=norm2(r),normNew=norm2(newR);if(normOld[1]>=R(944n**2n,1000n**2n)[0]||normNew[1]>=R(944n**2n,1000n**2n)[0])throw Error("contraction");
const delta=R(1n,1000000000n),compact=sub(R(1n,100000n),scale(delta,8024n)),tailNew=sub([margin,margin],scale(delta,24n));if(compact[0]<=R(3n,2000000n)[1]||tailNew[0]<=R(3n,2000000n)[1]||mag(add(add(R(4n),scale(delta,4000000000n)),scale(delta,5n)))>=9n*S)throw Error("shift");
return {scale:S.toString(),derivativeIntervals:deriv.map(x=>x.map(String)),pi:pi.map(String),weightSumScaled:String(weightSum),polynomialSumScaled:String(polSum),derivativeSumScaled:String(polDer),L1Scale:String(sc),L1Components:[gaussL1,fourierL1,polyL1,cosL1].map(String),endpointUpperScaled:String(endpoint),remainderUpperScaled:String(rem),tailLowerScaled:String(margin),normOldSquared:normOld.map(String),normNewSquared:normNew.map(String),shiftCompactLowerScaled:String(compact[0]),shiftTailLowerScaled:String(tailNew[0]),endpointApprox:Number(endpoint)/Number(S),remainderApprox:Number(rem)/Number(S),tailLowerApprox:Number(margin)/Number(S),normNewUpperApprox:Math.sqrt(Number(normNew[1])/Number(S)),controls:{exp0:exneg(Z).map(String),cos0:sincos(Z).map(x=>x.map(String)),sinPi:sincos(pi)[0].map(String)}};
}
const fs=require('fs'),crypto=require('crypto');const raw=fs.readFileSync(process.argv[2]);if(crypto.createHash('sha256').update(raw).digest('hex')!=='dddf49a4e1e131b4ac1a3d1bd2c6fec9c4978f280bc5167bf327efa2716333f0')throw Error('source digest');const data=JSON.parse(raw);const result=verifyTail(data);let controls=[];for(const [name,mutate] of [['wrong radius',x=>x.r='1/2'],['wrong width',x=>x.gauss[0][0]='1'],['wrong point weight',x=>x.pm[0][1]='1']]){let x=JSON.parse(raw);mutate(x);try{verifyTail(x);throw Error('control accepted')}catch(e){if(String(e).includes('control accepted'))throw e;controls.push([name,String(e)])}}try{verifyTail(data,2000000000n);throw Error('control accepted')}catch(e){if(String(e).includes('control accepted'))throw e;controls.push(['unsupported 0.002 tail margin',String(e)])}console.log(JSON.stringify({result,negativeControls:controls},null,2));
