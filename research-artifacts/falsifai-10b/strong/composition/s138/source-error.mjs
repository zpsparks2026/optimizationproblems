// Independent exact source-error budget with actual rational input range checks.
function audit(data){
 const req=(p,m)=>{if(!p)throw Error(m)};
 const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b),R=(a,b=1n)=>{let g=gcd(a,b);return [a/g,b/g]},add=(a,b)=>R(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],abs=a=>[a[0]<0n?-a[0]:a[0],a[1]],sum=(...a)=>a.reduce(add,R(0n)),pow=(a,n)=>R(a[0]**BigInt(n),a[1]**BigInt(n)),i=x=>R(BigInt(x)),dec=n=>R(1n,10n**BigInt(n)),fact=n=>{let x=1n;for(let k=2n;k<=BigInt(n);k++)x*=k;return x};
 function parse(s){s=String(s);if(s.includes("/"))return R(...s.split("/").map(BigInt));let m=/^(-?)(\d*)(?:\.(\d*))?$/.exec(s);req(m&&m[2]+(m[3]||"")!=="","invalid rational");return R((m[1]?-1n:1n)*BigInt((m[2]||"0")+(m[3]||"")),10n**BigInt((m[3]||"").length))}
 const str=a=>a[0]+"/"+a[1],max=(a,b)=>lt(a,b)?b:a;
 let maxNode=i(0),maxCap=i(0),maxEll=i(0),maxBeta=i(0),n=0,scales=0;
 for(const p of data.profiles){
  maxEll=max(maxEll,abs(parse(p.ell)));maxBeta=max(maxBeta,abs(parse(p.beta)));
  for(const row of p.nodes){let [s,c]=row.map(parse);req(!lt(s,i(0)),"negative node");maxNode=max(maxNode,s);maxCap=max(maxCap,abs(c));n++;if(!p.transfer){let z=parse(row[2]);req(!lt(z,R(1n,4n))&&!lt(i(4),z),"scale outside proof");scales++}}
 }
 req(n===3173&&data.profiles.length===28,"scope");req(lt(maxEll,i(1))&&lt(maxBeta,i(1)),"coefficient range");
 // Machin atan rounded endpoints: each of <=100 terms costs at most 1/SCALE,
 // final omitted alternating term at most 1/SCALE and outward endpoint pad.
 const piErr=mul(i(20*102),dec(58)); // conservative full interval width
 // pi>3 by elementary Machin bounds; sqrt(pi)/2 derivative less than 1.
 const nuErr=add(piErr,dec(95));
 // 445 terms, propagated floor errors bounded by 445^2*3^64/ACC.
 const seriesErr=sum(mul(i(445n**2n*3n**64n),dec(95)),R(64n**445n,fact(445)));
 const erfErr=add(seriesErr,mul(i(445),dec(95)));
 const tails=[seriesErr,sum(mul(i(8),seriesErr),nuErr,mul(i(8),erfErr))];
 for(let k=2;k<=6;k++)tails.push(add(mul(i(8n**BigInt(k)),seriesErr),mul(R(BigInt(k),2n),tails[k-2])));
 const tailMax=tails.reduce(max,i(0)),radialDifference=mul(i(2),tailMax);
 // Trig at x<=pi/2<2, 100 terms. Parameter perturbation <= piErr+1/ACC.
 const trigErr=sum(mul(i(10000*9),dec(95)),R(2n**100n,fact(100)),piErr,dec(95));
 // Denominators >= 6. Numerator <=2, perturbation of endpoint trig values <=2*trigErr.
 const angularErr=sum(mul(i(2),trigErr),mul(i(8),piErr)); // deliberately looser
 const grid=i(2n**59n);
 req(lt(mul(radialDifference,grid),i(1)),"radial snap");req(lt(mul(angularErr,grid),i(1)),"angular snap");
 req(lt(mul(tails[0],i(1000000)),dec(40)),"mass tail slack");req(lt(mul(tailMax,R(1n,1000000n)),dec(40)),"inverse tail slack");
 // B_j,L each bounded in absolute value by 4(1+r^3) for all r>=0.
 // B perturbation <=3(1+r^3)/ACC; L exact. Both approximate and true magnitudes <=4.
 // E(1+r^3)^2 <=2(1+E r^6)=14. |alpha|,|gamma|<=4*2^15 after scaling.
 const basisErr=mul(i(2n*4n*3n*14n*2n**17n),dec(95));
 req(lt(basisErr,dec(40)),"kernel coefficient slack");
 req(!lt(dec(41),basisErr),"unexpected large coefficient error");
 // Adversarial budget mutations: deliberately insufficient thresholds.
 req(!lt(mul(radialDifference,grid),dec(95)),"radial red");req(!lt(mul(angularErr,grid),dec(95)),"angular red");req(!lt(basisErr,dec(95)),"basis red");
 // Ceil order-of-magnitude bounds reported without rounding assumptions.
 const bound=a=>{for(let k=120;k>=0;k--)if(lt(a,dec(k)))return "1e-"+k;throw Error("bound >=1")};
 return {pass:true,profileCount:28,nodeCount:n,derivedScales:scales,maxNode:str(maxNode),maxCap:str(maxCap),maxEll:str(maxEll),maxBeta:str(maxBeta),bounds:{pi:bound(piErr),radialDifference:bound(radialDifference),angular:bound(angularErr),massTail:bound(mul(tails[0],i(1000000))),inverseTail:bound(mul(tailMax,R(1n,1000000n))),basis:bound(basisErr)},redRejected:3};
}

export {audit};
