// Exact source/analytic checks, not energy replay.
import {readFileSync} from "node:fs";import {createHash} from "node:crypto";
function sourceReview(src,results,receipt){
 const check=(b,m)=>{if(!b)throw Error(m)};
 const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
 const r=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);check(d>0n,"den");let g=gcd(n,d);return[n/g,d/g]},add=(a,b)=>r(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>r(a[0]*b[0],a[1]*b[1]),pow=(a,k)=>r(a[0]**BigInt(k),a[1]**BigInt(k)),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],sum=a=>a.reduce(add,r(0)),ab=a=>[abs(a[0]),a[1]],fmt=a=>`${a[0]}/${a[1]}`,fact=n=>{let z=1n;for(let j=2;j<=n;j++)z*=BigInt(j);return z};
 const known={ell:[["17234670337576735171","20000000000000000000"]],b:[["-91762684324025364521","50000000000000000000"],["2630271982013917217","6250000000000000000"],["-7544371695907842207","50000000000000000000"],["1412826035912896311","25000000000000000000"],["-1900116405707627717","100000000000000000000"],["106820616638860551","25000000000000000000"]],a:[["-683664790512221","5000000000000000"],["210251029030421","2500000000000000"],["-2136926142618817","50000000000000000"],["3815733882548219","250000000000000000"]]};
 const constants={};for(let name of ["ell","b","a"]){const line=src.split("\n").find(s=>s.startsWith(name+"="));check(line,"parameter line");let x=[...line.matchAll(/rat\((-?\d+),(\d+)\)/g)].map(z=>[z[1],z[2]]);check(JSON.stringify(x)===JSON.stringify(known[name]),"Peng parameter "+name);constants[name]=x.map(([n,d])=>r(n,d))}
 const bounds={};for(let [name,lin,freq] of [["b",ab(constants.ell[0]),r(3,4)],["a",r(1),r(2)]]){bounds[name]=[];for(let k=1;k<=5;k++){let u=add(k===1?lin:r(0),sum(constants[name].map((v,i)=>mul(ab(v),pow(mul(freq,r(i+1)),k)))));check(lt(u,r(1024)),"derivative bound");bounds[name].push(fmt(u))}}
 // Taylor residual bounds exactly as in source, and independently check v-range J polynomials.
 check(lt(mul(pow(r(1,2),24),r(1,fact(24))),r(1,2n**90n)),"trig remainder");
 check(lt(mul(pow(r(1,2),25),r(2,fact(25))),r(1,2n**100n)),"exp remainder");
 let jMax=[r(1),r(100,11),r(10000,121),r(30000,121),r(1000000,1331)];check(jMax.every(x=>lt(x,r(1024))),"J coefficient");
 check(lt(r(8,3),sum(Array.from({length:5},(_,k)=>r(1,fact(k))))),"e lower");
 check(lt(r(2n**280n),pow(r(8,3),200)),"Gaussian tail");
 // Exact normal moment polynomial coefficient sums for variance<=1, |mu|<=|U|.
 // Let B_j bound |E[T^j]|/(1+|U|)^j; B_j=B_{j-1}+(j-1)B_{j-2}.
 const bell=[1n,1n];for(let j=2;j<=6;j++)bell.push(bell[j-1]+BigInt(j-1)*bell[j-2]);check(bell.every(x=>x<=720n),"normal moments");
 // exp(-u^2/2) |u|^6 <= 48 by exp(x)>=x^3/6, x=u^2/2.
 check(720n*64n*49n<2n**22n,"tilt moment bound");
 // H coefficient upper <=15*1024^4*1024 <2^54. 16 products, tilt and total multiplicity.
 check(15n*(2n**10n)**5n<2n**54n,"H coeff");
 const power=4+8*10-280+2*54+22+16+1; // union 4=2^2, monomials 16=2^4; correct below
 const exp=2+80-280+4+108+22+16+1;
 check(exp===-47&&exp < -35,"outside error");
 // Source guards necessary for this exact proof, not arbitrary similar programs.
 const snippets=["np.seterr(under='ignore',over='raise',invalid='raise',divide='raise')","np.nextafter(x,-np.inf)","np.nextafter(x,np.inf)","math.ceil(float(A(4*dev))/d)+1","maxmass**4<base","sum(arr)==math.prod(sum(weights[e]) for e in es)","maximum_filter1d(sup,size=2*rad+1,mode='constant',cval=-np.inf)[cy]","F(1,2**35)","all(sum(map(sum,es))<=8 for p in P for k,l,es in p)","all(sum(p.values())<2**16 for p in P)","assert all(g.h<1024 for g in G)","np.arange(-20*1024,20*1024)*dx+dx/2"];
 check(snippets.every(x=>src.includes(x)),"source guard presence");
 const caps=JSON.parse(results.split("CAPS_JSON ")[1]);check(caps.length===70,"caps count");let p=0;for(let rr=81;rr<=89;rr+=2)for(let a=0;a<=4;a++)for(let b=0;b<=4-a;b++)if(a+b){const [R,A,B,C]=caps[p++];check(rr===R&&a===A&&b===B&&Number.isSafeInteger(C)&&C>0,"coverage")}
 const parsed=results.split("\n")[0].match(/^PROFILE (\d+) (\d+) K (\d+) max_dev ([\d.]+) radius (\d+) packed_bytes (\d+)$/);check(parsed&&parsed[1]==="25"&&parsed[2]==="46"&&parsed[3]==="1983"&&parsed[5]==="24"&&parsed[6]==="22","actual grid receipt");
 // max_dev decimal is a Python round-trip representation of a binary64 endpoint, use a conservative rational upper strictly greater than its printed value.
 let [a,b]=parsed[4].split("."),dev=r(BigInt(a+b),10n**BigInt(b.length)),safe=r(56,10000);
 check(lt(dev,safe)&&lt(mul(r(4),safe),r(24,1024)),"bin support");
 check(receipt.result.panels===768&&receipt.result.cutoff_brackets===320,"prior audit");
 return {scope:"Exact independent source-parameter, analytic remainder and omitted-domain proof checks; no energy replay, no independent native admission",matched_physical_parameters:11,derivative_bounds:bounds,raw_tilted_moment_majorants:bell.map(String),omitted_region_upper:"2^-47 (strict), source adds 2^-35",source_guard_checks:snippets.length,energy_coverage:70,profile_count:25,convolutions:46,bin_support:"4*0.0056 < 24/1024, with half-cell and extra bin coverage; source exact endpoint dev smaller",machine_premises:"IEEE correctly-rounded elementary binary64 arithmetic, sqrt, gradual underflow; correct maximum filter indexing, Python/NumPy/SciPy semantics; actual producer receipt not a kernel proof"}
}
function pin(path,sha){const b=readFileSync(path);if(createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex")!==sha)throw Error("pin");return b.toString("utf8")}
console.log(JSON.stringify(sourceReview(pin(process.argv[2],"ea14447c1510e5512f4e6ca298c6ce461d2e91c6"),pin(process.argv[3],"be68443b9b3174af260a0bcd385b2bf1950412b6"),JSON.parse(pin(process.argv[4],"da2f15a9d230dcdf4b816d282c2857331afe1bd8"))),null,2));
