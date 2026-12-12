import fs from "node:fs";
import crypto from "node:crypto";
function check(j){
 const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a};
 const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("denominator");if(b<0n){a=-a;b=-b}let d=gcd(a,b);return [a/d,b/d]};
 const parse=s=>Q(...s.split("/")),add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>{let v=a[0]*b[1]-b[0]*a[1];return v<0n?-1:v>0n?1:0},abs=a=>a[0]<0n?neg(a):a,min=(a,b)=>cmp(a,b)<=0?a:b,max=(a,b)=>cmp(a,b)>=0?a:b,str=a=>a.join("/");
 const z=Q(0n);const dec=(a,k=18)=>{let s=10n**BigInt(k),n=a[0]*s/a[1];return `${n/s}.${(n%s).toString().padStart(k,"0")}`};
 const need=(c,m)=>{if(!c)throw Error(m)};
 need(j.degree===403&&j.coefficients.length===404,"degree");
 let upper=parse(j.coefficients[1][1]),lower=parse(j.coefficients[1][0]),zeros=0;
 for(let i=0;i<404;i++){const [lo,hi]=j.coefficients[i].map(parse);need(cmp(lo,hi)<=0,"interval");if(i%2===0){need(!cmp(lo,z)&&!cmp(hi,z),"even");zeros++;continue}if(i===1)continue;upper=sub(upper,cmp(lo,z)<=0&&cmp(hi,z)>=0?z:min(abs(lo),abs(hi)));lower=sub(lower,max(abs(lo),abs(hi)))}
 const err=parse(j.head_analytic_error_upper);need(cmp(err,z)>=0,"error");upper=add(upper,err);lower=sub(lower,err);need(!cmp(lower,parse(j.head_lower)),"head lower");
 function atanBounds(d,n){let s=z;for(let k=0;k<n;k++)s=add(s,Q(k%2?-1n:1n,BigInt(2*k+1)*d**BigInt(2*k+1)));let t=add(s,Q(n%2?-1n:1n,BigInt(2*n+1)*d**BigInt(2*n+1)));return [min(s,t),max(s,t)]}
 const [al,au]=atanBounds(5n,100),[bl,bu]=atanBounds(239n,30);
 const machlo=sub(mul(Q(16n),al),mul(Q(4n),bu)),machhi=sub(mul(Q(16n),au),mul(Q(4n),bl));
 const pl=Q(31415926535897932384n,10n**19n),pu=Q(31415926535897932385n,10n**19n);need(cmp(pl,machlo)<0&&cmp(machhi,pu)<0,"Machin");
 const kc=Q(177966891n,100000000n),ko=Q(1779706022902n,10n**12n),req=div(pl,mul(Q(2n),kc)),diff=sub(req,upper),imposs=sub(pl,mul(mul(Q(2n),kc),upper)),floor=div(pl,mul(Q(2n),upper));
 need(cmp(upper,z)>0&&cmp(diff,z)>0&&cmp(imposs,z)>0,"no obstruction");
 const dhead=Q(882635364498591n,10n**15n),dtail=Q(1341n,10n**9n),dgamma=sub(dhead,dtail),dmargin=sub(mul(mul(Q(2n),kc),dgamma),pu);
 const C4=Q(847012311n,1024n),cutoff=sub(mul(Q(14n*1603n**7n),mul(dtail,dtail)),mul(C4,C4));
 need(cmp(dmargin,z)>0&&cmp(cutoff,z)>0,"reported competitor closure arithmetic");
 return {degree:403,ordered_intervals:404,even_zeros:zeros,pinho_head_lower_matches:true,machin_decimal_bracket:true,head_lower_floor18:dec(lower),head_upper_floor18:dec(upper),head_upper_exact:str(upper),zero_tail_method_floor18:dec(floor),competitor_required_head_floor18:dec(req),head_deficit_floor18:dec(diff),comparison_deficit_floor18:dec(imposs),comparison_deficit_exact:str(imposs),old_candidate_minus_competitor:str(sub(ko,kc)),competitor_reported_gamma:str(dgamma),competitor_reported_margin_exact:str(dmargin),competitor_reported_tail_cutoff_margin_exact:str(cutoff),scope:"conditional fixed Peng witness and absolute-coefficient transfer obstruction; competitor reported scalar constants only; not validation of competitor witness or a lower bound on KG"};
}
const raw=fs.readFileSync(process.argv[2]);const git=crypto.createHash("sha1").update("blob "+raw.length+"\0").update(raw).digest("hex");if(git!=="6a6d7b7193a7d785686f0f36d2a7d7d2e9e7c72a")throw Error("source blob");console.log(JSON.stringify(check(JSON.parse(raw.toString("utf8"))),null,2));
