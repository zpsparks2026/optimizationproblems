// Link-only replay of Pinho's independently published Peng certificate receipt.
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
function verifyHead(j){
 const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
 const Q=(a,b)=>{if(b<=0n)throw Error("denominator");let g=gcd(a,b);return[a/g,b/g]};
 const parse=s=>{const [a,b="1"]=String(s).split("/");return Q(BigInt(a),BigInt(b))};
 const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],mag=a=>[abs(a[0]),a[1]],max=(a,b)=>cmp(a,b)>=0?a:b;
 const coeff=j.coefficients.map(x=>x.map(parse));
 if(j.status!=="PASS_FRESH_NUMERICAL_COMPONENTS"||coeff.length!==404||j.degree!==403||j.coverage.frequency_nodes!==768||j.coverage.triangular_pairs!==295296||j.coverage.weighted_terms!==589824)throw Error("coverage");
 for(let n=0;n<404;n++){if(cmp(...coeff[n])>0n)throw Error("unordered");if(n%2===0&&(coeff[n][0][0]!==0n||coeff[n][1][0]!==0n))throw Error("parity")}
 let h=coeff[1][0];for(let n=3;n<=403;n+=2)h=add(h,neg(max(...coeff[n].map(mag))));h=add(h,neg(parse(j.head_analytic_error_upper)));
 if(cmp(h,parse(j.head_lower))!==0n||cmp(h,parse("88263349/100000000"))<=0n)throw Error("head floor");
 return {ordered_intervals:404,even_zero:202,head_floor_1e18:(h[0]*10n**18n/h[1]).toString(),head_exact_match:true,scope:"Exact recombination of Pinho's public source replay, relying on the cited Peng analytic enclosure and source provenance. Not a new independent external review of this bound."};
}
const input=process.argv[2];if(!input)throw Error('usage: node head-check.mjs fresh-final-arithmetic.json');const raw=readFileSync(input);if(createHash('sha1').update('blob '+raw.length+'\0').update(raw).digest('hex')!=='6a6d7b7193a7d785686f0f36d2a7d7d2e9e7c72a')throw Error('wrong source');console.log(JSON.stringify(verifyHead(JSON.parse(raw.toString('utf8'))),null,2));
