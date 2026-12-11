// Zach Sparks / falsIF.ai; GPT-6.2 assisted. Exact archive audit, not a producer replay.
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {join} from 'node:path';
function audit(A,energyText,grid={N:16384,M:3585,F:2037,h:256}){
 const fail=m=>{throw Error(m)}, Q=1n<<384n,S=1n<<80n,D=10n**16n;
 const ceil=(n,d)=>{if(n<0n||d<=0n)fail("ceil domain");return (n+d-1n)/d};
 const {N,M,F,h}=grid;if(N!==64*h||M!==14*h+1||F!==2037||F>=N/2||h!==256||N!==16384)fail("grid profile");
 if(A.bits!==384||BigInt(A.scale)!==Q||A.maxH!==6||A.rows.length!==70)fail("analytic profile");
 const target=new Set();for(const r of [81,83,85,87,89])for(let p=0;p<=4;p++)for(let q=0;q+p<=4;q++)if(p+q)target.add([r,p,q].join(","));
 const rows=new Map();let max=0n,maxKey="",delta=0n,terms=0;
 for(const x of A.rows){const k=[x.r,x.p,x.q].join(",");if(!target.has(k)||rows.has(k))fail("analytic coverage");let cs=[x.spatial,x.frequency,x.translate].map(BigInt);if(cs.some(c=>c<0n)||BigInt(x.upper)<0n)fail("negative error");let total=cs.reduce((a,b)=>a+b,0n);if(total*D>=Q)fail("component sum exceeds pad");let d=total-BigInt(x.upper);if(d<0n)d=-d;if(d>delta)delta=d;if(total>max){max=total;maxKey=k}terms+=x.terms;rows.set(k,total)}
 const pad=ceil(S,D),seen=new Set();let minSlack=pad,maxUsed=0n;
 for(const line of energyText.trim().split(/\r?\n/)){if(line.startsWith("r\t"))continue;const x=line.split("\t");if(x.length!==8)fail("energy fields");const k=x.slice(0,3).join(",");if(!target.has(k)||seen.has(k))fail("energy coverage");seen.add(k);const lo=BigInt(x[4]),hi=BigInt(x[5]);if(lo+pad>hi-pad)fail("inconsistent unpadded interval");const need=ceil(rows.get(k)*S,Q);if(need>pad)fail("insufficient production pad");if(need>maxUsed)maxUsed=need;if(pad-need<minSlack)minSlack=pad-need}
 if(seen.size!==target.size||rows.size!==target.size)fail("coverage");
 const wrapped=new Set();for(let i=0;i<N;i++){let j=i<N/2?i:i-N;if((i-j)%N!==0||j< -N/2||j>=N/2||wrapped.has(j))fail("scalar grid");wrapped.add(j)}
 // Coarse exact universal guards: A0<1, ell<1, sigma^2<4, ar<2.
 // Source parameters: check the premises by exact cross multiplication.
 const aa=[[683664790512221n,5000000000000000n],[210251029030421n,2500000000000000n],[2136926142618817n,50000000000000000n],[3815733882548219n,250000000000000000n]];
 let an=0n,ad=1n;for(const [n,d] of aa){an=an*d+n*ad;ad*=d}if(an>=ad||17234670337576735171n>=20000000000000000000n)fail("parameter guards");
 // Z=31, h_degree<=6 -> Z^2>A0^2+ar*h_degree/2 using upper 1+6=7.
 // kappa=1/(2*(ar+sigma^2))>1/12. Hence 3*kappa*L^2>1024;
 // exp(1024)>1+1024>64>=2^h_degree. Ratio <1.
 if(31*31<=7||3*64*64/12<=64)fail("tail guards");
 return {analytic_rows:rows.size,energy_rows:seen.size,expanded_terms:terms,max_component_sum_key:maxKey,max_component_sum_numerator:max.toString(),component_scale:Q.toString(),max_absolute_difference_from_recorded_total:delta.toString(),production_pad_integer:pad.toString(),max_needed_integer:maxUsed.toString(),minimum_unused_pad_integer:minSlack.toString(),scalar_nodes:wrapped.size,local_nodes:2*M-1,signed_frequency_nodes:2*F+1,coarse_global_spatial_and_translate_guards:true,scope:"Exact archive-component/mesh audit; not a fresh energy computation or native certification."}
}
const root=process.argv[2];if(!root)throw Error('usage: node audit.mjs path/to/offline-bundle');
function pinned(path,want){let b=readFileSync(join(root,path));let got=createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');if(got!==want)throw Error('Git blob mismatch '+path);return b.toString('utf8')}
const a=JSON.parse(pinned('conventional/analytic-results.json','8ed6c8ee21080cc6670bd18af07d62c13dc45c91'));
const e=pinned('conventional/energy.tsv','81846e984b1c2f2a72be554a9899988bc96b775d');
console.log(JSON.stringify(audit(a,e),null,2));
