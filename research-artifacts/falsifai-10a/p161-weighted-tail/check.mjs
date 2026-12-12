// Exact weighted tail, GPT-6.2; pinned input near_caps.json. Run: node check.mjs near_caps.json
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
function calculate(data){
 const check=(b,s)=>{if(!b)throw Error(s)};
 const C=(n,k)=>{if(k<0||k>n)return 0n;let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a};
 const gcd=(a,b)=>b===0n?a:gcd(b,a%b);
 const sqrt=(a)=>{if(a<2n)return a;let x=1n<<BigInt(Math.ceil(a.toString(2).length/2));while(true){let y=(x+a/x)/2n;if(y>=x)return x;x=y}};
 const U=(n,d,S)=>{check(n>=0n&&d>0n,"sqrt domain");let x=sqrt(n*S*S/d);return x+(x*x*d<n*S*S?1n:0n)};
 check(data.caps.length===768&&data.rows.length===768&&data.p.length===81,"input dimensions");
 const caps=data.caps.map(BigInt), scale=BigInt(data.summary.scale);
 check(scale===10n**28n,"scale");check(caps.every((c,i)=>data.rows[i].i===i&&c>0n&&c*scale>=BigInt(data.rows[i].bound)&&(c-1n)*scale<BigInt(data.rows[i].bound)),"row binding");
 const old=caps.reduce((s,c)=>s+c*c,0n);check(old===28200371270042n,"old cap sum");
 // Power coefficients of the identical 23-degree Bernstein cutoff.
 const p=Array(24).fill(0n);
 for(let j=0;j<=11;j++)for(let k=0;k<=23-j;k++)p[j+k]+=C(23,j)*C(23-j,k)*(k%2?-1n:1n);
 const q=Array(47).fill(0n);for(let i=0;i<=23;i++)for(let j=0;j<=23;j++)q[i+j]+=p[i]*p[j];
 const K=320n,L=Array.from({length:47},(_,i)=>BigInt(i+1)).reduce((s,v)=>s*v/gcd(s,v),1n),D=L*K**46n;
 const chi=(a)=>p.reduce((s,v,k)=>s+v*a**BigInt(k)*K**BigInt(23-k),0n);
 check(chi(0n)===K**23n&&chi(K)===0n,"endpoints");
 let W=0n,Wleft=0n;
 for(let i=0;i<768;i++){
   let A=D,left=D,right=D;
   if(i>=448){let a=BigInt(i-448);A=q.reduce((s,v,k)=>s+v*(L/BigInt(k+1))*K**BigInt(46-k)*((a+1n)**BigInt(k+1)-a**BigInt(k+1)),0n);left=L*chi(a)**2n;right=L*chi(a+1n)**2n}
   check(0n<=right&&right<=A&&A<=left&&left<=D,"average bracket "+i);
   W+=A*caps[i]**2n;Wleft+=left*caps[i]**2n;
 }
 check(W<Wleft&&Wleft<D*old,"strict improvement");
 const G=84905869626413546734234950286325953286296n,S=10n**18n;
 const out=[];
 for(let n of [1001,1101,1201,1401,1603]){
   let N=BigInt(n);let oldNear=U(old,2048n*14n*N**7n,S),oldFar=U(G*G,62n*N**31n,S);
   let near=U(W,D*2048n*14n*N**7n,S);
   let far=U(G*G*25n,32n*62n*N**31n,S);
   check(near+far<oldNear+oldFar,"tail improvement");
   out.push({N:n,old_near_units:String(oldNear),old_far_units:String(oldFar),old_total_units:String(oldNear+oldFar),new_near_units:String(near),new_far_units:String(far),new_total_units:String(near+far),new_approx:Number(near+far)/1e18});
 }
 return {scope:"conditional on pinned cap validity and far derivative G; no head/record claim",panels:768,exact_average_brackets:320,old_sum_sq:String(old),weighted_sum_numerator:String(W),weighted_sum_denominator:String(D),weighted_sum_approx:Number(W)/Number(D),left_weighted_sum_approx:Number(Wleft)/Number(D),far_support:"25/32",positive_frequency_energy:"at most full energy; NO factor 1/2",scale:String(S),rows:out}
}
const raw=readFileSync(process.argv[2]);
if(createHash('sha1').update('blob '+raw.length+'\0').update(raw).digest('hex')!=='14293cb11b0a98afc91d8facb097635706180294')throw Error('Git blob mismatch');
console.log(JSON.stringify(calculate(JSON.parse(raw.toString('utf8'))),null,2));
