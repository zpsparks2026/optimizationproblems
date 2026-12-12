const main=()=>{
let S=1n<<128n,checks=0;const ok=(b,s)=>{checks++;if(!b)throw Error(s)},ceil=(a,b)=>(a+b-1n)/b;
function ln(n,d){ok(n>=d&&n<=2n*d,"normalized");if(n===d)return[0n,0n];let a=n-d,b=n+d,u=a,v=b,l=0n,h=0n;for(let j=0;j<80;j++){let z=v*BigInt(2*j+1);l+=2n*S*u/z;h+=ceil(2n*S*u,z);u*=a*a;v*=b*b;}ok(3n**160n>2n*S,"tail");return[l,h+1n]}
const L2=ln(2n,1n);function lg(n,d){let e=0n;while(n>=2n*d){d*=2n;e++}let [l,h]=ln(n,d);return[e*S+l*S/L2[1],e*S+ceil(h*S,L2[0])]}
let P=[1n];for(let j=1n;j<=13n;j++)P.push(P.at(-1)*(14n-j)/j);
let den=8192n;ok(P.reduce((a,b)=>a+b,0n)===den,"mass");
ok(P.reduce((a,p,i)=>a+p*BigInt(2*i-13)**2n,0n)===13n*den,"moment");
function H(p,D){ok(p.reduce((a,b)=>a+b,0n)===D,"normalized counts");return p.reduce((a,b)=>a+(b===0n?0n:b*lg(D,b)[0]),0n)/D}
let q9=Array(9).fill(0n),q27=Array(27).fill(0n),pair=Array(27).fill(0n);
for(let i=0;i<14;i++){q9[(i-6+9)%9]+=P[i];q27[(i-6+27)%27]+=P[i];for(let j=0;j<14;j++){let r=((3*(i-6)+4*(j-6))%27+27)%27;pair[r]+=P[i]*P[j]}}
let h=[H(q9,den),H(q27,den),H(pair,den**2n)],claim=[28559n,28964n,47358n];for(let i=0;i<3;i++)ok(h[i]*10000n>claim[i]*S,"entropy bound");
let Q=10n**15n,R=415037499278844n,beta=435618n*(Q/1000000n),rate=(beta-R-2n)*claim[2]+(3n*(R-2n)-Q)*claim[0]+(Q-R-2n-beta)*claim[1];ok(rate*10000n>12300n*Q*10000n,"rate lower");ok(rate*1000000n>1227074n*Q*10000n,"target");ok(claim[2]>claim[1],"slope");
let clocks=0,pairs=0,slots=0;
function gcd(a,b){return b?gcd(b,a%b):a}
for(let m=11;m<=400;m++){let k=Math.ceil(1.585*m),s=2*m-k,B=Math.floor(.435618*m);
if(gcd(m,k)!==1||!(s<B&&B<2*s&&2*s<m&&B+s<m&&B+2*s>m&&3*s>m&&3*s-m<B))continue;
let c=[0,0,0];clocks++;let used=new Set();
for(let i=0;i<B;i++){let j=i,g=0;do{j=(j-s+m)%m;g++}while(j>=B);
ok(g<=3,"incoming");c[g-1]++;slots++;
if(g===1){let a=j,b=(a-s+m)%m;ok(b>=B,"previous slot not gap1");b=(b-s+m)%m;ok(b<B,"previous slot gap2");ok(!used.has(a)&&!used.has(i),"disjoint");used.add(a);used.add(i);pairs++;}}
ok(c[0]===B-s&&c[1]===B+2*s-m&&c[2]===m-s-B,"frequencies");ok(used.size===2*c[0],"pair count");}
return{scope:"local exact relaxed binomial signed-level model, not actual common field or native run",mass:P.map(String),mod9:q9.map(String),mod27:q27.map(String),pairMod27:pair.map(String),entropyLower1e4:claim.map(String),rateLowerNumerator:rate.toString(),rateDenominator:(Q*10000n).toString(),clocks,slots,pairs,checks};
};
console.log(JSON.stringify(main(),null,2));
