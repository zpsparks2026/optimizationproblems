// Supplementary exact controls only; not proof by finite enumeration or native execution.
const check=(x,msg)=>{if(!x)throw Error(msg)};
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
let c={runs:0,supports:0,clockChecks:0,rungChecks:0,guards:0,terminalResidues:0};
function choose(n,k){let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a}
let dp=[1n];for(let l=1;l<=64;l++){let d=Array(l+1).fill(0n);for(let i=0;i<dp.length;i++)for(let j=1;j<=i+1;j++)d[j]+=dp[i];dp=d;let z=d.reduce((a,b)=>a+b,0n);check(z<=choose(2*l-1,l)&&z<4n**BigInt(l),"run");c.runs++}
for(let e=1;e<=16;e++){for(let mask=0;mask<2**e;mask++){let q=0,prod=1n,l=0;for(let t=0;t<=e;t++){if(t<e&&(mask>>t&1)){q++;l++}else if(l){prod*=choose(2*l-1,l);l=0}}check(prod<=4n**BigInt(q),"support");c.supports++}}
for(let r=2;r<=128;r++){let p=3n**BigInt(r),s=p.toString(2).length;if(gcd(r,s)!==1)continue;for(let e=1;e<=24;e++){let words=new Set;for(let phase=0;phase<r;phase++){let w="";for(let t=0;t<e;t++)w+=Math.floor(((t+1)*s+phase)/r)-Math.floor((t*s+phase)/r);words.add(w)}check(words.size<=e+1,"phase");c.clockChecks++}}
let bestS=2,bestR=1;for(let r=2;r<=256;r++){let s=(3n**BigInt(r)).toString(2).length;let diffS=s-bestS,diffR=r-bestR;let strict= (1n<<BigInt(diffS))<3n**BigInt(diffR);if(!strict)continue;bestS=s;bestR=r;for(let t=1;t<r;t++){let f=(3n**BigInt(t)).toString(2).length-1;check(f===Math.floor(t*s/r),"rung envelope");c.rungChecks++}}
for(const x of [3n**20n>2n**31n,2561n**16n<=2n**256n,257n**16n<2n*256n**16n,133n*46057n<7n*1000000n,5*256>=3*64]){check(x,"guard");c.guards++}
for(let n=1;n<=1024;n+=2){let x=n,S=0,C=0n;for(let l=1;l<=10;l++){let z=3*x+1,v=0;while(z%2===0){z/=2;v++}C=3n*C+(1n<<BigInt(S));S+=v;x=z;check((1n<<BigInt(S))*BigInt(x)===3n**BigInt(l)*BigInt(n)+C,"unroll");c.terminalResidues++}}
console.log(c);
let st={cycles:0,adjacentDifferences:0,reducedDenominators:0,mutants:0};
for(let r=2;r<=256;r++){let P=3n**BigInt(r),s=P.toString(2).length,D=(1n<<BigInt(s))-P;if(gcd(r,s)!==1)continue;let A=0n;for(let t=0;t<r;t++)A+=3n**BigInt(r-1-t)<<BigInt(Math.floor(t*s/r));let phases=[],start=A,lo=A,hi=A;for(let t=0;t<r;t++){check(gcd(A,D)===1n,"denom");st.reducedDenominators++;phases.push({j:t*s%r,A});let e=Math.floor((t+1)*s/r)-Math.floor(t*s/r);let Z=3n*A+D,V=1n<<BigInt(e);check((A&1n)===1n&&(Z%V)===0n&&Z%(2n*V)===V,"valuation");if(A<lo)lo=A;if(A>hi)hi=A;A=Z/V}check(A===start&&hi<2n*lo&&new Set(phases.map(x=>String(x.A))).size===r,"closure/amplitude");phases.sort((a,b)=>a.j-b.j);for(let j=0;j<r-1;j++){let t=1;while((t*s+j)%r!==r-1)t++;let expected=3n**BigInt(r-1-t)<<BigInt(Math.floor((t*s+j)/r));let actual=phases[j+1].A-phases[j].A;check(actual===expected&&gcd(expected,D)===1n,"gap");st.adjacentDifferences++;check(actual!==expected+1n,"mutation");st.mutants++}st.cycles++}
console.log(st);
