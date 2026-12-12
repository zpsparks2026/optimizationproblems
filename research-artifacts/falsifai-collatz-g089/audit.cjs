const main=()=>{
const S=1n<<128n,Q=10n**15n,R=415037499278844n;
let checks=0;const ok=(x,msg)=>{checks++;if(!x)throw Error(msg)};
const ceil=(a,b)=>(a+b-1n)/b;
function ln12(n,d){ok(n>=d&&n<=2n*d,"normalized ln");if(n===d)return[0n,0n];let a=n-d,b=n+d,u=a,v=b,l=0n,h=0n;for(let j=0;j<80;j++){let w=v*BigInt(2*j+1);l+=2n*S*u/w;h+=ceil(2n*S*u,w);u*=a*a;v*=b*b;}ok(3n**160n>2n*S,"tail guard");return[l,h+1n]}
const L2=ln12(2n,1n);
function log2(n,d){ok(n>=d&&d>0n,"log input");let e=0n;while(n>=2n*d){d*=2n;e++}let [l,h]=ln12(n,d);return[e*S+l*S/L2[1],e*S+ceil(h*S,L2[0])]}
const L3=log2(3n,1n);
ok((2n*S-L3[1])*Q>(R-1n)*S&&(2n*S-L3[0])*Q<(R+1n)*S,"alpha bracket");
ok(Q<(1n<<69n),"positive clock adjustment");
const specs=[[-1,[250000,250000,250000,250000],20000],[-1,[333333,333333,333334],15849],[-3,[49669,98633,155830,195868,195868,155830,98633,49669],28467],[-4,[14213,41239,91679,156163,203812,203813,156163,91679,41239],28707],[-6,[334,2115,9839,33654,84642,156537,212879,212879,156537,84642,33654,9839,2115,334],28967]];
// uniform ternary exact 1/3, not the rounded illustrative masses above
let cert=[];
for(let i=0;i<specs.length;i++){let [a,ps,b]=specs[i],den=1000000n;if(i===1){ps=[1,1,1];den=3n}let sum=0n,M=0n,H=0n;for(let j=0;j<ps.length;j++){let p=BigInt(ps[j]),w=BigInt(a+j);sum+=p;M+=p*(2n*w-1n)**2n;H+=p*log2(den,p)[0];}ok(sum===den&&M<=13n*den,"moment or normalization");ok(H*10000n>=BigInt(b)*den*S,"entropy lower");cert.push({momentNumerator:M.toString(),denominator:den.toString(),entropyLower1e4:b});}
let beta=435618n*(Q/1000000n);
let g=[beta-R-2n,beta+2n*(R-2n)-Q,Q-(R+2n)-beta];
let hA=[20000n,28467n,28967n],hB=[15849n,28707n,28967n];
let rates=[hA,hB].map(h=>h.reduce((a,v,i)=>a+v*g[i],0n));
ok(L3[1]*24n*1000000n<31n*S*1227074n,"target upper");
for(let i=0;i<2;i++){ok(rates[i]*1000000n>1227074n*Q*10000n,"strict comparator gap");ok(rates[i]*10000n>(i===0?12301n:12279n)*Q*10000n,"reported lower");}
ok(hA[0]+hA[1]>hA[2]&&hB[0]+hB[1]>hB[2],"positive beta slope");
const gcd=(a,b)=>b?gcd(b,a%b):a;
const range=(lo,hi)=>Array.from({length:hi-lo+1},(_,i)=>lo+i);
let clocks=0,frequencyChecks=0,windows=0,words=[0,0],maps=[0,0,0],unroll=0;
for(let m=11;m<=43;m++){let k=Math.ceil(1.585*m),s=2*m-k,B=Math.floor(.435618*m);
if(gcd(m,k)!==1||!(s<B&&B<2*s&&2*s<m&&B+s<m&&B+2*s>m&&3*s>m&&3*s-m<B))continue;
clocks++;let counts=[0,0,0],incoming=[0,0,0];
for(let i=0;i<B;i++){let j=i,g=0,K=0;do{K+=j+s>=m?1:2;j=(j+s)%m;g++}while(j>=B);ok(g<=3&&K===[2,3,5][g-1],"literal outgoing type");counts[g-1]++;frequencyChecks++;
let p=i,h=0;do{p=(p-s+m)%m;h++}while(p>=B);ok(h<=3,"literal incoming type");incoming[h-1]++;frequencyChecks++;}
let expect=[B-s,B+2*s-m,m-s-B];ok(counts.every((x,i)=>x===expect[i]&&incoming[i]===x),"frequency formula");
for(let start=0;start<m;start++){let L=7,positions=[],ds=[],D=[0],rank=start;for(let t=0;t<L;t++){if(rank<B)positions.push(t);let d=rank+s>=m?1:2;ds.push(d);D.push(D.at(-1)+d);rank=(rank+s)%m;}
windows++;let wgt=Array.from({length:L},(_,t)=>3n**BigInt(L-1-t)*2n**BigInt(D[t])),mod2=2n**BigInt(D[L]),mod3=3n**BigInt(L);
for(let mode=0;mode<2;mode++){let alph=positions.map((t,i)=>{if(mode===0){if(i===positions.length-1)return[0,1];let K=D[positions[i+1]]-D[t];return K===2?range(-1,2):K===3?range(-3,4):range(-6,7)}else{if(i===0)return[0,1];let gap=t-positions[i-1];return gap===1?range(-1,1):gap===2?range(-4,4):range(-6,7)}});
let exact=new Set(),residues=new Set(),vals=new Array(L).fill(0n);
function rec(i){if(i===positions.length){let F=0n,F2=0n;for(let t=0;t<L;t++){F+=wgt[t]*vals[t];F2=3n*F2+2n**BigInt(D[t])*vals[t]}ok(F===F2,"literal vs recurrence");unroll++;let mod=mode===0?mod2:mod3,v=((F%mod)+mod)%mod;ok(!residues.has(v.toString()),"residue collision");residues.add(v.toString());if(mode===0){ok(!exact.has(F.toString()),"exact collision");exact.add(F.toString());}words[mode]++;return}for(let w of alph[i]){vals[positions[i]]=BigInt(w);rec(i+1)}}rec(0);maps[mode===0?0:2]+=residues.size;if(mode===0)maps[1]+=exact.size;}
}}
ok(clocks>0&&words.every(x=>x>0),"nonvacuous");
let negatives=0;for(let [g,K] of [[1,2],[2,3]]){let A=3n**BigInt(g),B=2n**BigInt(K);ok(A*B+B*(-A)===0n,"enlarged alphabet collision");negatives++}
ok(0n%3n===3n%3n&&0n%4n===4n%4n,"endpoint collisions");negatives+=2;
return {scope:"exact local relaxed-alphabet regression; no physical cycles/native validation",cert,ratesLowerNumerators:rates.map(String),ratesDenominator:(Q*10000n).toString(),targetUpper:"1.227074",clocks,frequencyChecks,windows,words,maps,unroll,negatives,checks};
};
console.log(JSON.stringify(main(),null,2));
