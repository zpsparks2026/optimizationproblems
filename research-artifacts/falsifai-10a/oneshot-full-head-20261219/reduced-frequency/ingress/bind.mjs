// Exact parameter serialization; no third-party arrays included.
function bind(x,F){
 if(F!==1408&&F!==1792)throw Error("unsupported F");
 if(x.dimension!==4||x.Q?.["1"]!=="-1"||Object.keys(x.Q).length!==1||x.collective_amplitude!=="0")throw Error("physical profile");
 function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a}
 function q(s){let [n,d=1n]=s.split("/").map(BigInt);if(d<=0n)throw Error("denominator");let g=gcd(n,d);return [n/g,d/g]}
 function mul([a,b],i){let g=gcd(a*i,b);return [a*i/g,b/g]}
 const pair=([a,b])=>`${a} ${b}`;
 const p=Object.entries(x.P).map(([k,v])=>[Number(k),q(v)]).filter(([k,[a]])=>a!==0n).sort((a,b)=>a[0]-b[0]);
 if(p.length!==80||p.some(([k])=>!Number.isSafeInteger(k)||k<1||k>181||k%2!==1))throw Error("P profile");
 const s=x.sine_coefficients.map(q),step=q(x.frequency_step);
 return [`2403 ${F} 40 640 20480 ${s.length} ${p.length} -1`,pair(q(x.linear)),...s.map((v,i)=>pair(v)+" "+pair(mul(step,BigInt(i+1)))),...p.map(([k,v])=>`${k} ${pair(v)}`)].join("\n")+"\n";
}
function sha256(s){
 const K=[0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2];
 const H=[0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19];
 let a=Array.from(s,c=>{let n=c.charCodeAt(0);if(n>127)throw Error("ASCII only");return n}),len=BigInt(a.length)*8n;
 a.push(128);while(a.length%64!==56)a.push(0);for(let i=7;i>=0;i--)a.push(Number((len>>BigInt(i*8))&255n));
 const r=(x,k)=>(x>>>k)|(x<<(32-k));
 for(let i=0;i<a.length;i+=64){let w=new Uint32Array(64);for(let j=0;j<16;j++)w[j]=(a[i+4*j]<<24)|(a[i+4*j+1]<<16)|(a[i+4*j+2]<<8)|a[i+4*j+3];for(let j=16;j<64;j++){let x=w[j-15],y=w[j-2];w[j]=(w[j-16]+(r(x,7)^r(x,18)^(x>>>3))+w[j-7]+(r(y,17)^r(y,19)^(y>>>10)))>>>0}
 let [A,B,C,D,E,F,G,J]=H;for(let j=0;j<64;j++){let t1=(J+(r(E,6)^r(E,11)^(r(E,25)))+((E&F)^(~E&G))+K[j]+w[j])>>>0,t2=((r(A,2)^r(A,13)^r(A,22))+((A&B)^(A&C)^(B&C)))>>>0;[A,B,C,D,E,F,G,J]=[(t1+t2)>>>0,A,B,C,(D+t1)>>>0,E,F,G]}
 [A,B,C,D,E,F,G,J].forEach((x,j)=>H[j]=(H[j]+x)>>>0)}
 return H.map(x=>x.toString(16).padStart(8,"0")).join("");
}
export {bind,sha256};
