// Independently authored, source-linked exact verifier. No upstream data bundled.
// node verify.cjs /absolute/path/to/c49a-sunflower-15bit/Replay
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto');
const pins=["506be8a26c65e86f2ac5f9e208fd7d73d74c5cb4","47dd559fb6c0dd38036b64db79be8c9a4d289ee6","a02eb5d6e6c76b77023009c75c4985c6051c54cd","c2404945fbe3dcd78d66b702fb6f60664ec53a6b","05c1a98bc0cde1f39921062248453ee430950582","b18a52463f532c349eb3659dca7dd804df80b744","e69de29bb2d1d6434b8b29ae775ad8c2e48c5391","e69de29bb2d1d6434b8b29ae775ad8c2e48c5391","125c442e43ac5722dc9475cc0fe465db812feb70","560281cb2624abbf84fea3024c3e2b57f77fe274","e69de29bb2d1d6434b8b29ae775ad8c2e48c5391","e69de29bb2d1d6434b8b29ae775ad8c2e48c5391","d7ee87f2f2f30489fd9cd3a80312205ed6af7ff5","98e763e6b02aed482b255c085ebcfa15d4b509d5","3ce36e90cf6690a91cb41317eeb433395eec5483","8fa4770f98530dca146356d8c3b04f2e50f48a4f"];
const root=process.argv[2];if(!root)throw Error("provide pinned Replay directory");
const E=pins.map((pin,i)=>{const b=fs.readFileSync(path.join(root,i+".txt"));if(crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex")!==pin)throw Error("source mismatch "+i);return b.toString().trim().split(/\s+/).filter(Boolean).map(Number);});
const old=E.map(L=>L.slice()),w=28335;if(!E[12].includes(w)||E[8].includes(w))throw Error("invalid delta");E[12]=E[12].filter(x=>x!==w);E[8].push(w);
const N=32768,F=N-1,badS=new Set(["002","003","011","013","112","113"]),ok=(a,b,c)=>!badS.has([a,b,c].sort().join(""));
const bad=(e,f,g)=>ok(e>>2,f>>2,g>>2)&&(!ok(e&3,f&3,g&3)||((e&3)===(f&3)&&(f&3)===(g&3)));
function full(E){
 if(E.length!==16||E.some(L=>new Set(L).size!==L.length||L.some(w=>!Number.isInteger(w)||w<0||w>=N)))throw Error("invalid source");
 const mem=new Uint16Array(N);E.forEach((L,e)=>L.forEach(w=>mem[w]|=1<<e));
 let pairs=0,compatible=0,violations=0;const counts=new Uint32Array(4096),masks=new Uint16Array(256);
 for(let f=0;f<16;f++)for(let g=0;g<16;g++)for(let e=0;e<16;e++)if(bad(e,f,g))masks[f*16+g]|=1<<e;
 for(let f=0;f<16;f++)for(let g=0;g<16;g++)for(let a of E[f])for(let b of E[g]){
  pairs++;let base=a&b,free=F^(a|b),mask=masks[f*16+g];
  for(let s=free;;s=(s-1)&free){let z=base|s,m=mem[z];while(m){let bit=m&-m,e=31-Math.clz32(bit);m^=bit;counts[256*e+16*f+g]++;compatible++;
    if((mask&bit)&&!(e===f&&f===g&&z===a&&a===b))violations++;
  }if(!s)break;}
 }
 return {pairs,compatible,violations,countsNonzero:Array.from(counts).filter(Boolean).length};
}
const check=full(E);
const M=E.map(L=>BigInt(L.length)),mul=(M,v)=>Array.from({length:4},(_,i)=>v.reduce((s,x,j)=>s+M[4*i+j]*x,0n));
const v=[1000000000000000000000000n,974015008458217146579416n,132827101959976879514544n,235107210724808279096356n];
const mv=mul(M,v),n=157162527229754n,d=10n**14n,rd=10n**24n,rn=881525860071230160836868872n;
const slack=mv.map((x,i)=>x*rd-rn*v[i]),gain=rn*d**15n-rd*n**15n,b=rd*n**15n;
const baseMv=mul(old.map(L=>BigInt(L.length)),v),baseFail=baseMv.some((x,i)=>x*rd<rn*v[i]);
const B=mul(M,[1n,1n,0n,0n]),k=2n**48n,dimension=15n*k+2n;
const finite=100n*(b+(k-1n)*gain)*d**17n>n**17n*b;
if(check.violations||gain<=0n||slack.some(x=>x<0n)||!baseFail||B.some((x,i)=>x*10n**22n<v[i])||!finite)throw Error("certificate failure");
const compat=(a,b,c)=>(((a&b)|(a&c)|(b&c))===(a&b&c));
function deltaViol(E,e,w){const A=E.flatMap((L,i)=>L.map(x=>[i,x]));let v=0,pairs=0;for(let i=0;i<A.length;i++){let [f,a]=A[i];if(bad(e,e,f)&&compat(w,w,a))v++;for(let j=i;j<A.length;j++){let [g,b]=A[j];pairs++;if(bad(e,f,g)&&compat(w,a,b))v++;}}return {pairs,v};}
const rem=old.map(L=>L.slice());rem[12]=rem[12].filter(x=>x!==w);
const independent=deltaViol(rem,8,w),control=deltaViol(old,8,w);if(independent.v||!control.v)throw Error("delta control");
console.log(JSON.stringify({M:M.map(String),q:"1.57162527229754",check,vector:v.map(String),Mv:mv.map(String),rNumerator:String(rn),rDenominator:String(rd),rowSlacks:slack.map(String),gainPositive:gain>0n,B:B.map(String),k:String(k),dimension:String(dimension),finite,independentDelta:independent,controls:{withoutDeletion:control,oldMatrixFailsNewRate:baseFail}},null,2));
