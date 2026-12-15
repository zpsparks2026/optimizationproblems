function check(){
 const assert=(v)=>{if(!v)throw Error("check failed")};
 const add=(m,w,c)=>{if(c){let z=(m.get(w)||0n)+c;if(z)m.set(w,z);else m.delete(w)}};
 const eq=(a,b)=>a.size===b.size&&[...a].every(([w,c])=>b.get(w)===c);
 const words=[""];for(let i=0;i<6;i++)for(const w of words.filter(w=>w.length===i))words.push("u"+w,"v"+w);
 let normal=0,lower=0,domain=0,range=0,ratio=0,neg=0,c030=0;
 for(const a of [-3n,-1n,0n,1n,2n,3n])for(const b of [-2n,0n,1n,3n]){
 if(!a&&!b)continue;
 for(let k=1;k<=8;k++){
 let weights=Array.from({length:k+1},(_,j)=>a**BigInt(j)*b**BigInt(k-j));
 let W=weights.reduce((s,c)=>s+c*c,0n);
 for(const w of words){
 let x=new Map([[w,1n]]);
 for(let i=0;i<k;i++){let y=new Map();for(const [z,c] of x){add(y,"u"+z,a*c);if(z.startsWith("v"))add(y,z.slice(1),b*c)}x=y}
 let y=new Map(),wrong=new Map(),ds=0,rs=new Set();
 for(let j=0;j<=k;j++){
 let p="v".repeat(k-j);if(!w.startsWith(p))continue;let tail=w.slice(p.length);let out="u".repeat(j)+tail;
 add(y,out,weights[j]);if(j!==0)add(wrong,out,weights[j]);
 if(!tail.startsWith("v"))ds++;else {let prefix="u".repeat(j)+"v";assert(!rs.has(prefix));rs.add(prefix);range++}
 }
 assert(eq(x,y));normal++;assert(ds<=1);domain++;if(!eq(x,wrong))neg++;
 }
 let w="v".repeat(k+1), y=new Map();
 for(let j=0;j<=k;j++)add(y,"u".repeat(j)+"v".repeat(j+1),weights[j]);
 assert([...y.values()].reduce((s,c)=>s+c*c,0n)===W);lower++;
 }
 }
 for(let a=0n;a<=8n;a++)for(let b=0n;b<=8n;b++){if(!a&&!b)continue;let r=a>b?a:b;let W=[1n];for(let k=1;k<=64;k++){let z=0n;for(let j=0;j<=k;j++)z+=a**BigInt(2*j)*b**BigInt(2*(k-j));W.push(z);assert(z<=2n*r*r*W[k-1]);ratio++;for(let j=0;j<k;j++){assert(W[j]*W[k-1-j]<=BigInt(k)*W[k-1]);ratio++}}}
 for(let n=3;n<=500;n++){let d=4*n;for(let i=2;i<=n;i++){let a=2*n+i,c=d-a,v=a*a+c*c+(i<n?a*(c-1):0)+(i>2?(a-1)*c:0);assert(v<=d*(d-1));c030++}assert(49152*n*n+258*n<=50000*n*n);c030++}
 return {normal_order_word_checks:normal,orthogonal_domain_checks:domain,range_prefix_checks:range,lower_norm_witness_checks:lower,exact_squared_profile_checks:ratio,omitted_term_negative_rejections:neg,c030_scalar_checks:c030,scope:"exact finite Fock word actions and integer inequalities; not independent or native certification"}
}
console.log(JSON.stringify(check(),null,2));
