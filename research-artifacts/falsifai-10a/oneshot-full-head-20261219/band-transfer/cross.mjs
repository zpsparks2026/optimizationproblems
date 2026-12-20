function audit(jobs){
const D=1n<<1074n, min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b,abs=a=>a<0n?-a:a;
function hex(s){const m=/^(-?)0x([0-9a-f]+)(?:\.([0-9a-f]+))?p([+-]?\d+)$/i.exec(s);if(!m)throw Error("hex");const f=m[3]||"";let n=BigInt("0x"+m[2]+f),e=Number(m[4])-4*f.length+1074;if(!Number.isSafeInteger(e)||e>2200||e< -100)throw Error("exponent");if(e<0){let q=1n<<BigInt(-e);if(n%q)throw Error("nonbinary64");n/=q;}else n<<=BigInt(e);return m[1]?-n:n;}
function read(j,N,F){if(j.N!==N||j.F!==F||j.coefficients_hex.length!==N+1)throw Error("profile");return j.coefficients_hex.map((p,k)=>{if(p.length!==2)throw Error("pair");let a=hex(p[0]),b=hex(p[1]);if(a>b||(!(k&1)&&(a||b)))throw Error("order/parity");return [a,b]})}
const a=read(jobs[0],1603,1408),b=read(jobs[1],1603,1408),h=read(jobs[2],2403,1792);const g=a.map((x,k)=>[max(x[0],b[k][0]),min(x[1],b[k][1])]);if(g.some(x=>x[0]>x[1]))throw Error("low same-profile disjoint");
function comp(x,y){let gap=0n,w=0n,dist=0n,disj=[],contain=0,inter=0,odd=0;for(let k=1;k<x.length;k+=2){let [l,u]=x[k],[v,z]=y[k],d=max(0n,max(l,v)-min(u,z));gap+=d;w+=u-l;dist+=max(abs(l-z),abs(u-v));odd++;if(d)disj.push(k);else inter++;if(v<=l&&u<=z)contain++;}let ceil=(v,s)=>((v*s+D-1n)/D).toString();return {odd,overlap:inter,low_inside_high:contain,disjoint:disj,gap_E18:ceil(gap,10n**18n),worst_cross_distance_E18:ceil(dist,10n**18n),low_width_E18:ceil(w,10n**18n),compat_3e15:gap*10n**15n<=3n*D};}
let tail=0n,hw=0n;for(let k=1;k<h.length;k+=2){hw+=h[k][1]-h[k][0];if(k>1603)tail+=max(abs(h[k][0]),abs(h[k][1]));}
let out={cpu:comp(a,h),reported_gpu:comp(b,h),intersection:comp(g,h),high_width_E18:((hw*10n**18n+D-1n)/D).toString(),high_odd_extension_l1_E18:((tail*10n**18n+D-1n)/D).toString()};
let z=h.map(p=>p.slice());z[1]=[h[1][0]+(D>>20n),h[1][1]+(D>>20n)];if(comp(a,z).compat_3e15)throw Error("shift control");z=h.map(p=>p.slice());z[1603]=[h[1603][0]-(D>>20n),h[1603][1]-(D>>20n)];if(comp(g,z).compat_3e15)throw Error("tail slot shift control");
let rejects=2;for(const mut of [j=>j.N--,j=>j.coefficients_hex[2]=["0x1p-20","0x1p-20"],j=>j.coefficients_hex[1]=["0x1p+0","0x0p+0"],j=>j.coefficients_hex[1]=["nan","nan"]]){const clone=JSON.parse(JSON.stringify(jobs[2]));mut(clone);let rejected=false;try{read(clone,2403,1792)}catch{rejected=true;}if(!rejected)throw Error("bad control");rejects++}out.controls_rejected=rejects;return out;}
import fs from 'node:fs';
import crypto from 'node:crypto';
const expected=["cc3c48376b87887d3dc40b27882af8cf54092ef0","451c5042befaf4e5eff96d778aa75af1d9beaa5b","f62b12697ba2222d12ac68cd8a851c26a9ce0166"];
if(process.argv.length!==5)throw Error("usage: node cross.mjs LOW_CPU.json LOW_GPU.json HIGH.json");
const inputs=process.argv.slice(2).map((path,i)=>{const buf=fs.readFileSync(path),sha=crypto.createHash("sha1").update("blob "+buf.length+"\\0".replace("\\0","\0")).update(buf).digest("hex");if(sha!==expected[i])throw Error("Git blob mismatch");return JSON.parse(buf)});
console.log(JSON.stringify(audit(inputs),null,2));
