// Exact conditional fresh-head interface; no physical validation claimed.
import fs from "node:fs";
import {createHash} from "node:crypto";
function check(stored,fresh,allowance){
 const S=1n<<120n, scale=10n**15n, ceil=(a,b)=>a>=0n?(a+b-1n)/b:a/b, floor=(a,b)=>-ceil(-a,b);
 function hex(x){const m=/^(-?)0x([0-9a-f]+)(?:\.([0-9a-f]+))?p([+-]?\d+)$/i.exec(x);if(!m)throw Error("invalid hex");const f=m[3]||"",n=BigInt("0x"+m[2]+f)*(m[1]?-1n:1n),k=120+Number(m[4])-4*f.length;if(!Number.isSafeInteger(k)||Math.abs(k)>10000)throw Error("exponent");return k>=0?[n<<BigInt(k),n<<BigInt(k)]:[floor(n,1n<<BigInt(-k)),ceil(n,1n<<BigInt(-k))]}
 function decode(x){if(x.N!==1603||x.F!==1408||x.coefficients_hex.length!==1604)throw Error("profile");return x.coefficients_hex.map((v,i)=>{if(v.length!==2)throw Error("pair");const ll=hex(v[0]),uu=hex(v[1]);if(ll[0]>uu[1]||ll[1]>uu[0]){if(v[0]!==v[1])throw Error("reversed or ambiguous sub-grid interval")}if(i%2===0&&(ll[0]!==0n||uu[1]!==0n))throw Error("even coefficient");return [ll[0],uu[1]]})}
 const a=decode(stored),b=decode(fresh);let width=0n,extension=0n;
 for(let i=1;i<1604;i+=2){const[l,u]=a[i],[v,w]=b[i];if(v>u||w<l)throw Error("disjoint "+i);width+=w-v;extension+=(l>v?l-v:0n)>(w>u?w-u:0n)?(l-v):(w>u?w-u:0n)}
 const cap=BigInt(allowance);if(cap<0n)throw Error("negative allowance");return {odd:802,width_units_1e15:ceil(width*scale,S).toString(),extension_units_1e15:ceil(extension*scale,S).toString(),width_pass:width*scale<=cap*S,extension_pass:extension*scale<=cap*S,scope:"conditional on authenticated fresh physical coefficient enclosures and derivative bound"};
}
const [storedPath,freshPath,allowance]=process.argv.slice(2);if(!allowance)throw Error("usage: node fresh_gate.mjs stored_cpu.json authenticated_fresh.json allowance_units_1e15");
const raw=fs.readFileSync(storedPath);if(createHash("sha256").update(raw).digest("hex")!=="ee9cca7c93460020d03d04ac35974d4b6fd594800507cbe8d52365233eea21df")throw Error("stored hash");
console.log(JSON.stringify(check(JSON.parse(raw),JSON.parse(fs.readFileSync(freshPath)),allowance),null,2));
