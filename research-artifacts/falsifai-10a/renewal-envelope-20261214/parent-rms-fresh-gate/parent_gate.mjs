// Exact parent-endpoint and additional-width gate; conditional, no panel computation.
import fs from "node:fs";
import {createHash} from "node:crypto";
function replay(tail,prior){
 const ceil=(a,b)=>(a+b-1n)/b;
 function isqrt(n){if(n<0n)throw Error("negative");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){const y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
 if(tail.panels!==2048||tail.intervals.length!==2048)throw Error("partition");
 const rows=tail.intervals,scale=Math.max(0,...rows.map(x=>-x.fourth_derivative_upper.e)),D=10n**BigInt(scale);
 const u=rows.map((x,i)=>{const b=x.fourth_derivative_upper;if(x.interval!==i||!/^[-]?\d+$/.test(b.m)||!/^\d+$/.test(b.r)||!Number.isInteger(b.e)||Math.abs(b.e)>1000)throw Error("row");const v=(BigInt(b.m)+BigInt(b.r))*10n**BigInt(b.e+scale);if(v<=0n)throw Error("nonpositive");return v});
 const S=u.reduce((a,b)=>a+b*b,0n),Q=2048n*D*D,K=10n**12n;
 const l=isqrt(S*K*K/Q),h=l+1n;
 if(l*l*Q>S*K*K||h*h*Q<=S*K*K)throw Error("sqrt enclosure");
 if(847012311n**2n*Q<1024n**2n*S)throw Error("parent bound");
 const T=1n<<120n,M=10n**15n,N=10n**10n;
 const outputs=[];
 for(const a of prior.results){
  const root=isqrt(BigInt(a.weight_upper_scaled)*T)+1n,pi=BigInt(a.pi_upper_scaled),base=BigInt(a.base_scaled);
  for(const [name,n,d] of [["exact_parent_rms_ceiling",h,K],["gu_reported_824519",824519n,1n]]){
   const gamma=base-ceil(root*n,d),targets={};
   for(const v of [17796685580n,17796685552n,17796685465n]){
    const pass=e=>2n*(gamma-ceil(e*T,M))*v>pi*N;
    const max=gamma-(pi*N/(2n*v)+1n);
    let e=max>0n?max*M/T:0n;
    while(e>0n&&!pass(e))e--;
    if(pass(e+1n))throw Error("not maximal");
    targets[String(v)]={additional_l1_error_units_1e15:String(e),base_pass:pass(0n),boundary_pass:pass(e),next_unit_pass:pass(e+1n)};
   }
   outputs.push({mode:a.mode,tail:name,targets});
  }
 }
 return {mean_square_num:String(S),mean_square_den:String(Q),rms_enclosure_1e12:[String(l),String(h)],rows:outputs};
}
function read(p,expected){const b=fs.readFileSync(p);const hash=createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex");if(hash!==expected)throw Error("Git blob hash mismatch: "+p);return JSON.parse(b);}
const [tail,prior]=process.argv.slice(2);if(!prior)throw Error("usage: node parent_gate.mjs Du-tail.json prior-RESULT.json");console.log(JSON.stringify(replay(read(tail,"958268fddb917f442a15c5e589ab45ce04d1d169"),read(prior,"43cb62a98acd45bd6d2875b98a3831b00f9767ef")),null,2));
