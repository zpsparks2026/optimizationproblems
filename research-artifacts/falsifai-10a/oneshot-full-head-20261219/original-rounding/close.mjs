import {readFileSync} from "node:fs";
const g=JSON.parse(readFileSync(process.argv[2],"utf8"));
const D=10n**60n,p=774264019n,P=10n**15n,piN=31415926535897932385n,piD=10n**19n;
if(g.schema!=="direct-mixture-ingress-v1"||g.F!==1792||BigInt(g.scale)!==D||BigInt(g.exact.E)!==10n**45n)throw Error("direct gate profile");
if(![["847012311","1024"],["823827","1"]].some(c=>c[0]===g.cap[0]&&c[1]===g.cap[1]))throw Error("cap");
const debit=((P-p)*D+P*10n**18n-1n)/(P*10n**18n),W=BigInt(g.exact.directWR)-debit;
const checks=[["1.77966647401",10n**11n,177966647401n],["1.7796664744",10n**10n,17796664744n]].map(([target,td,tn])=>{const x=2n*tn*W*piD-piN*td*D;if(x<=0n)throw Error("strict comparison failed");return{target,W:String(W),scale:String(D),debit:String(debit),positive_cross_product:String(x),strict:true}});
console.log(JSON.stringify({cap:g.cap,checks},null,2));
