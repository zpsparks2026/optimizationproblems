/* Exact re-use of archived rows and reference gate; input JSON arguments are the three pinned files. No physical recomputation. */
function evaluate(n,f,h){const S=1n<<80n,ceil=(a,b)=>(a+b-1n)/b;
if(n.scale!==String(S)||f.scale!==String(S)||n.rows.length!==544||f.rows.length!==960||n.near_stop!==1088||f.start!==1088||f.stop!==2048||f.split!==1||n.width!==2)throw Error("cover profile");let a=0n,b=0n;
for(let [i,x] of n.rows.entries()){let v=BigInt(x.squared_upper_fixed);if(x.start!==2*i||x.stop!==2*i+2||x.ri<406||x.ri>494||v<0n)throw Error("near cover");a+=2n*v}
for(let [i,x] of f.rows.entries()){let v=BigInt(x.mean_square_upper_fixed);if(x.panel!==1088+i||v<0n)throw Error("far cover");b+=v}
let M=ceil(a,2048n)+ceil(b,2048n);if(String(M)!==n.combined_mean_square_fixed||String(ceil(a,2048n))!==n.near_mean_square_fixed||String(ceil(b,2048n))!==f.new_selected_mean_square_fixed)throw Error("aggregate mismatch");let C=823827n;if(M>=C*C*S)throw Error("cap fails");
const T=10n**60n,B=BigInt(h.exact.directB),s=BigInt(h.exact.tailSlope),p=774264019n*10n**45n,one=T-p;function atanBounds(x,k){let lo=0n,hi=0n;for(let j=0;j<k;j++){let d=x**BigInt(2*j+1)*BigInt(2*j+1);let l=T/d,u=ceil(T,d);if(j%2){lo-=u;hi-=l}else{lo+=l;hi+=u}}let u=ceil(T,x**BigInt(2*k+1)*BigInt(2*k+1));if(k%2)lo-=u;else hi+=u;return [lo,hi]}
const A=atanBounds(5n,50),D=atanBounds(239n,20),piHi=16n*A[1]-4n*D[0];let tau=C*s;const rows=[];for(let [F,E] of [[1792,10n**45n],[1424,1495n*10n**46n],[1408,3602n*10n**46n]]){let W=B-ceil(one*(E+tau),T);for(let [num,den,label] of [[177966647401n,100000000000n,"1.77966647401"],[17796664744n,10000000000n,"1.7796664744"]]){let need=ceil(piHi*den,2n*num),budget=(B-need-1n)*T/one-tau;if(W<=need)throw Error("conditional gate fails");rows.push({F,target:label,strict:W>need,additionalErrorE18:String((budget-E)/10n**42n),totalErrorE18:String(budget/10n**42n),marginW_E18:String((W-need)/10n**42n),Wfixed:String(W)})}}
return {nearRows:n.rows.length,farRows:f.rows.length,coveredOriginalPanels:2048,M:String(M),scale:String(S),strictCap:String(C),capSlack:String(C*C*S-M),tauFixed:String(tau),piHi:String(piHi),rows,conditional:"Archived reference B is not an authenticated physical head; numerical cap inherited from source-linked Dec15 hybrid proof; no recomputation of physical panel enclosures."}}
import fs from 'node:fs';
import crypto from 'node:crypto';
const pins=['66c8cc26a70606703b0e5ab760b0d4d345041105','1d1bb338e46248c13f7ce85453d02e2776a2011b','5a905bf60f06bd937dfc18e355f4fad74a83cc28'];
const args=process.argv.slice(2);if(args.length!==3)throw Error('usage: node reconcile.mjs NEAR.json FAR.json DIRECT_RESULT.json');
const [n,f,h]=args.map((x,i)=>{let b=fs.readFileSync(x);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==pins[i])throw Error('Git blob mismatch');return JSON.parse(b)});
console.log(JSON.stringify(evaluate(n,f,h.reference),null,2));
