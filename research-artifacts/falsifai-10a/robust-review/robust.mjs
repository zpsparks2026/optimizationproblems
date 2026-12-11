import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
function check(g,o,t,a){
const gcd=(a,b)=>{a=a<0n?-a:a;while(b){let c=a%b;a=b;b=c}return a},Q=(n,d=1n)=>{if(d<=0n)throw Error("den");let q=gcd(n,d);return [n/q,d/q]},parse=s=>Q(...s.split("/").map(BigInt)),add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),neg=x=>[-x[0],x[1]],sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),div=(x,y)=>Q(x[0]*y[1],x[1]*y[0]),cmp=(x,y)=>x[0]*y[1]-y[0]*x[1],str=x=>x.join("/"),floor=(x,d)=>x[0]*d/x[1];
const K=Q(1779706022902n,10n**12n),pi=Q(3141592653589794n,10n**15n),H0=Q(88263349n,10n**8n),H1=parse(g.head),T=add(parse(o.output.near_out),parse(o.output.far_out)),cmin=g.caps.map(BigInt).reduce((x,y)=>x<y?x:y),lam=Q(10131n,10000n),round=Q(1n,cmin);
if(g.caps.length!==768||cmin<=0n||cmp(H1,H0)<0n||cmp(T,Q(1764268887n,10n**14n))!==0n)throw Error("input dimensions or tail");
const gammaMin=div(pi,mul(Q(2n),K)),budget=sub(H0,gammaMin),maxFactor=div(budget,T),margin=(head,k,f)=>sub(mul(mul(Q(2n),k),sub(head,mul(f,T))),pi);
const limits=[H0,H1].map(h=>({head:str(h),maxFactor:str(div(sub(h,gammaMin),T)),floorFactor_1e9:floor(div(sub(h,gammaMin),T),10n**9n).toString()}));
const upperMargin=margin(H0,K,add(lam,round));if(upperMargin[0]<=0n)throw Error("robust strict margin");
if(margin(H0,K,Q(1014n,1000n))[0]>=0n)throw Error("adversarial guard");
const map=new Map(a.rows.map(x=>[[x.r,x.p,x.q].join(","),x]));if(map.size!==70||a.rows.length!==70||a.bits!==384||BigInt(a.scale)!==2n**384n)throw Error("allowance input");
let rows=[],minAbs=null,minRel=null;
for(const line of t.trim().split("\n").slice(1)){const [r,p,q,c,l,h,pass,adv]=line.split(/\s+/).map(BigInt),key=[r,p,q].join(","),x=map.get(key);if(!x||pass!==1n||adv!==1n||x.pass!==true)throw Error("row");const parts=[x.spatial,x.frequency,x.translate].map(BigInt),raw=BigInt(x.upper),s=parts.reduce((u,v)=>u+v,0n),u=raw>s?raw:s;if(parts.some(v=>v<0n)||raw<0n||l>h||l<0n||c<=0n)throw Error("guard");
const cap=Q(c,10n**8n),finite=Q(h,2n**80n),allow=Q(u,2n**384n),base=add(finite,allow),spare=sub(mul(lam,cap),base),rel=div(spare,cap);if(cmp(base,cap)>=0n||cmp(rel,Q(131n,10000n))<=0n)throw Error("row margin");
const row={key,cap:str(cap),allowed_upper:str(mul(lam,cap)),additional_absolute_budget:str(spare),relative_budget_floor_1e9:floor(rel,10n**9n).toString()};rows.push(row);if(!minAbs||cmp(spare,minAbs.value)<0n)minAbs={key,value:spare};if(!minRel||cmp(rel,minRel.value)<0n)minRel={key,value:rel};map.delete(key);}
if(rows.length!==70||map.size!==0)throw Error("coverage");
return {scope:"Conditional monotone robustness theorem; no producer, pair, or native replay",frozen:str(K),tail:str(T),head_budget:str(budget),maxFactor:str(maxFactor),limits,chosenFactor:str(lam),minIntegerCap:cmin.toString(),extraRoundingFactor:str(round),strictMarginWithoutExtraRounding:str(margin(H0,K,lam)),strictMarginWithExtraRounding:str(upperMargin),adverseFactor1014Margin:str(margin(H0,K,Q(1014n,1000n))),rows,minAbs:{key:minAbs.key,value:str(minAbs.value),floor_1e9:floor(minAbs.value,10n**9n).toString()},minRel:{key:minRel.key,value:str(minRel.value),floor_1e9:floor(minRel.value,10n**9n).toString()}}}

const pins=["9420e0247d760b1b8afef48d1e40f041417590c6","0ee5e431eb4c7a265b23e5f31f89f6c66436c73b","81846e984b1c2f2a72be554a9899988bc96b775d","8ed6c8ee21080cc6670bd18af07d62c13dc45c91"];
const paths=process.argv.slice(2);if(paths.length!==4)throw Error("usage: node robust.mjs gate_input.json OS_RECEIPT.json fresh_all70.tsv FRESH_ANALYTIC_ALLOWANCE.json");
const raw=paths.map((p,i)=>{let b=readFileSync(p);let h=createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex");if(h!==pins[i])throw Error("wrong input blob "+p);return b.toString("utf8")});
console.log(JSON.stringify(check(JSON.parse(raw[0]),JSON.parse(raw[1]),raw[2],JSON.parse(raw[3])),null,2));
