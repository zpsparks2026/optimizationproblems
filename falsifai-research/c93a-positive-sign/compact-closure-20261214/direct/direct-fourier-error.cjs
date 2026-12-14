function directBound(d){
const S=10n**50n,rn=2752003n,rd=5000000n,Y=106n,n=48,abs=x=>x<0n?-x:x,ceil=(a,b)=>{if(a<0n||b<=0n)throw Error("ceil domain");return(a+b-1n)/b},mul=(a,b)=>ceil(a*b,S),rat=t=>{let[a,b="1"]=String(t).split("/").map(BigInt);return[a,BigInt(b)]},fac=k=>{let a=1n;for(let i=2;i<=k;i++)a*=BigInt(i);return a},max=(a,b)=>a>b?a:b,expUp=x=>{if(x<0n||x>128n*S)throw Error("exp");let t=ceil(x,128n),p=S,a=S;for(let k=1n;k<=40n;k++){p=ceil(mul(p,t),k);a+=p}a+=2n*ceil(mul(p,t),41n);for(let i=0;i<7;i++)a=mul(a,a);return a};
if(d.r!=="2752003/5000000"||d.gauss.length!==1130||d.psi.length!==21||d.pm.length!==1||d.pm[0][0]!==d.r||d.pm[0][1]!=="199/200")throw Error("shape");
const rows=d.gauss.map(row=>{let[an,ad]=rat(row[0]),[sn,sd]=rat(row[1]),[cn,cd]=rat(row[2]);if(an<2n*ad||an>2048n*ad||sn<0n||sn>75n*sd||ad<=0n||sd<=0n||cd<=0n||row.length>3&&row[3]!==0)throw Error("source range");return{an,ad,sn,sd,cn,cd}});
let out=[];
for(let den of [32n,30n,28n,26n,25n,24n,23n,22n,21n]){
let radiusNum=rn*den+rd,radiusDen=rd*den;if(44n*radiusNum>=28n*radiusDen)throw Error("derivative factor");
let P=0n;for(let k=0;k<d.psi.length;k++){let [a,b]=rat(d.psi[k]);P+=ceil(S*abs(a)*radiusNum**BigInt(2*k),b*radiusDen**BigInt(2*k))}
let H=S+P+expUp(ceil(44n*rn*S,7n*rd*den)),G=0n,F=0n;
for(let {an,ad,sn,sd,cn,cd} of rows){let w=ceil(abs(cn)*S,cd),denom=sd*rd*den,dm=max(0n,sn*rd*den-rn*sd*den-sd*rd),dp=max(0n,sn*rd*den-sd*rd);let g1=expUp(ceil(22n*an*max(0n,(sd*rd)**2n-dm**2n)*S,7n*ad*denom**2n)),g2=expUp(ceil(22n*an*max(0n,(sd*rd)**2n-dp**2n)*S,7n*ad*denom**2n)),t=ceil(22n*ad*S,7n*an*den**2n)+ceil(44n*sn*S,7n*sd*den);G+=mul(w,g1+g2);F+=mul(w,ceil(3n*expUp(t),2n))}
H+=G+F;let freq=expUp(ceil(44n*Y*S,7n*den)),full=mul(H,freq),qrows=[];
for(let N of [960,1008,1056,1104,1152,1200,1248,1296,1344,1392,1440,1536,1728,1920]){let err=ceil(full*2n*rn*fac(n)*(rn*den)**49n,rd*(rd*BigInt(N))**49n);qrows.push({N,errorScaled:String(err)})}
out.push({sigma:`1/${den}`,H:String(H),gaussian:String(G),fourier:String(F),poly:String(P),frequency:String(freq),qrows});
}
const best=out.find(z=>z.sigma==="1/22"),q=N=>BigInt(best.qrows.find(z=>z.N===N).errorScaled);
if(q(1248)>=10n**40n||q(1200)<10n**40n||q(960)<10n**45n)throw Error("acceptance or underresolution control");
return{scale:String(S),Y:String(Y),n,rows:out,selected:{sigma:"1/22",N:1248,B:26,uniformErrorsScaled:[q(1248),4n*q(1248),16n*q(1248)].map(String)},controls:["1200 subdivisions do not meet 1e-10 target","960 subdivisions do not meet 1e-5 target"]};
}
function run(d){const result=directBound(d),bad=JSON.parse(JSON.stringify(d));bad.gauss[0][0]="1";let red=false;try{directBound(bad)}catch(e){red=String(e).includes("source range")}if(!red)throw Error("negative control");result.controls.push("width a=1 rejected");return result}
const fs=require('fs'),crypto=require('crypto');const raw=fs.readFileSync(process.argv[2]);const sha=crypto.createHash('sha1').update('blob '+raw.length+'\0').update(raw).digest('hex');if(sha!=='20619f5bca2f11c91b847f197a8cb15171502e87')throw Error('source blob');const result=run(JSON.parse(raw));result.sourceBlob=sha;console.log(JSON.stringify(result,null,2));
