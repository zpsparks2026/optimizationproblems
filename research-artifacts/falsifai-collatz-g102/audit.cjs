"use strict";
function audit(){
 const M0=2**20, beta=435618001, bn=1000000000;
 function check(x,msg){if(!x)throw Error(msg)}
 let scalar=0;function ck(x,msg){check(x,msg);scalar++}
 const M=BigInt(M0);
 ck(1007n**100n>2n*1000n**100n,"lambda increment");
 ck(1300n*4n*10000n*(M-35n)>21627n*2401n*M,"quartic bound");
 ck(360n*100n*(M-35n)>729n*49n*M,"second difference bound");
 ck(7n*(M-6n)>6n*M,"exp correction");
 ck(7n*(BigInt(beta)*M+BigInt(bn))*500n<153n*10n*BigInt(bn)*M,"weight exponent");
 // 1+x+x^2/[2(1-x/3)] < 34/25, x=153/500
 let xn=153n,xd=500n,den=2n*xd*(3n*xd-xn);
 ck(25n*(den+2n*xn*(3n*xd-xn)+3n*xn*xn)<34n*den,"weight exponential");
 ck(34n*1300n*M*M+34n*2520n*590n<25n*3n*590n*M*M,"final threshold");
 ck((504000000n-BigInt(beta))*M>54n*BigInt(bn),"left disjoint");
 ck((490000000n-BigInt(beta))*M>51n*BigInt(bn),"right disjoint");
 ck(2n*M>0n,"positive m");
 let p=Array(55).fill(0n);for(const [j,c] of [[0,512n],[27,-1024n],[54,512n],[3,-729n],[19,729n],[35,729n],[51,-729n]])p[j]+=c;
 const original=p.slice();for(let r=0;r<4;r++){let q=Array(p.length-1).fill(0n);q[q.length-1]=p[p.length-1];for(let j=q.length-2;j>=0;j--)q[j]=p[j+1]+q[j+1];check(p[0]===-q[0],"exact division");p=q;}
 check(p.length===51&&p.every(x=>x>0n)&&p.reduce((a,b)=>a+b,0n)===2768256n,"H");
 let recon=p.slice();for(let r=0;r<4;r++){let t=Array(recon.length+1).fill(0n);for(let j=0;j<recon.length;j++){t[j]-=recon[j];t[j+1]+=recon[j]}recon=t}
 check(recon.every((x,j)=>x===original[j]),"reconstruction");
 let geometry=0,negative=0,transitions=0,physical=0,clocks=[];
 function terms(m,k){const r=6*k-9*m;return [[0,1],[27,-2],[54,1],[r+3,-1],[r+19,1],[r+35,1],[r+51,-1]]}
 function extrema(m,k,B,expect){let fail=0;const tt=terms(m,k);
 for(let i=0;i<m;i++){let base=0,lo=0,hi=0;for(const [j,c] of tt){let s=i-j,w=1;if(s<0){s+=m;w=2}const x=w*c;base+=x;if(s>=1&&s<=B){if(x<0)lo+=x;else hi+=x}}
 const valid=base+lo>=-2&&base+hi<=2;
 if(expect){check(valid,"mask extrema");geometry++}else if(!valid)fail++}
 return fail}
 for(const m of [2048,8192,M0]){for(const k of [Math.ceil(1584*m/1000),Math.floor(1585*m/1000)]){const B=Math.floor(beta*m/bn),r=6*k-9*m;if(r>B+54&&r+B+51<m)extrema(m,k,B,true)}}
 negative=extrema(2048,3246,Math.floor(0.51*2048),false);check(negative>0,"overlap negative control");
 function gcd(a,b){while(b){let t=a%b;a=b;b=t}return a}
 for(let m=1024;m<8192&&clocks.length<4;m++){const k=Math.floor(1585*m/1000);if(k/m<1.584||gcd(m,k)!==1)continue;let R=(2n**BigInt(k))-(3n**BigInt(m));if(R<=0n)continue;
 const B=Math.floor(beta*m/bn),r=6*k-9*m;if(!(r>B+54&&r+B+51<m))continue;clocks.push([m,k]);
 const rho=i=>(i+2*m-k)%m,d=i=>(k+rho(i)-i)/m,tt=terms(m,k);
 for(let mode=0;mode<4;mode++){const f=Array.from({length:m},(_,i)=>1n+BigInt(i>=1&&i<=B&&(mode===1||(mode===2&&i%2===0)||(mode===3&&(i*73+19)%101<48))));
 let A=0n,S=0,i=0;for(let t=0;t<m;t++){A=3n*A+(2n**BigInt(S))*f[i];S+=d(i);i=rho(i)}check(i===0&&S===k,"clock");
 let Y=Array(m);let v=A;i=0;for(let t=0;t<m;t++){Y[i]=v;const num=3n*v+R*f[i],den=2n**BigInt(d(i));check(num%den===0n,"rank denominator");v=num/den;i=rho(i)}check(v===A,"closure");
 function apply(x,i){let a=0n;for(const [j,c] of tt){let s=i-j,w=BigInt(c);if(s<0){s+=m;w*=2n}a+=w*x[s]}return a}
 let g=Y.map((_,i)=>apply(Y,i)),q=f.map((_,i)=>apply(f,i));
 for(let i=0;i<m;i++){let j=rho(i);check(q[i]>=-2n&&q[i]<=2n,"forcing");check(2n**BigInt(d(i))*g[j]===3n*g[i]+R*q[i],"filtered recurrence");transitions++;
 const e=Number(f[i]-1n),ej=Number(f[j]-1n),xi=Y[i]/(2n**BigInt(e)),xj=Y[j]/(2n**BigInt(ej));check(Y[i]%(2n**BigInt(e))===0n&&xi%2n===1n,"odd physical numerator");const D=d(i)+ej-e;check(D>=1&&3n*xi+R===2n**BigInt(D)*xj,"physical transition");physical++}
 }}
 check(clocks.length===4,"clock count");
 return {polynomialCoefficients:p.length,polynomialReconstruction:recon.length,scalarGuards:scalar,exactMaskExtrema:geometry,overlapViolations:negative,clocks,filteredRationalTransitions:transitions,physicalRationalTransitions:physical,mode:"same-actor exact local audit; not native"}
}
console.log(JSON.stringify(audit(),null,2));
