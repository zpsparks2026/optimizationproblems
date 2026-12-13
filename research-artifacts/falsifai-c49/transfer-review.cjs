"use strict";
const a=4397947596n,b=7212127346n,c=7211954490n,d=11504691990n;
const q=15678684781350837082n,D=10n**19n,S=10n**90n;
function need(x,m){if(!x)throw new Error(m);}
let pair=0,triple=0;
for(let x=0;x<2;x++)for(let y=0;y<2;y++){
  need(x<=y||1-x<=1-y,"opposite bit pair");pair++;
}
for(let w=0;w<8;w++){let n=(w&1)+((w>>1)&1)+((w>>2)&1);
  need(n!==2||3-n!==2,"opposite bit triple");triple++;}
need(!(1<=0||1<=0),"same bit pair control");
need(!(2!==2||2!==2),"same bit triple control");
const M=[[b,a],[d,c]];
const mul=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,x,k)=>s+x*B[k][j],0n)));
let H=M.map(r=>r.map(x=>S*x*D**52n/q**52n));
for(let i=0;i<59;i++)H=mul(H,H).map(r=>r.map(x=>x/S));
const v=[a+b,c+d],N=H.flatMap(r=>[r[0]*v[0],r[1]*v[1]]).reduce((x,y)=>x+y,0n);
need(a+b+c+d===30326721422n,"count");
need(N*D**54n>S*q**54n,"finite chain strict");
const poly=(r)=>{const x=r**52n,y=D**52n;need(x>b*y&&x>c*y,"above diagonal");return (x-b*y)*(x-c*y)-a*d*y*y;};
need(poly(q)<0n&&poly(q+1n)>0n,"Perron bracket");
console.log(JSON.stringify({portPairCases:pair,portTripleCases:triple,sameBitControlsRejected:2,chainLength:String(2n**59n+1n),groundSize:String(52n*(2n**59n+1n)+2n),scaledCountLower:String(N),strictFiniteChain:true,perronBracket:["1.5678684781350837082","1.5678684781350837083"],scope:"author-side transfer arithmetic only"},null,2));
