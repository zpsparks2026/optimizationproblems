function check(){
let factor=0,reversed=0,radial=0,floors=0,resolvent=0,wrongSign=0,triangular=0;
const eq=(a,b)=>JSON.stringify(a,(_,v)=>typeof v==="bigint"?v.toString():v)===JSON.stringify(b,(_,v)=>typeof v==="bigint"?v.toString():v);
const keys=["","u","v","uv"];
function product(left,right,g){
 const out=new Map();for(const [s,x] of left)for(const [t,y] of right){
  const word=s+t, reduced=word==="vu"?"":word, coeff=x*y*(word==="vu"?g:4n);
  out.set(reduced,(out.get(reduced)||0n)+coeff);
 }
 return keys.map(k=>out.get(k)||0n);
}
for(let a=-5n;a<=5n;a++)for(let b=-5n;b<=5n;b++)for(let g=-4n;g<=4n;g++)for(let w=1n;w<=8n;w++){
 const left=[["",w],["v",-b]],right=[["",w],["u",-a]];
 const target=[4n*w*w+a*b*g,-4n*w*a,-4n*w*b,0n];
 if(!eq(product(left,right,g),target))throw Error("factor");
 factor++;
 if(a*b!==0n){if(eq(product(right,left,g),target))throw Error("reverse");reversed++;}
}
for(let B=0n;B<=20n;B++)for(let G=0n;G<=20n;G++)for(let W=21n;W<=40n;W++){
 const tn=(W-20n)*(20n*W-B*G),td=400n*W;
 if(tn<=0n||tn*20n>(W-20n)*td)throw Error("radial gap");
 if(tn<=td){
 if(W>60n||tn*tn*20n*W>3n*(W-20n)*(W-B)*td*td)throw Error("resolvent majorant");
 radial++;
 }
 if(B<20n&&20n*W>B*G){
 if((W-B)*(400n-B*G)<(20n-B)*(20n*W-B*G))throw Error("floor");
 floors++;
 }
}
const mul=(A,B)=>A.map((row,i)=>B[0].map((_,j)=>row.reduce((s,x,k)=>s+x*B[k][j],0n)));
const sub=(A,B)=>A.map((r,i)=>r.map((v,j)=>v-B[i][j]));
const scale=(A,k)=>A.map(r=>r.map(v=>v*k));
const add=(A,B)=>A.map((r,i)=>r.map((v,j)=>v+B[i][j]));
const ident=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?1n:0n));
const comm=(A,B)=>sub(mul(A,B),mul(B,A));
for(let x=-3n;x<=3n;x++)for(let y=-3n;y<=3n;y++)for(let z=-3n;z<=3n;z++)for(let q=0n;q<=4n;q++){
 const X=[[x,y],[z,q]],D=[[q+1n,z-1n],[y+2n,x-2n]],M=sub(scale(ident(2),5n),X),det=M[0][0]*M[1][1]-M[0][1]*M[1][0];
 if(det===0n)continue;
 const P=[[M[1][1],-M[0][1]],[-M[1][0],M[0][0]]],lhs=scale(comm(D,P),det),rhs=mul(mul(P,comm(D,X)),P);
 if(!eq(lhs,rhs)||!eq(mul(M,P),scale(ident(2),det)))throw Error("resolvent");
 resolvent++;
 if(!eq(lhs,scale(rhs,-1n)))wrongSign++;
}
for(let d=1;d<=8;d++)for(let seed=0;seed<32;seed++){
 const I=ident(d),N=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>i<j?BigInt((i*17+j*11+seed*7)%9-4):0n));
 let S=I,P=I;for(let k=1;k<d;k++){P=mul(P,N);S=add(S,P);}
 if(!eq(mul(sub(I,N),S),I)||!eq(mul(S,sub(I,N)),I))throw Error("triangular");
 triangular++;
}
return {factor,reversed,radial,floors,resolvent,wrongSign,triangular};
}
console.log(JSON.stringify(check(),null,2));
