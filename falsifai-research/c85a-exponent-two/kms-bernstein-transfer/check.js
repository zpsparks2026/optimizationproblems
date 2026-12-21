function main(){
 const choose=(n,k)=>{if(k<0||k>n)return 0n;let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a};
 const basis=(n,k,x,q)=>choose(n,k)*x**BigInt(k)*(q-x)**BigInt(n-k);
 const ev=(b,x,q)=>b.reduce((s,c,k)=>s+c*basis(b.length-1,k,x,q),0n);
 const split=(b,x,y,q,omit=false,reverse=false)=>{let d=b.length-1,s=0n;for(let j=0;j<d;j++){if(omit&&j===d-1)continue;for(let a=0;a<=j;a++)for(let c=0;c<=d-1-j;c++)s+=(reverse?-1n:1n)*(b[a+c+1]-b[a+c])*basis(j,a,x,q)*basis(d-1-j,c,y,q)}return s};
 let identities=0,diagonal=0,negative=0,merge=0,row=0;
 function check(c){if(!c)throw Error("exact control failed")}
 for(let d=1;d<=9;d++){let q=4n*BigInt(d+1);let B=Array.from({length:5},(_,k)=>Array.from({length:d+1},(_,i)=>BigInt(k===0?1:k===1?i:k===2?i*i:k===3?(-1)**i*(i+1):((i*17+3)%11)-5)));
 for(const b of B)for(let i=0;i<=d+1;i++)for(let j=0;j<=d+1;j++){let x=BigInt(i),y=BigInt(d+1+3*j),r=split(b,x,y,q);check(ev(b,y,q)-ev(b,x,q)===(y-x)*r);identities++;if(x===y){check(r===BigInt(d)*ev(b.slice(1).map((v,k)=>v-b[k]),x,q));diagonal++}}
 for(let j=0;j<d;j++)for(let k=0;k<=d-1;k++){let s=0n;for(let a=0;a<=j;a++)s+=choose(j,a)*choose(d-1-j,k-a);check(s===choose(d-1,k));merge++}}
 const b=[0n,1n,4n],x=0n,y=3n,q=4n;for(const [omit,rev] of [[true,false],[false,true]]){check(ev(b,y,q)-ev(b,x,q)!==(y-x)*split(b,x,y,q,omit,rev));negative++}
 for(let n=3;n<=200;n++){let N=BigInt(n),D=4n*N;for(let i=2;i<n;i++){let I=BigInt(i),a=2n*N+I,c=D-a-1n,an=a+1n;check(16n*I*I*an*an*a<=9n*N*N*D*D*c*4n); // (i a_(i+1) sqrt(a_i/c_i))^2 <= (3n/2)^2, loose integer rearrangement checked separately below
 check(4n*I*I*an*an*a<=9n*N*N*D*D*c);
 check(4n*a*c<=D*D);
 if(i+1<n){let cn=c-1n;check(16n*I*I*a*an*cn<=9n*N*N*D*D*c)}
 row++}
 check(9n*(3n*N-1n)<=9n*D); // gamma^2 <= 9/4
 }
 return {identities,diagonal,negative,merge,row,scope:"same-agent exact integer controls; not universal proof or native execution"}
}
console.log(JSON.stringify(main(),null,2));
