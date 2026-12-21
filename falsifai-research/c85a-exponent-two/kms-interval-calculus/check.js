function check(){
 let exact=0,negative=0,trees=0,nodes=0,maxGroup=0;
 const ok=(x)=>{if(!x)throw Error("failed "+exact);exact++};
 const bad=(x)=>{if(x)throw Error("negative accepted");negative++};
 ok(64n*10n-515n>64n);
 ok(16n*1449n<=31n*3n*256n);
 ok(62n**30n*3n**450n<4n**450n);
 bad(62n**30n*3n**400n<4n**400n);
 bad(16n*1449n<=30n*3n*256n);
 ok(30n*3n>22n*4n);
 // Rational grid lambda=(X+iY)/32. Cylinder endpoints a/d,b/d, d=4^depth.
 for(let X=-8;X<=40;X+=4)for(const Y of [1,2,4,8,16,32]){
   const x=BigInt(X),y=BigInt(Y),q=32n;
   let counts=new Map(),intervals=new Map(),I=0,L=0;
   function visit(a,b,d,depth){
     const len=b-a,dx=x*d<a*q?a*q-x*d:x*d>b*q?x*d-b*q:0n;
     const dy=y*d;
     if(dx*dx+dy*dy>=100n*len*len*q*q){L++;return}
     I++;let j=0,upN=1n,upD=1n;
     while(4n*len*upD<=3n*d*upN){j++;upN*=3n;upD*=4n}
     ok(len*upD<=d*upN&&4n*len*upD>3n*d*upN);
     counts.set(j,(counts.get(j)||0)+1);
     const arr=intervals.get(j)||[];arr.push([a,b,d]);intervals.set(j,arr);
     ok(len*upD<=d*upN);
     ok((a*q-x*d)*upD>=-11n*upN*d*q&&(b*q-x*d)*upD<=11n*upN*d*q);
     visit(4n*a,a*4n+len,4n*d,depth+1);
     visit(4n*a+len,4n*b,4n*d,depth+1);
   }
   visit(0n,1n,1n,0);
   ok(L===I+1);trees++;nodes+=I;
   for(const [j,c] of counts){ok(c<=30);maxGroup=Math.max(maxGroup,c);
     const arr=intervals.get(j).sort((A,B)=>A[0]*B[2]<B[0]*A[2]?-1:1);
     for(let i=1;i<arr.length;i++)ok(arr[i-1][1]*arr[i][2]<=arr[i][0]*arr[i-1][2]);
   }
 }
 for(let m=0n;m<=100n;m++){
   // r=(m+2)/(m+1), a=(r+1/r)/4; a<=1; gap>=1/(8(m+1)^2).
   const R=m+2n,S=m+1n;
   ok(R*R+S*S<=4n*R*S);
   ok(8n*S*S*(R-S)**2n>=4n*R*S);
   if(m>0n)ok(64n*m*m===2n*8n*4n*m*m);
 }
 // t>9/16 and t^2=1-t>1/16 since t<15/16 (t root of t^2+t=1).
 ok(9n*9n+9n*16n<16n*16n);
 ok(15n*15n+15n*16n>16n*16n);
 return {exact,negative,trees,internal_nodes:nodes,max_group:maxGroup,scope:"same-agent exact BigInt scalar/cylinder controls; not native or independent proof replay"};
}
console.log(JSON.stringify(check(),null,2));
