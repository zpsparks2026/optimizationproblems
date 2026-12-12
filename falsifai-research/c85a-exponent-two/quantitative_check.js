function sharpCheck(){
 let nChecks=0,rows=0,windowRows=0,transfer=0,negative=0,foundRatioMutation=false,foundGapMutation=false;
 const A=(x,m)=>{if(!x)throw Error(m)};
 for(let n=3n;n<=512n;n++){
   let D=4n*n;
   for(let i=1n;i<=n;i++){
     let a=2n*n+i,b=2n*n-i;
     if(i<n){let c=b-1n;
       A(16n*a<=49n*c,"ratio <=7/4");
       A(4n*a*c<=D*D,"c ratio <=1/2");
       A(a*a+a*c<=D*D,"L <=1");
     }
     if(i>=2n){let P=a*a+b*b+(i<n?a*(b-1n):0n)+(i>2n?(a-1n)*b:0n);
       A(P<=D*(D-1n),"E norm squared");
       if(i===n)A(1024n*P<=841n*D*D,"last row <=29/32");
     }rows++;
   }
   A((378n*n*n+45n*n)*(84n*n+11n)<=411n*n*n*84n*n,"norm product");
   A(22n*n*84n*n+11n+242n*n<=23n*n*84n*n,"row one");
   nChecks+=2;
 }
 for(let n=3n;n<=96n;n++){let D=4n*n;
   for(let m=1n;m<n;m++){
     const F=j=>(j+2n)*(m-j),G=6n*(m+2n)**2n;
     for(let j=0n;j<m;j++){let i=n-j,a=2n*n+i,b=2n*n-i,f=F(j);
       let P=(a*a+b*b)*f+(j>0n?a*(b-1n)*F(j-1n):0n)+(j<m-1n?(a-1n)*b*F(j+1n):0n);
       A(24n*(a*(b-1n)+(a-1n)*b)>=7n*D*D,"exact p sum");
       A(P*G*2n*D<=D*D*f*(G*2n*D-G-14n*D),"weighted E");
       if(j>0n){let g=F(j-1n);
         A(16n*a*(b-1n)*g<=9n*D*D*f,"c ratio <=3/4");
         A(4n*a*g<=25n*(b-1n)*f,"adjacent ratio");
         if(a*g>4n*(b-1n)*f)foundRatioMutation=true;
       }
       if(P*G*2n*D>D*D*f*(G*2n*D-G-120n*D))foundGapMutation=true;
       windowRows++;
     }
   }
 }
 const scalars=[
 841n*16n>13n*1024n, 517n<11n*84n,80n<84n,
 32n+29n*11n<32n*11n,64n+61n*22n<64n*22n,
 1309n*16n<4n*512n*22n,1309n*12n<4n*48n*22n*7n,
 128n-109n===19n,112n-109n===3n,108n*19n>=2048n,64n*3n===192n,
 81n>80n,411n*18n*18n===133164n
 ];scalars.forEach(x=>A(x,"scalar"));
 for(let k=1n;k<=512n;k++){A(23n*(2n*k+8n)<=2n**(k+7n),"epsilon transfer");transfer++;}
 A(foundRatioMutation,"bad ratio control");negative++;
 A(foundGapMutation,"bad gap control");negative++;
 A(10n*8n>=79n,"bad lambda 1/79 control");negative++;
 return {nChecks,rows,windowRows,transfer,scalar:scalars.length,negative};
}
console.log(JSON.stringify(sharpCheck(),null,2));
