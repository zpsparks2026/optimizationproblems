function finalChecker(){
 let exact=0,negative=0;
 const ok=x=>{if(!x)throw Error("positive failed "+exact);exact++};
 const bad=x=>{if(x)throw Error("negative accepted "+negative);negative++};
 const pow=(x,n)=>x**BigInt(n);
 ok(8n*8n+8n*13n<13n*13n);ok(5n*5n+5n*8n>8n*8n);
 ok(pow(8n,4)*pow(4n,7)>pow(13n,4)*pow(3n,7));
 ok(pow(8n,8)*pow(4n,7)>pow(13n,8));
 ok(pow(5n,3)*pow(4n,2)<pow(8n,3)*pow(3n,2));
 ok(pow(5n,6)*pow(4n,2)<pow(8n,6));
 ok(4n**2n<3n**3n);ok(2n**2n<2n**3n);ok(2n**4n>2n**3n);
 ok(40n**3n*4n<9n**6n);
 ok(1289n*32n<3n*16384n);
 ok(8n+5n*7n<=8n*6n);
 ok(4n*8n+16n*7n===18n*8n);ok(11n*7n===77n);
 ok(22n**2n<10n*7n**2n); // pi <22/7, pi^2<10
 ok(99n*2n+27n<57n*4n);
 ok(57n<64n);ok(8n*32n>=77n*3n);
 for(let n=4n;n<=512n;n++){const j=(3n*n-2n)*(n-2n)+3n*(n+2n),den=4n*n*n;ok(16n*j>=5n*den);ok(4n*j<=3n*den)}
 for(let m=1n;m<=512n;m++)ok(m**256n>=m**231n);
 bad(pow(5n,2)*pow(4n,3)>=pow(8n,2)*pow(3n,3));
 bad(pow(8n,2)*4n<=pow(13n,2));
 bad(7n*32n>=77n*3n);
 return {exact,negative,scope:"exact BigInt scalar controls; finite dimension samples, not independent or native proof"};
}
console.log(JSON.stringify(finalChecker()));
