// Independent integer-cleared arithmetic check; supplementary, not native.
const J=32768n,D=1024n,F=2n**30n,E=F-1n;
function ok(x,s){if(!x)throw Error(s)}
const a=[Array(69).fill(0n),Array(69).fill(0n)];
for(let n=1;n<=68;n++)for(let b=0;b<=1;b++){
 const cap=b?3:2;a[b][n]=n<=cap?1n:0n;
 for(let k=1;k<=Math.min(cap,n-1);k++)a[b][n]+=a[1-b][n-k];
}
const C=a[0][68]+a[1][68];ok(C===24589469950191200n,'parity recurrence');
ok(221n**2000n<150n**2000n*2n**1119n,'physical log');
ok(2000n*221n*C<50n*2n**69n,'physical correction');
ok(3n**12n>2n**19n,'clock');ok(41n*J>250n,'height guard');
ok(1n+64n*D<=2n**17n,'multiplicity');
ok(100n*(3n*D-1n)<301n*(D-1n),'moment');
const zn=2n*(7n*8n**8n+7n**9n),zd=8n**9n;
ok(zn>zd&&zn**100n*8n**301n<2n**182n*zd**100n*7n**301n,'Gibbs');
const ell=(n,d)=>12n*n*(J+1n)+91n*d; // denominator 19d
ok(3n*(ell(31n,10n)+190n)<128n*J*190n,'cell count');
ok(3n*D*128n*J<2n**(J-30n),'trim');
ok(128n*J===2n**22n,'overhead');
const one=(n,d)=>[(J-23n)*25n*E*19n*d-14n*F*ell(n,d),25n*E*19n*d];
function two(n,d){const l=n-d<2n*d?n-d:2n*d;return [(l*J-68n*d)*25n*50n*E*19n-14n*91n*F*ell(n,d),d*25n*50n*E*19n]}
const margins=[one(141n,50n),two(141n,50n),two(3n,1n),two(31n,10n)];
for(const [n,d] of margins)ok(n>0n&&d>0n,'slab');
const fail=two(388n,125n);ok(fail[0]<0n,'negative control');
ok(99n*J>3244n*1000n,'effective prefactor');ok(11n*J>30n,'convergent transfer');
console.log(JSON.stringify({C:String(C),margins:margins.map(x=>x.map(String)),negative:fail.map(String),prefactor:3244},null,2));
