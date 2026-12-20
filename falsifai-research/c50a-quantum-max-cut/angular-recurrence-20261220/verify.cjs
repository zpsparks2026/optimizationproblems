'use strict';
function verify(expected) {
 const S=1n<<384n,N=256,one=[S,S],zero=[0n,0n],D=10n**15n;
 const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b);
 const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);return [floor(a*S,b),ceil(a*S,b)]};
 const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[1],a[1]-b[0]];
 const scale=(a,n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<=0n)throw Error("denominator");return n<0n?[floor(a[1]*n,d),ceil(a[0]*n,d)]:[floor(a[0]*n,d),ceil(a[1]*n,d)]};
 const mul=(a,b)=>{let p=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]].sort((x,y)=>x<y?-1:x>y?1:0);return [floor(p[0],S),ceil(p[3],S)]};
 const sq=a=>{let x=a[0]*a[0],y=a[1]*a[1];return [a[0]<=0n&&a[1]>=0n?0n:floor(x<y?x:y,S),ceil(x>y?x:y,S)]};
 const reciprocal=a=>{if(a[0]<=0n)throw Error("reciprocal");return [floor(S*S,a[1]),ceil(S*S,a[0])]};
 const fac=[1n];for(let j=1;j<=600;j++)fac.push(fac[j-1]*BigInt(j));
 const comb=(n,k)=>fac[n]/fac[k]/fac[n-k],df=n=>{let a=1n;for(;n>0;n-=2)a*=BigInt(n);return a};
 const at=q=>{let p=zero;for(let j=0;j<100;j++)p=add(p,F(j%2?-1n:1n,BigInt(2*j+1)*BigInt(q)**BigInt(2*j+1)));return add(p,[0n,F(1n,201n*BigInt(q)**201n)[1]])};
 const pi=sub(scale(at(5),16),scale(at(239),4));
 if(pi[0]<=F(314159,100000)[1]||pi[1]>=F(314160,100000)[0])throw Error("pi");
 const wall=c=>F(comb(2*c,c),2n*4n**BigInt(c));
 const tail=F(100n*51n**BigInt(N),49n*100n**BigInt(N));
 function direct(c,h){let w=one,t=zero;for(let j=0;j<N;j++){let b=h%2?wall(c+j):F(1,2*(c+j)+1);for(let z=h%2?1:2;z<=h;z+=2)b=scale(b,z,2*(c+j)+z+1);t=add(t,mul(w,b));w=scale(w,51*(2*j+1),100*(2*j+2));}return add(t,[0n,tail[1]])}
 const I=[direct(0,0)],J=[direct(0,-1),direct(1,-1)];
 for(let c=1;c<=24;c++)I.push(scale(sub(scale(I[c-1],2*c-1),F(7,10)),100,102*c));
 for(let c=0;c<=22;c++)J.push(scale(sub(scale(J[c+1],151*(2*c+2)),scale(J[c],100*(2*c+1))),1,51*(2*c+3)));
 const cache=new Map();let overlaps=0;
 function ang(c,h){let key=[c,h].join(",");if(cache.has(key))return cache.get(key);let a=zero,m=h%2?(h+1)/2:h/2,A=h%2?J:I;
 for(let k=0;k<=m;k++)a=add(a,scale(A[c+k],(k%2?-1n:1n)*comb(m,k)));
 if(a[0]<0n||a[1]>S)throw Error("angular range "+key);
 {let t=direct(c,h);if(a[0]>t[1]||t[0]>a[1])throw Error("direct overlap "+key);overlaps++;}
 cache.set(key,a);return a}
 const H=[[1n],[0n,1n]];for(let n=2;n<=21;n++){let a=[0n,...H[n-1]];for(let i=0;i<H[n-2].length;i++)a[i]-=BigInt(n-1)*H[n-2][i];H.push(a)}
 const components={u:[[1,0,0,1,10],[0,1,0,1,10],[0,0,1,0,7]],t:[[1,0,1,0,7],[0,1,1,0,7],[0,0,0,1,-10]]};
 const mc=new Map();function moment(f,i,p,q,r){let key=[f,i,p,q,r].join(",");if(mc.has(key))return mc.get(key);let [a,b,c,h,k]=components[f][i];a+=p;b+=q;c+=r;h+=p+q;let out=zero;if(!(a%2||b%2||c%2)){let az=F(df(a-1)*df(b-1),df(a+b));out=scale(mul(az,ang(c/2,h)),BigInt(k)*df(p+q+r+1),10n)}mc.set(key,out);return out}
 function coeff(f,n){let a=zero;for(let i=0;i<3;i++)for(let x=0;x<=n;x++)for(let y=0;y<=n-x;y++){let z=n-x-y,[p,q,r]=components[f][i];if((x+p)%2||(y+q)%2||(z+r)%2)continue;let m=zero;
 for(let j=0;j<=x;j++)if(H[x][j])for(let k=0;k<=y;k++)if(H[y][k])for(let l=0;l<=z;l++)if(H[z][l])m=add(m,scale(moment(f,i,j,k,l),H[x][j]*H[y][k]*H[z][l]));
 a=add(a,scale(sq(m),1n,fac[x]*fac[y]*fac[z]));}
 return mul(a,f==="u"?scale(reciprocal(pi),2):sq(pi));}
 const rows=[];let p=scale(pi,1,4);for(let j=0;j<=10;j++){rows.push(["p",2*j+1,p]);p=scale(p,(2*j+1)**2,4*(j+1)*(j+2))}
 for(let f of ["u","t"])for(let n=f==="u"?1:0;n<=21;n+=2)rows.push([f,n,coeff(f,n)]);
 let count=0,above=0;const floors={u:{},t:{},p:{}};
 for(let [f,n,v] of rows){let a=floor(v[0]*D,S),b=floor(v[1]*D,S),e=BigInt(expected[f][n]);if(a!==e||b!==e)throw Error(`floor mismatch ${f} ${n} ${a} ${b} expected ${e}`);count++;if(v[1]*D<(e+1n)*S)above++;floors[f][n]=a.toString()}
 let wrong=scale(I[0],100,102);if(wrong[0]<=I[1][1])throw Error("boundary control");
 wrong=scale(sub(scale(J[1],302),scale(J[0],100)),1,102);if(wrong[0]<=J[2][1])throw Error("odd control");
 return {scaleBits:384,baseSeriesTerms:N,baseIntegrals:3,coefficientFloors:count,oneUnitOvershootsExcluded:above,directAngularOverlaps:overlaps,angularMoments:cache.size,cartesianMoments:mc.size,negativeControls:2,floors,scope:"author-side exact rational outward interval audit; not native or full theorem"};
}
const expected={
  "u": {
    "1": "843775272478878",
    "3": "86648646257136",
    "5": "28270417865409",
    "7": "13214467566529",
    "9": "7407573464252",
    "11": "4638408355714",
    "13": "3129944890889",
    "15": "2229252923239",
    "17": "1654000195589",
    "19": "1267145331070",
    "21": "996142259750"
  },
  "t": {
    "0": "720495566241476",
    "2": "135591426336315",
    "4": "46948152385052",
    "6": "23959632099996",
    "8": "14549249078194",
    "10": "9770807340983",
    "12": "7010824911703",
    "14": "5272620271026",
    "16": "4107411696986",
    "18": "3288489055610",
    "20": "2691171073891"
  },
  "p": {
    "1": "785398163397448",
    "3": "98174770424681",
    "5": "36815538909255",
    "7": "19174759848570",
    "9": "11744540407249",
    "11": "7927564774893",
    "13": "5709734153345",
    "15": "4307790499622",
    "17": "3365461327830",
    "19": "2701717565952",
    "21": "2216636457520"
  }
};
console.log(JSON.stringify(verify(expected),null,2));
