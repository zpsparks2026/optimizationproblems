console.log(JSON.stringify((function audit(){
 const c={clockControls:0,physicalMasks:0,nonphysicalIntegralMasks:0,recurrenceEdges:0,filterEdges:0,integerThresholdChecks:0,twoSidedChecks:0,oneSidedChecks:0,thueMorseChecks:0,scalarGuards:0,rationalNegativeControls:0};
 const ok=(x,m)=>{if(!x)throw Error(m)};
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const T=v=>[2n*v.at(-1),...v.slice(0,-1)];
 const D=v=>T(v).map((x,i)=>x-v[i]);
 const shift=(v,h)=>{for(let i=0;i<h;i++)v=T(v);return v};
 const diff=(v,h)=>shift(v,h).map((x,i)=>x-v[i]);
 const affine=(v,m,k)=>v.map((x,i)=>{const j=(i+m-k%m)%m; const d=(k+j-i)/m;return (2n**BigInt(d))*v[j]-3n*x});
 const equal=(x,y)=>x.every((v,i)=>v===y[i]);
 const rootBounds=m=>{const B=1n<<96n, target=2n*B**BigInt(m);let lo=B,hi=2n*B;while(hi-lo>1n){let a=(hi+lo)/2n;if(a**BigInt(m)<target)lo=a;else hi=a}ok(lo**BigInt(m)<target&&hi**BigInt(m)>=target,"root bounds");return {B,lo,hi}};
 const wBounds=(v,r)=>{const m=v.length, {B,lo,hi}=r;let l=0n,u=0n;for(let i=0;i<m;i++){let x=v[i], a=lo**BigInt(i)*B**BigInt(m-1-i),b=hi**BigInt(i)*B**BigInt(m-1-i);l+=x*(x>=0n?a:b);u+=x*(x>=0n?b:a)}return [l,u,B**BigInt(m-1)]};
 const check=(g,q,m,k,R,root)=>{ok(equal(affine(g,m,k),q.map(x=>R*x)),"filtered recurrence");c.filterEdges+=m;const [l,u,B]=wBounds(g,root);if(g.every(x=>x%R===0n)&&l>0n){c.integerThresholdChecks++;if(u<BigInt(m)*R*B){ok(q.some(x=>x<=-3n),"one-sided");c.oneSidedChecks++}if(u<R*B){ok(g.some(x=>x>0n)&&g.some(x=>x<0n),"both signs");ok(q.some(x=>x>=3n)&&q.some(x=>x<=-3n),"both forcing extremes");c.twoSidedChecks++}}return [l,u,B]};
 const lift=(m,k,f)=>{const R=(1n<<BigInt(k))-3n**BigInt(m);let U=[];for(let i=0;i<m;i++){let a=0n,S=0,j=i;for(let t=0;t<m;t++){a+=3n**BigInt(m-1-t)*(1n<<BigInt(S))*f[j];let j2=(j+m-k%m)%m;S+=(k+j2-j)/m;j=j2}ok(S===k&&j===i,"clock");U.push(a)}ok(equal(affine(U,m,k),f.map(x=>R*x)),"lift");c.recurrenceEdges+=m;return [U,R]};
 for(let m=3;m<=15;m++)for(let k=Math.floor(1.5*m)+1;k<2*m;k++){if(gcd(m,k)!==1||(1n<<BigInt(k))<=3n**BigInt(m)+1n)continue;const root=rootBounds(m);c.clockControls++;const b=k-m;for(let mask=0;mask<(1<<(b-1));mask++){const f=Array.from({length:m},(_,i)=>1n+BigInt(i>0&&i<b?((mask>>(i-1))&1):0));const [U,R]=lift(m,k,f);c.physicalMasks++;let g=U,q=f;for(let r=1;r<=8;r++){g=D(g);q=D(q);check(g,q,m,k,R,root)}}
 // Synthetic integer states guarantee genuine integral controls, not Collatz claims.
 for(let j=0;j<12;j++){let U=Array.from({length:m},(_,i)=>BigInt(1+((i*i+7*i*j+3*j)%23)));let f=affine(U,m,k),g=U,q=f;for(let r=1;r<=14;r++){g=D(g);q=D(q);check(g,q,m,k,1n,root)}}
 }
 {const m=5,k=8,f=[1n,1n,2n,2n,1n],root=rootBounds(m);let [g,R]=lift(m,k,f),q=f;ok(g.every(x=>x%R===0n),"nonphysical control");c.nonphysicalIntegralMasks++;for(let r=1;r<=14;r++){g=D(g);q=D(q);check(g,q,m,k,R,root)}}
 // Thue-Morse expansion, ordinary no-wrap support, and variation bound.
 for(let n=1;n<=8;n++){let a=[1n];for(let j=0;j<n;j++)a=[...a.map(x=>-x),...a];let sum=0n;for(let x of a){sum+=x;ok(sum>=-1n&&sum<=1n,"prefix");c.thueMorseChecks++}ok(sum===0n,"zero");for(let i=0;i<a.length;i++)for(let j=i;j<a.length;j++){let s=a.slice(i,j+1).reduce((p,x)=>p+x,0n);ok(s>=-2n&&s<=2n,"interval");c.thueMorseChecks++}}
 for(const [m,k] of [[67,107],[71,113],[83,132]]){const f=Array(m).fill(1n),root=rootBounds(m);let [g,R]=lift(m,k,f),q=f;g=D(g);q=D(q);for(let j=0;j<4;j++){g=diff(g,2**j);q=diff(q,2**j)}const [l,u,B]=check(g,q,m,k,R,root);ok(l>0n&&u<R*B,"negative control threshold");ok(q.every(x=>x>=-1n&&x<=1n),"bounded forcing");ok(g.some(x=>x%R!==0n),"nonintegrality");c.rationalNegativeControls++}
 for(const b of [151*9<32768, 17*9<8*32768-18, 16*20<3*32768, 6*8<7*32768, 4<6, 2**14*4/3<2**15]){ok(b,"scalar");c.scalarGuards++}
 return c;
})(),null,2));
