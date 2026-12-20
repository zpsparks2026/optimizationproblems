function compute(head,prior){
 const S=10n**60n, abs=x=>x<0n?-x:x, mn=(...v)=>v.reduce((a,b)=>a<b?a:b), mx=(...v)=>v.reduce((a,b)=>a>b?a:b);
 const fl=(a,b)=>{if(b<=0n)throw Error("den");return a>=0n?a/b:-((-a+b-1n)/b)},ce=(a,b)=>-fl(-a,b);
 const iv=(a,b=1n)=>[fl(a*S,b),ce(a*S,b)], add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
 const mul=(a,b)=>{let v=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[fl(mn(...v),S),ce(mx(...v),S)]};
 const div=(a,b)=>{if(b[0]<=0n)throw Error("den interval");return mul(a,[fl(S*S,b[1]),ce(S*S,b[0])])};
 const sq=a=>[a[0]<=0n&&a[1]>=0n?0n:fl(mn(a[0]**2n,a[1]**2n),S),ce(mx(a[0]**2n,a[1]**2n),S)];
 const root=x=>{if(x<0n)throw Error("sqrt");if(x<2n)return x;let z=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let y=(z+x/z)/2n;if(y>=z)return z;z=y}};
 const sqrt=a=>[root(a[0]*S),root(a[1]*S)+1n];
 const atan=(n,k)=>{let t=iv(0n);for(let j=0;j<k;j++){let v=iv(1n,n**BigInt(2*j+1)*BigInt(2*j+1));t=add(t,j%2?neg(v):v)}let z=iv(1n,n**BigInt(2*k+1)*BigInt(2*k+1));return add(t,k%2?[-z[1],0n]:[0n,z[1]])};
 const pi=sub(mul(iv(16n),atan(5n,50)),mul(iv(4n),atan(239n,20))), phi0=div(iv(1n),sqrt(mul(iv(2n),pi)));
 const gauss=(a,b)=>{if(a<=0n||a>=4n*b)throw Error("gauss");let u=iv(a*a,2n*b*b),v=iv(1n),e=iv(0n),i=iv(0n);for(let j=0;j<160;j++){let q=div(v,iv(BigInt(2*j+1)));e=add(e,j%2?neg(v):v);i=add(i,j%2?neg(q):q);v=div(mul(v,u),iv(BigInt(j+1)))}return[mul(phi0,add(e,[0n,v[1]])),mul(mul(phi0,iv(a,b)),add(i,[0n,div(v,iv(321n))[1]]))]};
 const dy=s=>{let m=/^([+-]?)0x([0-9a-f]+)(?:\.([0-9a-f]+))?p([+-]?\d+)$/i.exec(s);if(!m)throw Error("dyadic");let f=m[3]||"",e=Number(m[4])-4*f.length,n=BigInt("0x"+m[2]+f)*(m[1]==="-"?-1n:1n);if(!Number.isSafeInteger(e)||Math.abs(e)>4096)throw Error("dyadic exponent");return e>=0?iv(n*2n**BigInt(e)):iv(n,2n**BigInt(-e))};
 const dec=s=>{if(!/^\d+\.\d+$/.test(s))throw Error("decimal");let [a,b]=s.split(".");return iv(BigInt(a+b),10n**BigInt(b.length))[0]};
 const H=(A,B,N)=>{let h=[1n,A],p=[1n,B];for(let n=1;n<N;n++){h.push(A*h[n]-BigInt(n)*B*B*h[n-1]);p.push(p[n]*B)}return{h,p}};
 const norm=(h,n,sf)=>{let a=h.h[n]*S*S,b=h.p[n];return[fl(a,b*(a<0n?sf:sf+1n)),ce(a,b*(a<0n?sf+1n:sf))]};
 if(head.N!==1603||head.F!==1408||head.coefficients_hex.length!==1604)throw Error("head profile");
 const gamma=dec(prior.certified_W_D_lower_bound_decimal);if(gamma!==dec("0.882635040047688"))throw Error("gamma");
 const p=iv(774264019n,10n**15n),one=iv(1n),v=iv(1n,4n),a=iv(423n,1000n), d=sub(v,one);
 const [fa,ia]=gauss(423n,1000n),[fb,ib]=gauss(163n,50n),[fc,ic]=gauss(38223n,10000n);
 const L1=mul(mul(iv(2n),pi),sq(add(div(ia,a),mul(d,sub(fb,fc)))));
 const Ltot=mul(div(pi,iv(2n)),add(add(div(mul(iv(2n),sub(ia,mul(a,fa))),sq(a)),sub(one,mul(iv(2n),ia))),mul(sub(sq(v),one),mul(iv(2n),sub(ic,ib)))));
 const ha=H(423n,1000n,1602),hb=H(163n,50n,1602),hc=H(38223n,10000n,1602);
 let fact=1n,M=0n,negCount=0,rows=[];
 const targets=[[177966647401n,100000000000n,"strong"],[17796664744n,10000000000n,"fallback"]];
 const E=iv(2n,10n**15n)[1], ep=mul(sub(one,p),[0n,E])[1];
 for(let k=1;k<=1603;k++){fact*=BigInt(k);let [lo,hi]=head.coefficients_hex[k].map(dy);if(lo[0]>hi[1])throw Error("inverted");if(k<3||k%2===0)continue;
 if(hi[1]<0n){negCount++;let sf=root(fact*S*S);let x=neg(div(mul(fa,norm(ha,k-2,sf)),a)),y=mul(d,sub(mul(fb,norm(hb,k-1,sf)),mul(fc,norm(hc,k-1,sf))));let L=mul(mul(iv(2n),pi),sq(add(x,y)));M+=mn(mul(sub(one,p),[-hi[1],-hi[1]])[0],mul(p,L)[0]);}
 if([221,401,801,1603].includes(k)){let w=add(mul(sub(one,p),[gamma,gamma]),mul(p,sub(mul(iv(2n),L1),Ltot)))[0]+2n*mx(0n,M-ep);rows.push({k,negCount,W:String(w),overlap:String(M),targets:targets.map(([n,d,t])=>({t,strict:2n*n*w>pi[1]*d,marginW:String(w-ce(pi[1]*d,2n*n))}))})}
 }
 return {S:String(S),gamma:String(gamma),E:String(E),p:String(p[0]),piUpper:String(pi[1]),L1:L1.map(String),Ltot:Ltot.map(String),rows};
}
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
const [headPath,certPath]=process.argv.slice(2);if(!headPath||!certPath)throw Error('usage: node cited.mjs DU_CPU.json TIR_CERT.json');
const h=readFileSync(headPath),c=readFileSync(certPath);for(const [v,w] of [[h,'ee9cca7c93460020d03d04ac35974d4b6fd594800507cbe8d52365233eea21df'],[c,'0dfa6b98215b7460a7d792f87677ccae827fa128890ced93f86a8d3dfd3102d7']])if(createHash('sha256').update(v).digest('hex')!==w)throw Error('SHA256 mismatch');
console.log(JSON.stringify(compute(JSON.parse(h),JSON.parse(c)),null,2));
