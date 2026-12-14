function headError(phys,spec){
const N=spec.parameters.N,F=spec.parameters.F,M=60,L=40;
const ck=(x,m)=>{if(!x)throw Error(m)};
ck(N===1603&&F===1408&&phys.dimension===4,"profile");
const a64=new Float64Array(1),u32=new Uint32Array(a64.buffer);a64[0]=1;ck(u32[1]===0x3ff00000&&u32[0]===0,"endian");
function U(x){if(!Number.isFinite(x))throw Error("nonfinite upper "+x);if(x===0)return Number.MIN_VALUE;a64[0]=x;if(x>0){u32[0]++;if(!u32[0])u32[1]++}else{if(!u32[0])u32[1]--;u32[0]--}return a64[0]}
const D=x=>-U(-x),v=x=>[x,x],one=v(1),zero=v(0),pi=[3.141592653589793,3.1415926535897936];
const plus=(a,b)=>[D(a[0]+b[0]),U(a[1]+b[1])],neg=a=>[-a[1],-a[0]],sub=(a,b)=>plus(a,neg(b));
function mul(a,b){let x=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return [D(Math.min(...x)),U(Math.max(...x))]}
function div(a,b){ck(b[0]>0||b[1]<0,"division zero");return mul(a,[D(1/b[1]),U(1/b[0])])}
function sqrt(a){ck(a[0]>=0,"sqrt negative "+a);let l=Math.sqrt(a[0]),h=Math.sqrt(a[1]);while(l>0&&U(l*l)>a[0])l=D(l);while(D(h*h)<a[1])h=U(h);return [l,h]}
const su=x=>sqrt(v(x))[1],padd=(a,b)=>U(a+b),pmul=(a,b)=>U(a*b),pdiv=(a,b)=>U(a/b),psum=a=>a.reduce(padd,0),pnorm=a=>su(psum(a.map(x=>pmul(x,x))));
function expPoint(x){let s=x<0,a=Math.abs(x),m=0;while(a>.5){a*=.5;m++}let t=one,w=one;for(let k=1;k<=22;k++){t=div(mul(t,v(a)),v(k));w=plus(w,t)}w=[w[0],U(w[1]+1e-21)];for(let k=0;k<m;k++)w=mul(w,w);return s?div(one,w):w}
const exp=a=>[expPoint(a[0])[0],expPoint(a[1])[1]];
const sq=a=>mul(a,a),rec=a=>div(one,a);
function rat(s){let [n,d="1"]=String(s).split("/");n=Number(BigInt(n));d=Number(BigInt(d));return div([D(n),U(n)],[D(d),U(d)])}
const ab=a=>[a[0]<=0&&a[1]>=0?0:Math.min(Math.abs(a[0]),Math.abs(a[1])),Math.max(Math.abs(a[0]),Math.abs(a[1]))];
const powu=(x,n)=>{let z=1;for(let i=0;i<n;i++)z=pmul(z,x);return z};
const powOverFact=(x,n)=>{let z=1;for(let i=1;i<=n;i++)z=pmul(z,pdiv(x,i));return z};
const c=sqrt(div(v(2),pi)),Delta=div(mul(v(2),pi),v(L));
const amps=phys.outer_profile.map(x=>ab(rat(x.amplitude))),freq=phys.outer_profile.map(x=>rat(x.frequency));
const amp=amps.reduce(plus,zero),deriv=amps.map((x,i)=>mul(x,freq[i])).reduce(plus,zero);
let m60=1,m61=c[1];for(let k=2;k<=60;k+=2)m60=pmul(m60,k-1);for(let k=3;k<=61;k+=2)m61=pmul(m61,k-1);
let ph=0;for(let parity=0;parity<=1;parity++){let term=pmul(parity?m61:m60,parity?m61:m60);for(let j=parity;j<=N;j+=2){ph=padd(ph,term);if(j+2<=N)term=pmul(term,pdiv((j+M+1)**2,(j+1)*(j+2)))}}const phase=pmul(pmul(c[1],powOverFact(amp[1],M+1)),su(ph));
function mehler(t,a,da){
const invS=rec(sqrt(t))[1],mult=mul(c,rec(sqrt(sqrt(sub(one,sq(t))))))[1];
const root=Array.from({length:N+M+1},(_,i)=>i?pmul(su(i),invS):0),rr=Array.from({length:M+1},(_,i)=>i?pdiv(a[1],i):0);
let term=1,sum=1,partial=1;
for(let m=1;m<=M;m++){term=pmul(term,pmul(rr[m],root[m]));sum=padd(sum,term);if(m<M)partial=padd(partial,term)}
let res=[pmul(mult,padd(sum,pmul(da[1],partial)))],tp=1;
for(let j=1;j<=N;j++){let tm=pdiv(tp,sqrt(v(j))[0]),ss=tm;for(let m=1;m<=M;m++){tm=pmul(tm,pmul(rr[m],root[j+m-1]));ss=padd(ss,tm)}res.push(pmul(mult,ss));tp=pmul(tp,invS)}
return res}
const t=rat("997/1000"),beta=rat("1/3"),ap=plus(one,t),base=mehler(t,amp,deriv);
const ell=ab(rat(phys.linear)),sines=phys.sine_coefficients.map(x=>ab(rat(x))),step=ab(rat(phys.frequency_step)),ws=sines.map((_,i)=>mul(step,v(i+1)));
const variance=mul(v(4),sq(ell)),Da=mul(v(4),sines.reduce(plus,zero)),sig=sqrt(variance);
const Ca=div(mul(beta,sq(Da)),mul(mul(v(2),ap),sub(one,beta)));
const cL=div(mul(beta,v(L*L)),mul(v(2),plus(ap,mul(v(2),mul(beta,variance)))));
const mu=sqrt(div(mul(beta,variance),mul(v(2),ap))),e3=exp(neg(mul(v(3),cL))),ec=exp(sub(Ca,cL));
ck(mul(v(2),e3)[1]<1,"alias convergence");
const alias0=div(mul(mul(mul(v(2),plus(plus(Da,sig),mul(mu,v(L)))),ec),v(base[0])),sub(one,mul(v(2),e3)))[1];
const aliasFactor=div(mul(v(2),ec),sub(one,e3))[1],aliases=base.map((x,i)=>i?pmul(aliasFactor,x):alias0);
const hx=rat("1/640"),yx=rat("1/8"),T=mul(v(F),Delta);
const denStrip=sub(exp(div(mul(mul(v(2),pi),yx),hx)),one);
const gx=div(mul(v(2),exp(div(sq(yx),v(2)))),denStrip);
let DN=1,tr=1;for(let k=0;k<N;k++){tr=pmul(tr,pmul(pdiv(N-k,(k+1)**2),sq(yx)[1]));DN=padd(DN,tr)}
const mass=sqrt(mul(plus(one,gx),plus(one,mul(gx,[0,DN]))))[1];
let Bim=mul(ell,yx);for(let i=0;i<sines.length;i++){let x=mul(ws[i],yx);Bim=plus(Bim,mul(sines[i],div(sub(exp(x),exp(neg(x))),v(2))))}
const xstrip=div(mul(mul(v(2),v(su(DN))),exp(plus(div(sq(yx),v(2)),mul(T,Bim)))),denStrip)[1];
const ztail=div(v(32),sqrt(mul(v(2),ap)));
const erfcU=div(exp(neg(sq(ztail))),mul(sqrt(pi),ztail))[1];
const tquart=rec(sqrt(sqrt(sub(one,sq(t)))))[1],tpow=powu(rec(sqrt(t))[1],N);
const xtail=pmul(pmul(pmul(tquart,tpow),sqrt(ap)[1]),erfcU);
const xbin=pmul(mass,powOverFact(mul(T,rat("1/100"))[1],73));
const eta=pmul(su(N+1),padd(padd(xstrip,xtail),xbin));
const tensor=padd(padd(pmul(4,eta),pmul(6,powu(eta,2))),padd(pmul(4,powu(eta,3)),powu(eta,4)));
let harm=0;for(let k=1;k<=F;k++)harm=padd(harm,pdiv(1,k));
const innerF=pmul(pmul(pmul(pmul(c[1],Delta[1]),F),sqrt(ap)[1]),tensor);
const inner=base.map((x,i)=>i?pmul(innerF,x):pmul(pmul(pmul(pmul(c[1],sqrt(ap)[1]),base[0]),harm),tensor));
const ts=["90/100","94/100","96/100","98/100","99/100","995/1000","998/1000"],ys=["15/100","25/100","35/100","45/100","55/100","70/100"];
let best=Array(N+1).fill(Infinity),winning=Array(N+1).fill(""),grid=0;
for(let ts0 of ts)for(let ys0 of ys){
const tt=rat(ts0),y=rat(ys0);let aa=zero,dd=zero;
for(let i=0;i<amps.length;i++){let x=mul(freq[i],y),co=div(plus(exp(x),exp(neg(x))),v(2));aa=plus(aa,mul(amps[i],co));dd=plus(dd,mul(mul(amps[i],freq[i]),co))}
const factor=mul(div(sqrt(plus(one,tt)),v(2)),exp(div(sq(y),mul(v(2),sub(one,tt)))));
const ey=div(exp(neg(mul(mul(y,v(F+1)),Delta))),sub(one,exp(neg(mul(y,Delta)))));
const mc=mehler(tt,aa,dd),fac=mul(mul(mul(mul(v(2),c),Delta),factor),ey)[1],den0=mul(v(F+1),Delta)[0];grid++;
for(let j=0;j<=N;j++){let x=pmul(fac,mc[j]);if(j===0)x=pdiv(x,den0);if(x<best[j]){best[j]=x;winning[j]=ts0+"|"+ys0}}
}
const integ=pnorm(aliases.map((x,i)=>padd(padd(x,best[i]),inner[i]))),delta=padd(phase,integ),E=pmul(pmul(div(pi,v(2))[1],delta),padd(2,delta)),target=rat(spec.parameters.E_head_upper)[0];
ck(E<target,"head error failed: "+E);
const counts={};for(let s of winning)counts[s]=(counts[s]||0)+1;
return {E_head_upper:E,phase_upper:phase,alias_l2_upper:pnorm(aliases),freq_l2_upper:pnorm(best),inner_l2_upper:pnorm(inner),xstrip_upper:xstrip,xtail_upper:xtail,xbin_upper:xbin,eta_upper:eta,delta_upper:delta,target,grid_choices:grid,frequency_degrees:best.length,winning_counts:counts,strict_pass:true,reject_1e_minus_15:E>=1e-15,scope:"fresh source-linked outward scalar arithmetic for Du/Peng projected analytic head-error formula only; not physical coefficient computation or independent proof of all Appendix A assumptions"}
}
import fs from 'node:fs';
console.log(JSON.stringify(headError(JSON.parse(fs.readFileSync(process.argv[2],'utf8')),JSON.parse(fs.readFileSync(process.argv[3],'utf8'))),null,2));
