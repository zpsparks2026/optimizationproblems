// GPT-6.2: conditional exact ingress; no native or physical attestation.
function gate(head,prior,fresh=null,cap=null){
 const S=10n**60n,U=10n**42n,p=774264019n*10n**45n,a=S-p;
 const fl=(n,d)=>{if(d<=0n)throw Error("denominator");return n>=0n?n/d:-((-n+d-1n)/d)};
 const ce=(n,d)=>-fl(-n,d),max=(...v)=>v.reduce((x,y)=>x>y?x:y);
 const sqrtn=n=>{if(n<0n)throw Error("negative square root");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y;}};
 function dy(s){if(typeof s!=="string"||s.length>2048)throw Error("dyadic length");let m=/^([+-]?)0x([0-9a-f]+)(?:\.([0-9a-f]+))?p([+-]?\d+)$/i.exec(s);if(!m)throw Error("dyadic");let h=m[3]||"",e=Number(m[4])-4*h.length;if(!Number.isSafeInteger(e)||Math.abs(e)>8192)throw Error("exponent");let n=BigInt("0x"+m[2]+h)*(m[1]==="-"?-1n:1n);return [n,e]}
 function cmp([n,e],[m,f]){const k=Math.min(e,f),x=n<<BigInt(e-k),y=m<<BigInt(f-k);return x<y?-1:x>y?1:0}
 function scale([n,e],up){return e>=0?n*2n**BigInt(e)*S:(up?ce:fl)(n*S,2n**BigInt(-e))}
 const E={1792:10n**45n,1408:3602n*10n**46n};
 function rows(h,reference){if(h===null||typeof h!=="object"||h.N!==2403||!(h.F===1792||(!reference&&h.F===1408))||!Array.isArray(h.coefficients_hex)||h.coefficients_hex.length!==2404)throw Error("profile");return h.coefficients_hex.map((r,k)=>{if(!Array.isArray(r)||r.length!==2)throw Error("row");const l=dy(r[0]),u=dy(r[1]);if(cmp(l,u)>0)throw Error("reversed interval");if(k%2===0&&(l[0]!==0n||u[0]!==0n))throw Error("parity");return [scale(l,false),scale(u,true)]})}
 const ref=rows(head,true);
 let width=0n;for(let k=1;k<=2403;k+=2)width+=ref[k][1]-ref[k][0];
 let sum=0n;for(let j=0;j<2048;j++)sum+=ce(S,BigInt(2405+2*j)**8n);sum+=ce(S,14n*6500n**7n);
 const root=sqrtn(sum*S)+1n;
 if(prior.scale!==String(S)||prior.target!=="1.77966647401"||prior.strict!==true)throw Error("prior profile");
 const WR=BigInt(prior.exact.WR),tau=BigInt(prior.exact.tau),pi=BigInt(prior.pi_interval[1]);
 const base=WR+fl(a*tau,S);
 const bound=(e,C)=>{if(e<0n||C<0n)throw Error("negative budget");return base-ce(a*(e+ce(C*root,S)),S)};
 const oldC=ce(847012311n*S,1024n),hybrid=823827n*S;
 function capScaled(x){if(x===null)return null;if(typeof x!=="string"||!(/^\d{1,20}\/[1-9]\d{0,20}$/).test(x))throw Error("cap rational");const [n,d]=x.split("/").map(BigInt);return ce(n*S,d)}
 const C=capScaled(cap);
 let distance=null,projection=null;
 if(fresh!==null){const f=rows(fresh,false);distance=0n;for(let k=1;k<=2403;k+=2)distance+=max(0n,ref[k][0]-f[k][0],f[k][1]-ref[k][1]);projection=distance+E[fresh.F]}
 function maxE(t,c){if(bound(0n,c)<t)return -1n;let lo=0n,hi=1n;while(bound(hi*U,c)>=t)hi*=2n;while(lo+1n<hi){let m=(lo+hi)/2n;if(bound(m*U,c)>=t)lo=m;else hi=m}if(bound(lo*U,c)<t||bound((lo+1n)*U,c)>=t)throw Error("budget boundary");return lo}
 function maxC(t,e){if(bound(e,0n)<t)return null;let lo=0n,hi=1n;while(bound(e,hi*S)>=t)hi*=2n;while(lo+1n<hi){let m=(lo+hi)/2n;if(bound(e,m*S)>=t)lo=m;else hi=m}if(bound(e,lo*S)<t||bound(e,(lo+1n)*S)>=t)throw Error("cap boundary");return String(lo)}
 const out={classification:"C only; numerical implications conditional on independent physical head and global C4 proof; cap argument not authenticated",reference_width_ceil_e18:String(ce(width,U)),fresh_F:fresh?.F??null,fresh_error_e18:fresh===null?null:String(ce(E[fresh.F],U)),fresh_distance_ceil_e18:distance===null?null:String(ce(distance,U)),fresh_total_e_ceil_e18:projection===null?null:String(ce(projection,U)),supplied_cap:cap,targets:{}};
 for(const [label,n,d] of [["tight",177966647401n,100000000000n],["fallback",17796664744n,10000000000n]]){
 const t=ce(pi*d,2n*n),g=maxE(t,oldC),j=maxE(t,hybrid);
 const budget=(b,f)=>b<0n?null:String(b-ce(E[f],U));
 out.targets[label]={target:`${n}/${d}`,old_cap_total_e_max_e18:String(g),hybrid_cap_total_e_max_e18:String(j),old_cap_distance_max_1792_e18:budget(g,1792),old_cap_distance_max_1408_e18:budget(g,1408),hybrid_cap_distance_max_1408_e18:budget(j,1408),C4_max_reference_width_plus_E1408:maxC(t,width+E[1408]),C4_max_fresh:projection===null?null:maxC(t,projection),passes_old_cap:projection===null?null:bound(projection,oldC)>=t,passes_supplied_cap:projection===null||C===null?null:bound(projection,C)>=t};
 }
 return out;
}
export { gate };
