// Exact conditional ingress for the frozen one-shot family; no physical admission.
function ingress(head, prior, fresh=null) {
 const S=10n**60n, p=774264019n*10n**45n, a=S-p;
 const fl=(n,d)=>{if(d<=0n)throw Error("denominator");return n>=0n?n/d:-((-n+d-1n)/d)};
 const ce=(n,d)=>-fl(-n,d), max=(...v)=>v.reduce((x,y)=>x>y?x:y), min=(...v)=>v.reduce((x,y)=>x<y?x:y);
 const sqrtn=n=>{if(n<0n)throw Error("negative square root");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y;}};
 function dy(s){let m=/^([+-]?)0x([0-9a-f]+)(?:\.([0-9a-f]+))?p([+-]?\d+)$/i.exec(s);if(!m)throw Error("dyadic");let h=m[3]||"",e=Number(m[4])-4*h.length;if(!Number.isSafeInteger(e)||Math.abs(e)>4096)throw Error("exponent");let n=BigInt("0x"+m[2]+h)*(m[1]==="-"?-1n:1n);return e>=0?[n*2n**BigInt(e)*S,n*2n**BigInt(e)*S]:[fl(n*S,2n**BigInt(-e)),ce(n*S,2n**BigInt(-e))]}
 function rows(h){if(h.N!==2403||h.F!==1792||!Array.isArray(h.coefficients_hex)||h.coefficients_hex.length!==2404)throw Error("profile");return h.coefficients_hex.map((r,k)=>{if(!Array.isArray(r)||r.length!==2)throw Error("row");let l=dy(r[0]),u=dy(r[1]);if(l[1]>u[0] && r[0]!==r[1])throw Error("reversed or subgrid ordering");if(k%2===0&&(l[0]!==0n||u[1]!==0n))throw Error("parity");return [l[0],u[1]]})}
 const ref=rows(head);
 let w=0n;for(let k=1;k<=2403;k+=2)w+=ref[k][1]-ref[k][0];
 let sum=0n;for(let j=0;j<2048;j++)sum+=ce(S,BigInt(2405+2*j)**8n);
 sum+=ce(S,14n*6500n**7n);
 const root=sqrtn(sum*S)+1n;
 const WR=BigInt(prior.exact.WR), tau=BigInt(prior.exact.tau), pi=BigInt(prior.pi_interval[1]);
 if(prior.scale!==String(S)||prior.target!=="1.77966647401"||!prior.strict)throw Error("prior profile");
 const target=(n,d)=>ce(pi*d,2n*n);
 // Head-only one-shot margin: remove the exact old rational tail debit.
 // Treat the old checker as a bound for EVERY vector in the reference box;
 // retain its original E_head debit. Then apply the Lipschitz perturbation once.
 const base=WR+fl(a*tau,S);
 const bound=(e,C)=>{if(e<0n||C<0n)throw Error("negative budget");return base-ce(a*(e+ce(C*root,S)),S)};
 const E=10n**45n;
 let projection=null;
 if(fresh!==null){const f=rows(fresh);let e=0n;for(let k=1;k<=2403;k+=2)e+=max(0n,ref[k][0]-f[k][0],f[k][1]-ref[k][1]);projection=e+E}
 const caps=[["tight","177966647401",100000000000n],["fallback","17796664744",10000000000n]];
 const oldC=ce(847012311n*S,1024n), hybrid=823827n*S;
 const units=10n**42n;
 function maxE(t,C){let g=base-t-ce(a*ce(C*root,S),S);if(g<0n)return -1n;let q=fl(g*S,a*units);while(q>=0n&&bound(q*units,C)<t)q--;while(bound((q+1n)*units,C)>=t)q++;return q}
 function maxC(t,e){let lo=0n,hi=2000000n;while(lo<hi){let m=(lo+hi+1n)/2n;if(bound(e,m*S)>=t)lo=m;else hi=m-1n;}return lo}
 let out={width_ceil_e18:String(ce(w,units)),tail_root_upper_scaled:String(root),base_lower_scaled:String(base),targets:{}};
 for(const [label,n,d] of caps){let t=target(BigInt(n),d),e=maxE(t,oldC),h=maxE(t,hybrid),C0=maxC(t,E),Cw=maxC(t,w+E);
  if(e<0n||bound(e*units,oldC)<t||bound((e+1n)*units,oldC)>=t)throw Error("budget boundary");
  if(bound(w+E,Cw*S)<t||bound(w+E,(Cw+1n)*S)>=t){if(Cw!==0n)throw Error("cap boundary")}
  out.targets[label]={target:n+"/"+d,required_W_scaled:String(t),e_max_at_original_C4_e18:String(e),e_max_at_hybrid_C4_e18:String(h),C4_integer_max_at_E_head_only:String(C0),C4_integer_max_at_width_plus_E:String(Cw),reference_width_plus_E_passes_original_cap:bound(w+E,oldC)>=t,projection_passes_original_cap:projection===null?null:bound(projection,oldC)>=t};
 }
 out.fresh_projection_e18=projection===null?null:String(ce(projection,units));
 return out;
}

export { ingress };
