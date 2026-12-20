function check(T,C){
 const ok=(b,m)=>{if(!b)throw Error(m)};
 const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
 const f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);ok(b>0n,"positive denominator");let g=gcd(a,b);return [a/g,b/g]};
 const add=(x,y)=>f(x[0]*y[1]+y[0]*x[1],x[1]*y[1]), sub=(x,y)=>add(x,[-y[0],y[1]]),mul=(x,y)=>f(x[0]*y[0],x[1]*y[1]),div=(x,y)=>f(x[0]*y[1],x[1]*y[0]),cmp=(x,y)=>x[0]*y[1]-y[0]*x[1],s=x=>x.map(String).join("/"),pc=x=>x.toString(2).split("1").length-1;
 function weight(mask,i){
   ok(Number.isInteger(mask)&&mask>=0&&mask<512&&i>=0&&i<9&&!(mask&(1<<i))&&pc(mask)<=4,"edge shape");
   let k=0,N=1n;for(let j=0;j<9;j++){let on=(mask>>j)&1;N*=on?16n-(1n<<BigInt(k)):1n<<BigInt(k);k+=on}
   return f(31n*N,32n*16n**9n*(1n<<BigInt(i+1-pc(mask&((1<<i)-1)))));
 }
 const edges=[...T.stars.flatMap(([side,mask,arms],star)=>arms.map(i=>({mask:mask-side*(1<<i),i,star}))),...C.extra_base.map(([mask,i],extra)=>({mask,i,extra}))];
 ok(T.stars.length===187&&edges.length===423&&C.extra_base.length===23&&new Set(edges.map(e=>e.mask+":"+e.i)).size===423,"distinct actual edges");
 let min=edges[0],wm=weight(min.mask,min.i);for(let e of edges){let v=weight(e.mask,e.i);if(cmp(v,wm)<0n){wm=v;min=e}}
 ok(s(wm)==="31/70368744177664","frozen minimum");
 const eps=f(1n,1n<<40n),one=f(1),zero=f(0);
 const adequate=(b,ep,w)=>cmp(f(257n,1n<<BigInt(b)),mul(ep,w))<=0n;
 let b=8;while(!adequate(b,eps,wm))b++;ok(b===90,"fixed auxiliary size");
 const tests={b89_rejected:!adequate(b-1,eps,wm),half_epsilon_rejected:!adequate(b,f(1n,1n<<41n),wm),half_wmin_rejected:!adequate(b,eps,div(wm,f(2)))};
 ok(Object.values(tests).every(Boolean),"negative controls");
 // Exponents of s=1-eps, not numerical rate values. The only degraded inputs are enhanced xi_j.
 for(const j of [85,107,141,182,250,639,3327])ok(Number.isInteger(C.jB[j])&&C.jB[j]>1,"enhanced width");
 const mix=(a,b,j,e)=>add(add(mul(f(j-1,j),a),mul(f(1,j),b)),f(e,j));
 let o=mix(zero,zero,182,1),cc=mix(zero,zero,250,1),n=mix(cc,zero,639,1),mid=mix(zero,zero,107,1),m=mix(n,mid,141,1),sp=mix(mix(zero,zero,85,1),zero,37,0);
 let [x,y,p,u,v,rr]=[5226272,4970677,51047286,16779382,33515325,116058277].map(a=>f(a,100000000));
 let zet=f(1,3327),d=div(sub(one,zet),add(one,rr)),e=mul(d,rr),H=add(mul(d,u),mul(zet,v)),R=div(add(mul(e,sub(one,p)),mul(H,sub(one,mul(sub(one,mul(f(2),y)),p)))),mul(sub(one,mul(f(2),x)),p));
 let norm=add(one,add(H,R)),pi=[div(R,norm),div(H,norm),div(one,norm)],bm=add(mul(pi[0],sub(one,mul(f(2),x))),mul(pi[1],sub(one,mul(f(2),y))));
 ok(cmp(mul(pi[2],add(mul(sub(one,p),e),H)),mul(bm,p))===0n,"stationarity");
 let Lo=add(add(mul(f(5),sub(sub(one,pi[2]),bm)),mul(bm,add(f(2),p))),mul(pi[2],add(add(mul(e,add(f(2),p)),mul(d,sub(one,u))),mul(zet,sub(one,v)))));
 let Lt=mul(f(3),mul(pi[2],zet)),Lm=sub(sub(f(5),Lo),Lt);ok([Lo,Lm,Lt].every(x=>cmp(x,zero)>0n)&&s(add(add(Lo,Lm),Lt))==="5/1","leaf proportions");
 let total=add(add(add(mul(Lo,o),mul(Lm,m)),mul(Lt,sp)),mul(pi[2],zet));
 let logLoss=mul(total,div(eps,sub(one,eps))),margin=f("716596765850049900770748524633694975925284985314266564383913132517866167750575829","448225665566085632908982938764284107920865808310236671377408000000000000000000000000000");
 ok(cmp(total,f(1,20))<0n&&cmp(logLoss,f(1,10000000000000n))<0n&&cmp(sub(margin,logLoss),f(1,1000000))>0n,"margin survives");
 tests.false_loss_1e_14_rejected=cmp(logLoss,f(1,100000000000000n))>0n;
 ok(tests.false_loss_1e_14_rejected,"false precision negative");
 return {edges:edges.length,minimum_edge:min,minimum_weight:s(wm),auxiliary_per_sign:b,relative_error:s(div(f(257n,1n<<BigInt(b)),wm)),epsilon:s(eps),loss_exponents:{ordinary:s(o),fan:s(cc),outer_marked:s(n),middle_marked:s(mid),marked:s(m),special:s(sp)},leaf_proportions:[Lo,Lm,Lt].map(s),total_loss:s(total),total_loss_decimal:Number(total[0])/Number(total[1]),log_loss_upper:s(logLoss),log_loss_decimal:Number(logLoss[0])/Number(logLoss[1]),remaining_margin_lower:s(sub(margin,logLoss)),negative_controls:tests};
}
if(require.main===module){
 const fs=require("fs"),crypto=require("crypto");
 function read(path,sha){let b=fs.readFileSync(path);if(crypto.createHash("sha256").update(b).digest("hex")!==sha)throw Error("raw SHA256 mismatch");return JSON.parse(b)}
 console.log(JSON.stringify(check(read(process.argv[2],"d16da24a2cca4162cc6371b3d47009007a584d21e3bf7f8b7e1f9d9999afee8f"),read(process.argv[3],"7c3db033aef5bfec777d50e45396cf9d45deb0a319d19aa9415174da94bb2b17")),null,2));
}
module.exports=check;
