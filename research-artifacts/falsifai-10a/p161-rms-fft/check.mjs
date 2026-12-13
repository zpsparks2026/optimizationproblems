function check(){
 const abs=x=>x<0n?-x:x;function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}
 function R(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<=0n)throw Error("den");let g=gcd(n,d);return[n/g,d/g]}
 const add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>{if(b[0]<=0n)throw Error("den");return R(a[0]*b[1],a[1]*b[0])},pow=(a,k)=>R(a[0]**BigInt(k),a[1]**BigInt(k)),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],sum=xs=>xs.reduce(add,R(0)),floor=a=>{if(a[0]<0n)throw Error("negative");return a[0]/a[1]},ceil=a=>floor(a)+(a[0]%a[1]===0n?0n:1n),str=a=>`${a[0]}/${a[1]}`,approx=a=>Number(a[0])/Number(a[1]);
 let checks=0;const ok=(p,name)=>{if(!p)throw Error(name);checks++};
 const Q=2n**62n,L=8192n,N=1401n,F=2100n,J=(N+1n)*(N+3n)/4n,H=2n**80n;
 const s=R(14142135623730951n,10n**16n),tau=R(1,Q),one=R(1),a=add(one,tau);
 ok(lt(R(2),pow(s,2)),"sqrt2 upper");ok((N+1n)<38n**2n&&L===2n**13n&&L>=4n*N+1n,"degree/nonwrap");
 let D=R(38);
 for(let k=0;k<13;k++)D=sum([mul(a,D),R(501,500),pow(s,12-k)]);
 ok(lt(D,R(270)),"RMS forward");
 // Uniform guard and nonlinear Lipschitz, inherited input norm and component error.
 let u=tau;
 for(let k=0;k<13;k++)u=add(mul(add(R(2),tau),u),mul(R(3),tau));
 ok(lt(add(R(501,500),u),R(101,100)),"uniform spectrum");
 ok(lt(mul(R(4),pow(R(101,100),3)),R(21,5)),"fourth Lipschitz");
 ok(lt(add(mul(R(21,5),R(270)),R(4)),R(1140)),"spectral RMS");
 ok(lt(add(mul(R(2),pow(R(101,100),2)),add(tau,R(1))),R(4)),"two rounded squares");
 ok(lt(add(pow(R(101,100),4),mul(R(4),tau)),R(11,10)),"inverse spectrum guard");
 let inv=R(0);for(let k=0;k<13;k++)inv=add(mul(a,inv),mul(R(3),tau));
 ok(lt(inv,mul(R(50),tau)),"inverse rounding");
 const E=38n*1140n+(N+1n)*50n,old=6918612n;
 ok(E===113420n&&E<old,"coefficient error");
 const eta=add(R(2,10n**14n),R(1,10n**22n));
 ok(lt(pow(add(one,eta),2),R(501,500)),"exact pair mass");
 ok(lt(add(pow(add(one,eta),2),R(N+1n,2n*Q)),R(1001,1000)),"rounded pair mass");
 ok(lt(add(pow(R(501,500),4),R(E,Q)),R(101,100)),"aggregate V guard");
 const agg=sum([R((F+1n)**2n*(N+1n)*101n,200n*Q),R((F+1n)**2n*J,2n*H),R(J+701n,2n*Q)]);
 const ecomp=R(331162n,Q),prim=R(1,10n**10n),tail=R(324724556280n,10n**18n),K=R(177966890n,10n**8n);
 function atan(q){let x=R(0);for(let k=0;k<40;k++)x=add(x,R(k%2?-1:1,BigInt(2*k+1)*BigInt(q)**BigInt(2*k+1)));return[x,add(x,R(1,81n*BigInt(q)**81n))]}
 const [al,au]=atan(5),[bl,bu]=atan(239),piL=sub(mul(R(16),al),mul(R(4),bu)),piU=sub(mul(R(16),au),mul(R(4),bl));
 ok(lt(R(314159,100000),piL)&&lt(piL,piU)&&lt(piU,R(314160,100000)),"pi bracket");
 function gates(e){
 const prod=sum([R(17000n*e,Q),agg,ecomp,prim]);
 const full=sum([div(one,K),prod,div(mul(R(2),tail),piL)]);
 const min=floor(mul(R(Q),full))+1n;
 const low=R(88263549958282n,10n**14n);
 const high=sub(div(mul(R(2),sub(sub(low,div(piU,mul(R(2),K))),tail)),piU),prod);
 const max=ceil(mul(R(Q),high))-1n;
 ok(lt(full,R(min,Q))&&!lt(full,R(min-1n,Q)),"strict full boundary");
 ok(lt(R(max,Q),high)&&!lt(R(max+1n,Q),high),"strict high boundary");
 return{min,max,prod};
 }
 const prev=gates(old),now=gates(E),delta=17000n*(old-E);
 ok(prev.min===2591317930427582545n&&prev.max===3250657183448n,"prior gate exact match");
 ok(prev.min-now.min===delta&&now.max-prev.max===delta,"exact gate shift");
 ok(lt(sum([prim,R(17000n*E,Q),agg]),R(1,2)),"conditional output mass guard");
 // Four deliberately false claims: smaller forward/FFT caps, tighter mass cap, one-unit raw threshold.
 let red=0;for(const falseClaim of [lt(D,R(267)),E<113419n,lt(add(pow(R(501,500),4),R(E,Q)),R(1008,1000)),now.min===prev.min-delta-1n]){if(falseClaim)throw Error("red control unexpectedly true");red++}
 return {scope:"Conditional RMS analytical refinement only, no actual production or native evidence",checks,red_controls:red,forward_RMS_Q_upper:270,forward_RMS_Q_outward_upper_1e12:String(ceil(mul(D,R(10n**12n)))),spectral_RMS_Q_upper:1140,retained_l1_Q_upper:String(E),old_retained_l1_Q_upper:String(old),improvement_factor:approx(R(old,E)),normalized_allowance_reduction:approx(R(delta,Q)),scaled_allowance_reduction_lower:approx(mul(div(piL,R(2)),R(delta,Q))),old_raw_head_gate:String(prev.min),new_raw_head_gate:String(now.min),old_high_abs_max:String(prev.max),new_high_abs_max:String(now.max),shift_Q_units:String(delta),normalized_total_error_upper:approx(now.prod),prior_tail:"324724556280/1000000000000000000",actual_head:null};
}
console.log(JSON.stringify(check(),null,2));
