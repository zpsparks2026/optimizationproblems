function audit(params={N:2403,F:1792,H:20481,T:4,nonzero:80,underflow:true,primitive:4,margin:22687979}){
const b=n=>1n<<BigInt(n), eta=b(1022), U=b(52),N=BigInt(params.N),F=BigInt(params.F),H=BigInt(params.H),T=BigInt(params.T),Pcount=BigInt(params.nonzero),init=BigInt(params.primitive);const checks=[];
function req(c,name){if(!c)throw Error(name);checks.push(name)}
req(N===2403n&&F===1792n&&H===20481n&&T===4n&&Pcount===80n,"archived source shape");
req(params.underflow===true&&init===4n,"normal rounding and subnormal deficit profile");
const mk=(m,e)=>({m,e});const exp=x=>x.toString(2).length-1;const out={};
function keep(k,v){req(v.m<b(512),k+" magnitude <2^512");req(v.e<eta,k+" deficit <1");out[k]={M:v.m.toString(),E:v.e.toString(),magnitude_strict_power:exp(v.m)+1,deficit_units_strict_power:exp(v.e)+1};return v}
function mul(a,c){req(a.e*c.e<=eta,"quadratic deficit <=eta");return mk(2n*(a.m*c.m+1n),a.m*c.e+c.m*a.e+1n+a.m+c.m+4n)}
function add(a,c){return mk(2n*(a.m+c.m+1n),a.e+c.e+4n)}
function sum(a,n){req(2n*n<U,"sum rounding inflation <2");return mk(2n*(n*(a.m+1n)+1n),n*(a.e+4n))}
function scale(a,s){return mul(a,mk(s,0n))}
function optional(a,c){const d=mul(a,c),skip=(a.e+1n)*(c.m+1n);return mk(d.m,d.e>skip?d.e:skip)}
const psi=mk(2n,init),phase=psi,scalar=mk(b(32),init),delta=mk(1n,init);
const f=keep("feature",sum(mul(psi,phase),H+T));req(f.m<b(19),"feature fits prior 2^19 ceiling");const ff=mk(b(19),f.e);
const K0=mul(ff,ff),K=keep("K",mk(K0.m,K0.e+1n));
const square=a=>add(scale(sum(mul(a,a),1202n),2n),mul(a,a));
const K2=keep("K2",square(K)),K4=keep("K4",square(K2)),W=keep("W",scale(mul(scalar,scalar),2n));
const S=keep("S",sum(optional(W,K4),F*(F+1n)/2n+T));
const pA=b(45)+1n,pD=b(45);
req((U+1n)**82n*pA*b(40)<U**82n*pD*(b(40)+1n),"P per-power l1 multiplier <=1+2^-40");
req(((U+1n)**2n*b(45))*eta+Pcount*init*b(45)*U**2n< U**2n*pA*eta,"P input normal rounding l1 bound (subnormal contribution accounted separately)");
req(81n*(N+1n)<b(18),"P coefficient products <2^18 per iteration");
req(2n*N<b(40),"P power growth geometric factor <2");
req(1n+2n*N+2n*N*b(20)<b(40),"P norm recurrence a_j<2 with eta<=2^-40");
req(2n*N*b(23)<b(36),"P deficit recurrence e_j<2^36");
req(2n*Pcount*init+1n+16n*(81n*(N+1n))<b(23),"P local and input deficit budget");
const P=keep("P_pow",mk(2n,b(36)));
const Q=keep("Q",sum(optional(S,P),(N+1n)*(N+1n)));
const p02=mul(ff,ff),p03=mul(p02,ff),p04=mul(p02,p02);
const aa=keep("aa",scale(mul(delta,sum(mul(scalar,p04),F)),2n));
const bb=keep("bb",scale(mul(delta,sum(mul(mul(scalar,ff),p03),F)),2n));
const prim=keep("prim",add(scale(mul(aa,scalar),2n),mul(scalar,scalar)));
const aux=keep("aux",scale(add(scale(mul(bb,scalar),2n),mul(scalar,scalar)),4n));
const corr=keep("corr",add(aux,sum(mul(P,prim),N+1n)));
const d24=keep("d24",scale(mul(delta,delta),4n));
const C=keep("C",add(mul(d24,Q),corr));
const E=(C.e+2n)*((N+1n)/2n);
req(E<b(500),"all odd coefficients total deficit <2^-522");
req(E*10n**18n<BigInt(params.margin)*eta,"strict extra-error allowance inherited cap");
req(E*10n**18n<eta,"deficit <10^-18 conservative explicit debit");
req(E*10n**18n<1330544954n*eta,"strict extra-error allowance hybrid cap");
return {checks:checks.length,stages:out,total_deficit_units:E.toString(),total_deficit_strict_power:exp(E)+1-1022,eta:"2^-1022",scope:"exact scalar propagation conditional on MPFR primitive bounds, ordinary directed normal semantics, correct compiler and source profile; FTZ/DAZ allowed only as subnormal flushing"}
}
const base={"N":2403,"F":1792,"H":20481,"T":4,"nonzero":80,"underflow":true,"primitive":4,"margin":22687979};
const controls=[{F:1408},{T:3},{nonzero:81},{primitive:0},{underflow:false},{margin:0}].map(x=>{try{audit({...base,...x});throw new Error("control unexpectedly passed")}catch(e){if(String(e).includes("unexpectedly passed"))throw e;return {mutation:x,rejected:true,reason:String(e)}}});
console.log(JSON.stringify({a:audit(base),controls},null,2));
