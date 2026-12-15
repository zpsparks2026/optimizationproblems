function verify(){
const gcd=(a,b)=>{if(a<0n)a=-a;while(b){[a,b]=[b,a%b]}return a};
class F{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}const g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){return new F(this.n*b.d+b.n*this.d,this.d*b.d)}sub(b){return this.add(new F(-b.n,b.d))}mul(b){return new F(this.n*b.n,this.d*b.d)}div(b){return new F(this.n*b.d,this.d*b.n)}pow(k){return new F(this.n**BigInt(k),this.d**BigInt(k))}str(){return `${this.n}/${this.d}`}}
const z=new F(0),one=new F(1),half=new F(1,2),scale=new F(100000);
const sum=a=>a.reduce((x,y)=>x.add(y),z);
const choose=(n,k)=>{let r=1n;for(let j=1;j<=k;j++)r=r*BigInt(n-j+1)/BigInt(j);return new F(r)};
const P=[[one],[z,one]];
for(let k=1;k<10;k++){const a=P[k],b=P[k-1];P.push(Array.from({length:k+2},(_,j)=>(a[j-1]||z).mul(new F(2*k+3)).sub((b[j]||z).mul(new F(k))).div(new F(k+3))))}
for(const p of P)if(sum(p).sub(one).n!==0n)throw Error("normalization");
let scaleHere;
const data=[[60,43,10000000,{"0":1072554,"1":2520374,"2":10120345,"3":6602962,"4":11698494,"9":4491851,"10":161771}],[60,41,10000000,{"0":1059320,"1":2452443,"2":9914979,"3":6363023,"4":11482024,"9":4435401,"10":406352}],[60,39,10000000,{"0":1036691,"1":2359547,"2":9618193,"3":6052402,"4":11167324,"9":4284479,"10":692106}],[60,37,10000000,{"0":987802,"1":2197346,"2":9072579,"3":5544139,"4":10581338,"9":3941095,"10":1034950}],[60,35,10000000,{"0":427563,"1":649339,"2":4110978,"3":873020,"4":5337820,"10":1645898}],[60,33,10000000,{"0":427521,"1":649295,"2":4112988,"3":872364,"4":5340789,"10":1640259}],[60,31,10000000,{"0":427457,"1":649224,"2":4115840,"3":871394,"4":5344974,"10":1632247}],[65,43,10000000,{"0":1180154,"1":3245157,"2":11394390,"3":8337866,"4":13328657,"9":5547620}],[65,41,10000000,{"0":1180142,"1":3244578,"2":11393590,"3":8335437,"4":13327611,"9":5551956}],[65,39,10000000,{"0":1180125,"1":3243835,"2":11392563,"3":8332320,"4":13326261,"9":5557532}],[65,37,10000000,{"0":1180089,"1":3242342,"2":11390502,"3":8326054,"4":13323537,"9":5568734}],[70,43,10000000,{"0":1357896,"1":4562122,"2":13508991,"3":11389083,"4":16129226,"9":7349766}],[70,41,10000000,{"0":1357896,"1":4562122,"2":13508991,"3":11389083,"4":16129226,"9":7349766}],[72,43,10000000,{"0":1467596,"1":5420867,"2":14852552,"3":13380250,"4":17926262,"9":8422140}],[73,43,10000000,{"0":1535172,"1":5962086,"2":15691479,"3":14634619,"4":19052823,"9":9072506}]];
const ladder=[[730,43,100000000,{"0":15351725,"1":59620859,"2":156914792,"3":146346187,"4":190528232,"9":90725059}],[711,41,100000000,{"0":14145001,"1":50017480,"2":141990669,"3":124083763,"4":170509386,"9":79067669}],[688,39,100000000,{"0":13047881,"1":41564778,"2":128668300,"3":104469284,"4":152743462,"9":68285984}],[659,37,100000000,{"0":12047865,"1":34181357,"2":116786865,"3":87330730,"4":137024170,"9":58243503}],[629,35,100000000,{"0":4092411,"1":9203840,"2":41821831,"3":12389438,"4":56985708,"10":18692328}],[616,33,100000000,{"0":4177124,"1":7936287,"2":41519128,"3":10666661,"4":55346101,"10":17559595}],[603,31,100000000,{"0":4256736,"1":6753241,"2":41230614,"3":9064373,"4":53803245,"10":16526020}]];
function poly(c){let n=Math.max(...Object.keys(c).map(Number));return Array.from({length:n+1},(_,j)=>sum(Object.entries(c).map(([k,v])=>(P[Number(k)][j]||z).mul(new F(v)).div(scaleHere))))}
function bern(p,a,b){const n=p.length-1;const power=Array.from({length:n+1},(_,j)=>sum(p.slice(j).map((v,i)=>v.mul(choose(i+j,j)).mul(a.pow(i)).mul(b.sub(a).pow(j)))));return Array.from({length:n+1},(_,i)=>sum(power.slice(0,i+1).map((v,j)=>v.mul(choose(i,j)).div(choose(n,j)))))}
function certify(v,depth=0){if(v.every(x=>x.n<=0n))return [1,depth];if(v[0].n>0n||v.at(-1).n>0n||depth>=24)throw Error("positivity or depth failure");let l=[v[0]],r=[v.at(-1)];while(v.length>1){v=v.slice(1).map((x,i)=>x.add(v[i]).mul(half));l.push(v[0]);r.push(v.at(-1))}let a=certify(l,depth+1),b=certify(r.reverse(),depth+1);return [a[0]+b[0],Math.max(a[1],b[1])]}

function check(row,den){const [a,n,s,c]=row;scaleHere=new F(s);if(Object.values(c).some(v=>v<0)||!c[0])throw Error("coefficient signs");
const t=new F(-a,den),p=poly(c),q=p.slice();q[0]=q[0].sub(one);
const u=certify(bern(p,t,half)),v=certify(bern(q,new F(-1),t));
const bound=new F(n,2*s).mul(new F(n*c[0]-Object.values(c).reduce((a,b)=>a+b,0)));
if(bound.n<=0n)throw Error("bound not positive");
return {a,n,bound:bound.str(),ceil:Number((bound.n+bound.d-1n)/bound.d),leaves:u[0]+v[0],depth:Math.max(u[1],v[1])};}
const out=data.map(x=>check(x,100)),lad=ladder.map(x=>check(x,1000));
const T=[60,65,70,72,73],N=[43,41,39,37,35,33,31];
if(JSON.stringify(lad.map(x=>x.n))!==JSON.stringify(N))throw Error("ladder sizes");
const L=(a,n)=>out.find(x=>x.a===a&&x.n===n)?.ceil||0;
const M=T.map(a=>T.map(b=>Math.max(L(a,43)*L(b,41),L(b,43)*L(a,41))));
const m=(a,n,r)=>r===0?1:Math.ceil(L(a,n)*m(a,n-2,r-1)/r);
let neg=false;try{certify(bern([one],new F(-1),half))}catch{neg=true}if(!neg)throw Error("negative control");
return {certificates:out,ladder:lad,leaves:out.reduce((a,b)=>a+b.leaves,0)+lad.reduce((a,b)=>a+b.leaves,0),edge_lower:T.map(a=>N.map(n=>L(a,n))),ordered_disjoint_lower:M,unordered_same_lower:T.map((a,i)=>Math.ceil(M[i][i]/2)),matching60:N.map((_,i)=>m(60,43,i+1)),six_moderate_extensions_per_strong_edge:m(60,41,6),negative_control:neg};}
console.log(JSON.stringify(verify(),null,2));
