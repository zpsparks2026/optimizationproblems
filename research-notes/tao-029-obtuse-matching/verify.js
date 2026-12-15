function verify(){
const gcd=(a,b)=>{if(a<0n)a=-a;while(b){[a,b]=[b,a%b]}return a};
class F{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}const g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){return new F(this.n*b.d+b.n*this.d,this.d*b.d)}sub(b){return this.add(new F(-b.n,b.d))}mul(b){return new F(this.n*b.n,this.d*b.d)}div(b){return new F(this.n*b.d,this.d*b.n)}pow(k){return new F(this.n**BigInt(k),this.d**BigInt(k))}str(){return `${this.n}/${this.d}`}}
const z=new F(0),one=new F(1),half=new F(1,2),scale=new F(100000);
const sum=a=>a.reduce((x,y)=>x.add(y),z);
const choose=(n,k)=>{let r=1n;for(let j=1;j<=k;j++)r=r*BigInt(n-j+1)/BigInt(j);return new F(r)};
const P=[[one],[z,one]];
for(let k=1;k<10;k++){const a=P[k],b=P[k-1];P.push(Array.from({length:k+2},(_,j)=>(a[j-1]||z).mul(new F(2*k+3)).sub((b[j]||z).mul(new F(k))).div(new F(k+3))))}
for(const p of P)if(sum(p).sub(one).n!==0n)throw Error("normalization");
const cases=[
[60,{0:10723,1:25197,2:101176,3:66010,4:116956,9:44876,10:1655},{0:99999,1:151848,2:962903,3:203748,4:1250494,10:381185}],
[65,{0:11802,1:32453,2:113946,3:83385,4:133289,9:55464},{0:99999,1:274701,2:965106,3:705357,4:1128884,9:472093}],
[70,{0:13579,1:45626,2:135097,3:113910,4:161303,9:73458},{0:99999,1:335914,2:994726,3:838539,4:1187654,9:541501}],
[72,{0:14676,1:54207,2:148523,3:133797,4:179260,9:84234},{0:99999,1:369345,2:1011964,3:911650,4:1221388,9:573834}],
[73,{0:15352,1:59621,2:156915,3:146346,4:190528,9:90725},{0:99999,1:388310,2:1022005,3:953103,4:1240923,9:591235}]
];
function poly(c){let n=Math.max(...Object.keys(c).map(Number));return Array.from({length:n+1},(_,j)=>sum(Object.entries(c).map(([k,v])=>(P[Number(k)][j]||z).mul(new F(v)).div(scale))))}
function bern(p,a,b){const n=p.length-1;const power=Array.from({length:n+1},(_,j)=>sum(p.slice(j).map((v,i)=>v.mul(choose(i+j,j)).mul(a.pow(i)).mul(b.sub(a).pow(j)))));return Array.from({length:n+1},(_,i)=>sum(power.slice(0,i+1).map((v,j)=>v.mul(choose(i,j)).div(choose(n,j)))))}
function certify(v,depth=0){if(v.every(x=>x.n<=0n))return [1,depth];if(v[0].n>0n||v.at(-1).n>0n||depth>=24)throw Error("positivity or depth failure");let l=[v[0]],r=[v.at(-1)];while(v.length>1){v=v.slice(1).map((x,i)=>x.add(v[i]).mul(half));l.push(v[0]);r.push(v.at(-1))}let a=certify(l,depth+1),b=certify(r.reverse(),depth+1);return [a[0]+b[0],Math.max(a[1],b[1])]}
const out=[];
for(const [a,e,i] of cases){if([...Object.values(e),...Object.values(i)].some(v=>v<0)||!e[0]||!i[0])throw Error("Gegenbauer signs");const t=new F(-a,100),ep=poly(e),ip=poly(i),ep1=ep.slice();ep1[0]=ep1[0].sub(one);const checks=[certify(bern(ep,t,half)),certify(bern(ep1,new F(-1),t)),certify(bern(ip,t,half))];
const f0=new F(e[0]).div(scale),f1=new F(Object.values(e).reduce((a,b)=>a+b,0)).div(scale);const edge=new F(43,2).mul(f0.mul(new F(43)).sub(f1));const ind=new F(Object.values(i).reduce((a,b)=>a+b,0),i[0]);const ceilEdge=Number((edge.n+edge.d-1n)/edge.d),maxIndependent=Number(ind.n/ind.d);out.push({a,edge:edge.str(),ceilEdge,independent:ind.str(),maxIndependent,matching:Math.ceil((43-maxIndependent)/2),maximumMatching:Math.ceil((44-maxIndependent)/2),checks})}
let negativeControl=false;try{certify(bern([one],new F(-1),half))}catch{negativeControl=true}if(!negativeControl)throw Error("negative control");return {out,negativeControl};
}
console.log(JSON.stringify(verify(),null,2));
