function run(){
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};
class Q{constructor(a,b=1){if(a instanceof Q){this.n=a.n;this.d=a.d;return}if(typeof a==="string"&&a.includes("/"))[a,b]=a.split("/");a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error("zero");let g=gcd(a,b);this.n=a/g;this.d=b/g}add(b){b=q(b);return q(this.n*b.d+b.n*this.d,this.d*b.d)}sub(b){b=q(b);return q(this.n*b.d-b.n*this.d,this.d*b.d)}mul(b){b=q(b);return q(this.n*b.n,this.d*b.d)}div(b){b=q(b);return q(this.n*b.d,this.d*b.n)}pow(n){return q(this.n**BigInt(n),this.d**BigInt(n))}lt(b){b=q(b);return this.n*b.d<b.n*this.d}str(){return this.n+"/"+this.d}num(){return Number(this.n)/Number(this.d)}floor(s){s=BigInt(s);return q(this.n*s/this.d,s)}}
const q=(a,b=1)=>new Q(a,b),one=q(1),zero=q(0);let checks=0,cmpList=[];const ck=(x,m)=>{if(!x)throw Error(m);checks++};const lt=(a,b,m)=>{a=q(a);b=q(b);ck(a.lt(b),m);if(a.n>=0n)cmpList.push({name:m,left:String(a.n*b.d),right:String(b.n*a.d)})};
const Emax=q(27,25),mmax=q(3,25),dmin=q(5,2),lmin=q(1,4),lmax=q(1,3),cmax=one;
lt(mmax.mul(Emax),lmin,"l-minus-mH");
lt(q(8,3).sub(Emax.div(9)).sub(Emax.pow(2).div(q(54).mul(q(2).sub(Emax.div(2))))),q(8,3),"d0-upper-control");
lt(dmin,q(8,3).sub(Emax.div(9)).sub(Emax.pow(2).div(q(54).mul(q(2).sub(Emax.div(2))))),"d0-lower");
lt(lmin,lmax.sub(Emax.mul(q(2,3)).div(q(12).sub(Emax.mul(3)))),"l-lower");
lt(one.div(q(12).sub(Emax.mul(3))),mmax,"m-upper");
lt(q(2,3).add(Emax.div(6)).add(mmax.mul(Emax.pow(2)).mul(q(4,9))),cmax,"C-upper");
lt(q(16,3).mul(mmax).add(q(1,9)),q(2,12).mul(dmin.pow(2)),"P-derivative-constant");
lt(2,dmin.mul(2).sub(lmax.mul(Emax)),"P-derivative-linear");
lt(Emax.mul(4),8,"Y-decreases-f");
const X=Emax.div(6),Y=Emax.pow(2).div(48);
const turn=q(2,3).add(X).add(Y).div(q(8,3).add(X).sub(Y));
lt(turn,q(309,1000),"new-turn");lt(one.add(q(309,1000).mul(4)).pow(2),5,"cos72");lt(Y,1,"ratio-X-increases");
lt(0,q(2,3).sub(Emax.div(2)),"positive-normal-dot");lt(Emax.div(q(24).mul(q(2).sub(Emax.div(2)))),q(7,18),"positive-dot-slope");
const fac=[1n];for(let i=1;i<=44;i++)fac.push(fac[i-1]*BigInt(i));const C=(n,r)=>fac[n]/(fac[r]*fac[n-r]);
function exterior(T){
const delta=T.sub(q(3,2)),Ds=Array.from({length:4},(_,i)=>T.sub(q(2*i,i+1))),bs=Ds.map(x=>delta.div(x)),co=bs.map((x,i)=>i?x.sub(bs[i-1]):x);
const pp=co.map(x=>Array.from({length:21},(_,i)=>x.pow(i)));let sum=zero,terms=0;
for(let n=0;n<=20;n++){let M=zero;for(let i=0;i<=n;i++)for(let j=0;j<=n-i;j++)for(let k=0;k<=n-i-j;k++){let r=n-i-j-k;let coeff=C(n,i)*C(n-i,j)*C(n-i-j,k);M=M.add(pp[0][r].mul(pp[1][i]).mul(pp[2][j]).mul(pp[3][k]).mul(q(6n*coeff,(2*k+1)*(2*j+2*k+2)*(2*i+2*j+2*k+3))));terms++}const c=q(4n*C(2*n+4,n),BigInt(2*n+4)*16n*4n**BigInt(n));sum=sum.add(c.mul(M))}
return [sum.mul(delta.pow(4)).div(Ds.reduce((u,v)=>u.mul(v),one)),terms]
}
const rows=[];let terms=0;
const [base,nb]=exterior(q(8,5));terms+=nb;let p=base.floor(10000000000),prev=p;
for(const e of [20,40,60,80,92,100,104,108]){
 const E=q(e,100),T=q(40).add(E).div(25);const B=h=>q(2*(h-1),h).add(E.div(h*h)).add(E.pow(2).mul(q(2*h-4,h)).div(q(4*h*h).mul(q(2).sub(E.div(2)))));
 const b3=B(3),b4=B(4);lt(b3,q(3,2),"b3-"+e);lt(b4,q(8,5),"b4-"+e);
 const xlo=q(3,2).sub(b3).div(T.sub(b3)),xhi=b4.sub(q(4,3)).div(T.sub(q(4,3)));let z=q(Math.floor(Math.sqrt(Math.min(xlo.mul(one.sub(xlo)).num(),xhi.mul(one.sub(xhi)).num()))*1000),1000);
 lt(z.pow(2),xlo.mul(one.sub(xlo)),"xlo-"+e);lt(z.pow(2),xhi.mul(one.sub(xhi)),"xhi-"+e);
 let eta=z.div(q(3,2).add(z.mul(2)));if(rows.length)lt(eta,q(rows.at(-1).eta),"decreasing share-"+e);
 let [F,N]=exterior(T);terms+=N;let floor=F.floor(10000000000);lt(prev,floor,"increasing F-"+e);lt(floor,F,"floor-"+e);prev=floor;
 rows.push({E:E.str(),T:T.str(),z:z.str(),eta:eta.str(),F:floor.str(),F_exact:F.str()});
}
let floor=p,prevF=p;for(const r of rows){floor=floor.add(q(r.eta).mul(q(r.F).sub(prevF)));prevF=q(r.F)}
const b=q("314035572616067/500000000000000"),v=q(314159,100000).pow(2).div(2),cmp=q("953508762529962502477561014205553/1518750000000000000000000000000000"),D=q(159,1000000),g=q("72014820551303/1000000000000000000000"),U=b.mul(one.sub(floor)),budget=v.div(b).mul(one.sub(U.div(cmp))),endpoint=d=>U.div(one.sub(b.mul(d).div(v)));
lt(D,budget,"base debit");let choices=[];for(const fraction of [q(1,2),q(2,5),q(1,3),q(1,4),q(0)]){let debit=D.add(g.mul(1540).mul(one.sub(fraction)));choices.push({retained_fraction:fraction.str(),threshold:g.mul(fraction).str(),debit:debit.str(),endpoint:endpoint(debit).str(),endpoint_dec:endpoint(debit).num(),competitive:endpoint(debit).lt(cmp)})}
return {checks,terms,turn:turn.str(),base_floor:p.str(),rows,exterior_layer_floor:floor.str(),exterior_layer_dec:floor.num(),budget:budget.str(),budget_dec:budget.num(),choices,comparisons:cmpList};
}

console.log(JSON.stringify(run(),null,2));
