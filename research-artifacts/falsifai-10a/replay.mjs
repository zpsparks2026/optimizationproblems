// Source-linked independent arithmetic replay by GPT-6.2 under Zach Sparks/falsIF.ai direction.
// No third-party source or data redistributed. Node.js 18+; input is the exact pinned original file.
import { readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
function replay(raw) {
  function require(v,m){if(!v)throw Error(m)}
  const abs=x=>x<0n?-x:x;
  function gcd(a,b){a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a||1n}
  class Q{
    constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}const g=gcd(n,d);this.n=n/g;this.d=d/g}
    add(b){return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}
    sub(b){return new Q(this.n*b.d-b.n*this.d,this.d*b.d)}
    mul(b){return new Q(this.n*b.n,this.d*b.d)}
    div(b){return new Q(this.n*b.d,this.d*b.n)}
    pow(k){return new Q(this.n**BigInt(k),this.d**BigInt(k))}
    abs(){return new Q(abs(this.n),this.d)}
    cmp(b){const v=this.n*b.d-b.n*this.d;return v<0n?-1:v>0n?1:0}
    up(s=10n**30n){const n=this.n*s;return new Q(n>=0n?(n+this.d-1n)/this.d:n/this.d,s)}
    str(){return `${this.n}/${this.d}`}
  }
  const q=(n,d=1)=>new Q(n,d),z=q(0),o=q(1),sum=xs=>xs.reduce((a,b)=>a.add(b),z),min=(a,b)=>a.cmp(b)<=0?a:b;
  const fact=[1n];for(let j=1;j<=64;j++)fact.push(fact[j-1]*BigInt(j));
  const comb=(n,k)=>fact[n]/fact[k]/fact[n-k];
  const ints=name=>{const m=raw.match(new RegExp("^"+name+" = \\(([^)]*)\\)","m"));if(!m)throw Error("missing "+name);return m[1].match(/-?\d+/g).map(BigInt)};
  const den=BigInt(raw.match(/^P_DENOM = (\d+)$/m)[1]),p=ints("P_NUMERATORS").map(v=>q(v,den)),caps=ints("ENDPOINT_FOURTH");
  require(p.length===41&&caps.length===48&&caps.every(g=>g>0n),"input dimensions");
  const mass0=sum(p.map(v=>v.abs()));
  require(mass0.cmp(q(999999999999n,10n**12n))===0&&p[0].cmp(z)>0&&p[1].cmp(z)<0&&p[0].add(p[1].mul(q(9))).cmp(z)>0,"polynomial premises");
  const series=(x,n)=>sum(Array.from({length:n},(_,j)=>x.pow(2*j+1).mul(q(j%2?-1:1,2*j+1))));
  const a=series(q(1,5),30), b=series(q(1,239),30);
  const piL=a.mul(q(16)).sub(b.add(q(1,239).pow(61).div(q(61))).mul(q(4))).mul(q(-1)).up().mul(q(-1));
  const piU=a.add(q(1,5).pow(61).div(q(61))).mul(q(16)).sub(b.mul(q(4))).up();
  require(piL.cmp(q(3))>0&&piU.cmp(q(3141592653589794n,10n**15n))<0,"pi bounds");
  const expU=r=>{let term=o,total=o;for(let j=1;j<=64;j++){term=term.mul(r).div(q(j));total=total.add(term)}return total.add(term.mul(r).div(q(65)).div(o.sub(r.div(q(66))))).up()};
  function sqrtU(a){require(a.cmp(z)>=0,"sqrt");const s=10n**32n,t=a.n*s*s/a.d;let hi=1n<<BigInt(Math.ceil(t.toString(2).length/2)+1);let lo=0n;while(hi-lo>1n){let m=(hi+lo)/2n;if(m*m<=t)lo=m;else hi=m}return q(lo+1n,s)}
  const chi=Array.from({length:24},()=>z);chi[0]=o;
  for(let j=0;j<12;j++)chi[12+j]=q((j%2?1n:-1n)*fact[23]*comb(11,j),fact[11]**2n*BigInt(12+j));
  const evalP=(c,t)=>c.reduceRight((a,b)=>a.mul(t).add(b),z);
  const sq=Array.from({length:47},(_,k)=>sum(chi.flatMap((v,j)=>k-j>=0&&k-j<24?[v.mul(chi[k-j])]:[])));
  const A=t=>sum(sq.map((v,j)=>v.mul(t.pow(j+1)).div(q(j+1))));
  require(A(z).cmp(z)===0&&evalP(chi,o).cmp(z)===0,"endpoint");
  const weights=caps.map((_,j)=>j<28?q(1,128):q(5,32).mul(A(q(j-27,20)).sub(A(q(j-28,20)))));
  require(weights.every((v,j)=>v.cmp(z)>0&&v.cmp(q(1,128))<=0&&(!j||v.cmp(weights[j-1])<=0)),"weight monotonicity");
  const energy=sum(caps.map((v,j)=>weights[j].mul(q(v*v))));
  const S=m=>sum(Array.from({length:100},(_,j)=>q(1,BigInt(405+2*j)**BigInt(2*m)))).add(q(1,BigInt(2*(2*m-1))*604n**BigInt(2*m-1)));
  const near=q(1730440325n,10n**14n), far=q(57010658n,10n**14n), nearSq=energy.mul(S(4));
  require(nearSq.cmp(near.pow(2))<0&&nearSq.cmp(near.sub(q(1,10n**14n)).pow(2))>0,"near or red control");
  const derivatives=[chi];while(derivatives.at(-1).length>1)derivatives.push(derivatives.at(-1).slice(1).map((v,j)=>v.mul(q(j+1))));
  const real0=p[0].add(p[1]).add(sum(p.slice(2).map(v=>v.abs())));
  const disks=[];
  for(let j=6;j<=60;j+=2){const r=q(j,500),E=expU(r),m=sum(p.map((v,k)=>v.abs().mul(E.pow(2*k+1)))).up(),R=real0.add(m).sub(mass0);if(R.cmp(o)>=0)continue;require(R.cmp(z)>=0,"primary real majorant");const primary=sqrtU(o.add(m.pow(2)).div(o.sub(R.pow(2))));disks.push([E,Array.from({length:13},(_,k)=>piU.mul(primary).mul(q(fact[4+k])).div(q(2).mul(r.pow(4+k)).mul(q(403).pow(k))).up())]);}
  let farEnergy=z,panels=0,choices=0;
  for(let i=112;i<512;i++){
    const x0=q(i,512),x1=q(i+1,512),a=q(7,32),w=q(5,32);
    let ws=[o,...Array.from({length:12},()=>z)];
    if(i<192){const t0=x0.sub(a).div(w),t1=x1.sub(a).div(w),mid=t0.add(t1).div(q(2)),half=t1.sub(t0).div(q(2));const jets=derivatives.map(c=>evalP(c,mid).abs());ws=[o.sub(evalP(chi,t1)).up()];for(let k=1;k<=12;k++)ws.push(sum(jets.slice(k).map((v,j)=>v.mul(half.pow(j)).div(q(fact[j])))).mul(q(2).div(piL.mul(w).mul(q(403))).pow(k)).up());}
    const L=x0.mul(piL).div(q(2)),H=x1.mul(piU).div(q(2)),cos=o.sub(L.pow(2).div(q(2))).add(L.pow(4).div(q(24)));
    let best=Array(13).fill(null);
    for(const [E,f] of disks){const R=cos.add(E).sub(o);if(R.cmp(o)>=0)continue;require(R.cmp(z)>=0,"auxiliary real majorant");const aux=min(o,H).mul(q(2)).add(E.pow(2)).sub(o).div(o.sub(R.pow(2))).pow(2).up();best=best.map((v,k)=>v===null?aux.mul(f[k]).up(10n**12n):min(v,aux.mul(f[k]).up(10n**12n)));choices++;}
    require(best.every(v=>v!==null),"uncovered panel");
    if(i<192)best[0]=min(best[0],q(caps[Math.floor(i/4)]));
    const M=sum(ws.map((v,j)=>q(comb(12,j)).mul(v).mul(best[12-j]))).up(10n**12n);
    farEnergy=farEnergy.add(M.pow(2));panels++;
  }
  // M bounds |v^(12)| / 403^12, so restore the scaling in the Fourier sum.
  const farSq=farEnergy.div(q(512)).mul(S(16)).mul(q(403).pow(24));
  require(farSq.cmp(far.pow(2))<=0,"far bound failed");
  require(farSq.cmp(far.sub(q(1,10n**14n)).pow(2))>0,"far one-unit negative control");
  const gamma=q(88263349,10n**8n).sub(near).sub(far),K=q(1779706022902n,10n**12n),piUpper=q(3141592653589794n,10n**15n);
  const slack=q(2).mul(K).mul(gamma).sub(piUpper);
  require(slack.cmp(z)>0&&q(2).mul(K.sub(q(1,10n**12n))).mul(gamma).cmp(piUpper)<0,"endpoint controls");
  return {energy:energy.str(),near_out:near.str(),far_out:far.str(),far_sq:farSq.up(10n**40n).str(),gamma:gamma.str(),slack:slack.str(),disks:disks.length,far_panels:panels,admissible_disk_panel_pairs:choices,negative_controls:3,scope:"Exact source-linked rational arithmetic; Peng head/panel validity and Uyar analytic continuation remain upstream premises."}
}
const input = process.argv[2];
if (!input) throw Error('usage: node replay.mjs /path/to/pinned/verify_r1.py');
const bytes = readFileSync(input);
const digest = createHash('sha1').update('blob '+bytes.length+'\0').update(bytes).digest('hex');
if (digest !== 'c2a0719339b412f94b7851922b047c9b8b2ad3f3') throw Error('pinned Git blob mismatch: '+digest);
console.log(JSON.stringify(replay(bytes.toString('utf8')),null,2));
