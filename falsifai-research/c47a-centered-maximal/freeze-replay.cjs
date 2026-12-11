// Run: node replay.cjs PINHO.json FENG-extra.json
const fs=require('node:fs'),crypto=require('node:crypto');
const files=process.argv.slice(2); if(files.length!==2&&files.length!==3)throw Error('two source paths required');
const raw=files.slice(0,2).map(f=>fs.readFileSync(f));
const expected=['81a2da8021d8bad4b30371e60b5b3a158737ec535131b9f6a925ba4418fa54c6','33c373183c071fbe380d80cdb1e9f46954d87545a107766c72c97c70bc061a96'];
raw.forEach((b,i)=>{if(crypto.createHash('sha256').update(b).digest('hex')!==expected[i])throw Error('source hash mismatch')});
function audit(baseText, extraText){
 const assert=(b,m)=>{if(!b)throw Error(m)},gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a<0n?-a:a},lcm=(a,b)=>a/gcd(a,b)*b,min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b,cmp=(a,b)=>a<b?-1:a>b?1:0;
 const frac=s=>{assert(typeof s==="string"&&/^-?\d+(\/[1-9]\d*)?$/.test(s),"invalid rational");let [a,b="1"]=s.split("/");return [BigInt(a),BigInt(b)]};
 const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b);
 const rat=(a,b)=>{let g=gcd(a,b);return `${a/g}/${b/g}`};
 const dec=(a,b,d=65)=>{let t=a*10n**BigInt(d)/b;return `${t/10n**BigInt(d)}.${(t%10n**BigInt(d)).toString().padStart(d,"0")}`};
 const sqrt=n=>{assert(n>=0n,"sqrt");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}};
 const lower=(a,v)=>{let l=0,h=a.length;while(l<h){let m=(l+h)>>1;if(a[m]<v)l=m+1;else h=m}return l},upper=(a,v)=>{let l=0,h=a.length;while(l<h){let m=(l+h)>>1;if(a[m]<=v)l=m+1;else h=m}return l};
 const base=JSON.parse(baseText),extra=JSON.parse(extraText),m=base.measure,w=[...base.witnesses,...extra];assert(base.format==="c47-witness-rectangles-v1"&&m.lam==="1"&&m.pts.length===3537&&base.witnesses.length===21380&&extra.length===5112,"schema/count");
 let G=1n,D=1n;const absorb=s=>{G=lcm(G,frac(s)[1])};[m.Px,m.Py].forEach(absorb);for(const [x,y,z] of m.pts){absorb(x);absorb(y);D=lcm(D,frac(z)[1])}for(const v of w){[...v.box,...v.rectangle,v.radius].forEach(absorb)}G*=10n;
 const scale=(s,d)=>{const [a,b]=frac(s);assert(d%b===0n,"grid");return a*(d/b)};
 const X=scale(m.Px,G),Y=scale(m.Py,G);const atoms=m.pts.map(([x,y,z])=>[scale(x,G),scale(y,G),scale(z,D)]).sort((a,b)=>cmp(a[0],b[0]));let M=0n;for(const [x,y,z]of atoms){assert(x>=0n&&x<X&&y>=0n&&y<Y&&z>0n,"atom");M+=z}
 // Independent range tree: each x-index segment contains y-sorted masses and prefix sums.
 const xs=atoms.map(a=>a[0]);function build(l,h){const sorted=atoms.slice(l,h).sort((a,b)=>cmp(a[1],b[1]));const ys=sorted.map(a=>a[1]),p=[0n];for(const a of sorted)p.push(p[p.length-1]+a[2]);let k=(l+h)>>1;return {l,h,ys,p,L:h-l>1?build(l,k):null,R:h-l>1?build(k,h):null}}
 const tree=build(0,atoms.length);
 function query(n,l,h,b,t){if(h<=n.l||l>=n.h)return 0n;if(l<=n.l&&n.h<=h)return n.p[upper(n.ys,t)]-n.p[lower(n.ys,b)];return query(n.L,l,h,b,t)+query(n.R,l,h,b,t)}
 function mass(a,b,c,d){assert(a<=b&&c<=d,"box");let z=0n;for(let i=floor(a,X);i<=floor(b,X);i++)for(let j=floor(c,Y);j<=floor(d,Y);j++){let l=lower(xs,a-i*X),h=upper(xs,b-i*X);if(l<h)z+=query(tree,l,h,c-j*Y,d-j*Y)}return z}
 function union(rs){const ys=[...new Set(rs.flatMap(r=>[r[2],r[3]]))].sort(cmp),idx=new Map(ys.map((x,i)=>[x,i]));const events=[];for(const [a,b,c,d]of rs){assert(a<b&&c<d,"degenerate");events.push([a,idx.get(c),idx.get(d),1],[b,idx.get(c),idx.get(d),-1])}events.sort((a,b)=>cmp(a[0],b[0]));const counts=new Int32Array(4*ys.length),length=Array(4*ys.length).fill(0n);
 function upd(i,l,h,a,b,v){if(a<=l&&h<=b){counts[i]+=v;assert(counts[i]>=0,"negative cover")}else{const k=(l+h)>>1;if(a<k)upd(2*i,l,k,a,b,v);if(b>k)upd(2*i+1,k,h,a,b,v)}length[i]=counts[i]?ys[h]-ys[l]:h-l===1?0n:length[2*i]+length[2*i+1]}
 let area=0n,last=events[0][0];for(const [x,a,b,v]of events){area+=(x-last)*length[1];upd(1,0,ys.length-1,a,b,v);last=x}assert(length[1]===0n,"open sweep");return area}
 const trans=rs=>rs.map(([a,b,c,d])=>[c,d,a,b]);
 assert(union([[0n,4n,0n,2n],[2n,6n,1n,3n],[4n,6n,0n,1n]])===16n,"union control");assert(mass(0n,X-1n,0n,Y-1n)===M,"tile mass");assert(mass(0n,2n*X-1n,0n,Y-1n)===2n*M,"two tiles");
 let candidateRows=[],old=[],expanded=[],wrapped=[],minOld=null,minNew=null,changed=0,wrapAdded=0,border=0n,maxRadius=0n,weakest=null,positive=0;
 function split(a,b,p){const z=[];for(let k=floor(a,p);k<=floor(b,p);k++){let l=max(0n,a-k*p),h=min(p,b-k*p);if(l<h)z.push([l,h,k])}return z}
 for(let i=0;i<w.length;i++){const v=w[i], [a,b,c,d]=v.box.map(s=>scale(s,G)),[u,z,s,t]=v.rectangle.map(s=>scale(s,G)),r=scale(v.radius,G);assert(r>0n&&0n<=u&&u<z&&z<=X&&0n<=s&&s<t&&t<=Y&&u>=b-r&&z<=a+r&&s>=d-r&&t<=c+r,"old geometry "+i);let m0=mass(a,b,c,d),cap=m0*G*G,sl=cap-4n*D*r*r;assert(sl>0n,"old mass "+i);if(minOld===null||sl<minOld){minOld=sl;weakest={i,m0,cap,r}}
 let rr=max(r,sqrt(cap/(4n*D))-2n);assert(rr>=r,"monotonic radius");const slack=cap-4n*D*(rr+1n)**2n;assert(slack>0n,"smoothing "+i);minNew=minNew===null?slack:min(minNew,slack);maxRadius=max(maxRadius,rr);if(rr>r)positive++;
 const orig=[u,z,s,t],full=[b-rr,a+rr,d-rr,c+rr],clipped=[max(0n,full[0]),min(X,full[1]),max(0n,full[2]),min(Y,full[3])];assert(clipped[0]<=u&&clipped[1]>=z&&clipped[2]<=s&&clipped[3]>=t,"lost area");if(orig.some((x,j)=>x!==clipped[j]))changed++;old.push(orig);expanded.push(clipped);
 for(const [l,h,k]of split(full[0],full[1],X))for(const [lo,hi,j]of split(full[2],full[3],Y)){wrapped.push([l,h,lo,hi]); const shifted=[a-k*X,b-k*X,c-j*Y,d-j*Y]; assert(l>=shifted[1]-rr&&h<=shifted[0]+rr&&lo>=shifted[3]-rr&&hi<=shifted[2]+rr,'wrapped containment'); candidateRows.push({box:shifted.map(x=>rat(x,G)),rectangle:[l,h,lo,hi].map(x=>rat(x,G)),radius:rat(rr,G)});if(k!==0n||j!==0n)wrapAdded++;for(const off of [floor(a,X)-k,floor(b,X)-k,floor(c,Y)-j,floor(d,Y)-j])border=max(border,off<0n?-off:off)}
 }
 const invalid=sqrt(weakest.cap/(4n*D))+1n;assert(weakest.cap-4n*D*invalid*invalid<=0n,"radius negative control");
 const oldA=union(old),oldAT=union(trans(old)),baseA=union(old.slice(0,base.witnesses.length)),newA=union(expanded),wrapA=union(wrapped);assert(oldA===oldAT&&newA===union(trans(expanded))&&wrapA===union(trans(wrapped)),"transposed");assert(oldA<=newA&&newA<=wrapA&&wrapA<=X*Y,"area monotonic");
 const qden=G*G*M;const qnum=a=>a*D;const prior="71490170791446280659986629397911571286918725090899604131596917/41880369947337325680536644258650678468647321600000000000000000";assert(rat(qnum(oldA),qden)===prior,"Feng exact mismatch");
 assert(rat(qnum(baseA),qden)==="71490162176050455516978144942234743464163519001788796704943829/41880369947337325680536644258650678468647321600000000000000000","Pinho exact mismatch");
 const N=10n**24n;assert(border>=0n&&N>2n*border,"border");const fn=qnum(wrapA)*(N-2n*border)**2n,fd=qden*N*N;const gain=fn*qden-qnum(oldA)*fd;
 return {candidate:JSON.stringify({format:base.format,measure:m,witnesses:candidateRows})+'\n',schema:"47a-exact-replay-and-expanded-witness.v1",atoms:atoms.length,witnesses:w.length,base_witnesses:base.witnesses.length,grid:G.toString(),mass_grid:D.toString(),cell_mass:rat(M,D),periods:[rat(X,G),rat(Y,G)],old_min_unsmoothed_slack:rat(minOld,D*G*G),new_min_smoothed_slack:rat(minNew,D*G*G),new_max_radius:rat(maxRadius,G),radius_increased:positive,clipped_rectangles_changed:changed,wrapped_rectangles:wrapped.length,extra_wrapped_pieces:wrapAdded,old_periodic:prior,old_periodic_decimal:dec(qnum(oldA),qden),clipped_periodic:rat(qnum(newA),qden),clipped_decimal:dec(qnum(newA),qden),wrapped_periodic:rat(qnum(wrapA),qden),wrapped_decimal:dec(qnum(wrapA),qden),smoothing_radius:rat(1n,G),block_side:N.toString(),border:border.toString(),finite_ratio:rat(fn,fd),finite_decimal_floor:dec(fn,fd),finite_gain_over_feng_periodic:rat(gain,fd*qden),gain_decimal:gain>=0n?dec(gain,fd*qden):"-"+dec(-gain,fd*qden),strict_improvement:gain>0n,controls:"one/two-tile exact masses; overlapping rectangle union; excessive radius rejected; old and both new area sweeps transposed; full incumbent exact equality"};
}
const result=audit(...raw.map(b=>b.toString('utf8'))); const candidate=result.candidate; delete result.candidate; const digest=crypto.createHash('sha256').update(candidate).digest('hex'); if(digest!=='49910963e323b8aad1cc6da1818a32675bb3fcf3d35c05106fb609ac7d86a8f3')throw Error('candidate digest'); if(files[2])fs.writeFileSync(files[2],candidate,{flag:'wx'}); console.log(JSON.stringify({...result,candidate_sha256:digest},null,2));
