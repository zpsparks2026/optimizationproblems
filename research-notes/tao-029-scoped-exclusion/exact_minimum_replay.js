// Exact BigInt arithmetic, Node standard library only. No numerical root assumptions.
function exactMinimum(){
 const H=[5864752n,133844041n,923810912n,1437065124n,-3785716368n,-10427454354n,0n,11663058420n,0n,-6155503055n],A=2520512367n,B=1000000n,n=9;
 const abs=x=>x<0n?-x:x,gcd=(a,b)=>b?gcd(b,a%b):abs(a),rat=(a,b)=>{let g=gcd(a,b);return [a/g,b/g]},trim=a=>{while(a.length&&a.at(-1)===0n)a.pop();return a},prim=a=>{a=trim(a);let g=a.reduce((g,x)=>gcd(g,x),0n);return g?a.map(x=>x/g):a},sign=x=>x>0n?1:x<0n?-1:0,evalh=(p,a,b)=>p.reduce((s,v,i)=>s+v*a**BigInt(i)*b**BigInt(p.length-1-i),0n);
 const p=H.map((x,i)=>B*x-(i===0?A:0n));
 function prem(a,b){a=a.slice();const l=b.at(-1),m=abs(l),sg=BigInt(sign(l));while(a.length>=b.length){const shift=a.length-b.length,c=a.at(-1);a=a.map(x=>x*m);for(let i=0;i<b.length;i++)a[i+shift]-=sg*c*b[i];a=prim(a);}return a}
 function sturm(q){const seq=[prim(q.slice()),prim(q.slice(1).map((v,i)=>v*BigInt(i+1)))];while(seq.at(-1).length>1){const r=prim(prem(seq.at(-2),seq.at(-1)).map(x=>-x));if(!r.length)throw Error("multiple root");seq.push(r)}const left=seq.map(r=>sign(evalh(r,-1n,1n))),right=seq.map(r=>sign(evalh(r,1n,2n))),changes=a=>a.filter(Boolean).reduce((s,x,i,v)=>s+(i>0&&x!==v[i-1]?1:0),0);return {seq,left,right,variations:[changes(left),changes(right)],roots:changes(left)-changes(right)}}
 const s=sturm(p);if(s.roots!==0||s.left[0]!==1||s.right[0]!==1)throw Error("Sturm positivity");
 const wa=-455425473n,wb=1000000000n,w=evalh(H,wa,wb),den=wb**9n;if(!(w*B<(A+1n)*den&&w*B>A*den))throw Error("upper witness");
 const neg=sturm(H.map((x,i)=>x-(i===0?2521n:0n)));if(neg.roots!==2||w>=2521n*den)throw Error("negative control");
 const choose=(n,k)=>{let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z},fact=k=>{let z=1n;for(let i=2;i<=k;i++)z*=BigInt(i);return z};
 const q=Array.from({length:10},(_,k)=>p.slice(k).reduce((z,v,j)=>z+v*choose(j+k,k)*(-1n)**BigInt(j)*3n**BigInt(k)*2n**BigInt(n-k),0n));
 const beta=Array.from({length:10},(_,i)=>q.slice(0,i+1).reduce((z,v,k)=>z+v*choose(i,k)*(fact(n)/choose(n,k)),0n));
 const leaves=[];let maxDepth=0;
 function cover(v,path){const d=path.length;if(d>30)throw Error("subdivision exhausted");maxDepth=Math.max(maxDepth,d);if(v.every(x=>x>0n)){leaves.push({path,coefficients:v.map(String)});return}let rows=[v];while(rows.at(-1).length>1){let r=rows.at(-1);rows.push(r.slice(1).map((x,i)=>x+r[i]))}cover(rows.map((r,i)=>r[0]*2n**BigInt(n-i)),path+"0");cover(rows.map((r,i)=>r.at(-1)*2n**BigInt(n-i)).reverse(),path+"1")}
 cover(beta,"");
 const mass=leaves.reduce((z,x)=>z+2n**BigInt(maxDepth-x.path.length),0n);if(mass!==2n**BigInt(maxDepth))throw Error("cover");
 const old=[75404499n,6250000n],cap=rat(old[0]*5n*1280000000n*B-old[1]*4n*1806n*A,old[1]*5n*1280000000n*B);
 return {source_polynomial:H.map(String),floor:[String(A),String(B)],upper_witness:[String(wa),String(wb)],upper_threshold:[String(A+1n),String(B)],sturm:{degrees:s.seq.map(x=>x.length-1),left:s.left,right:s.right,variations:s.variations,roots:s.roots,sequence:s.seq.map(x=>x.map(String))},negative_control:{floor:2521,roots:neg.roots,witness_below:true},bernstein:{leaves:leaves.length,depth:maxDepth,positive_coefficients:leaves.length*10,initial_scale:String(2n**9n*fact(n)),cover:leaves},cap:cap.map(String)}
}
console.log(JSON.stringify(exactMinimum(),null,2));
