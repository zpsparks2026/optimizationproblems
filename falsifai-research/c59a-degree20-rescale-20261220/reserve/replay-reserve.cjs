// GPT-authored exact integer independent implementation; original certificate not included.
// Usage: node replay-59a-matrices.cjs /path/to/pinned/cert_c59a_lb_v2.json.gz
// Verify lawful retrieval from theslyprofessor/opt-certs-2026-12@059163751e408b5b9ebebb0ce750ddda023480d0/C_59a_lb_v2/cert_c59a_lb_v2.json.gz
function parseExactAscii(out){let chunks=[];for(let i=0;i<out.length;i+=32768){chunks.push(String.fromCharCode(...out.subarray(i,i+32768)))}let s=chunks.join("");let p=0;function ws(){while(p<s.length&&s.charCodeAt(p)<=32)p++}
 function value(){ws();let c=s[p];if(c==="["){p++;let a=[];ws();if(s[p]==="]"){p++;return a}while(true){a.push(value());ws();let x=s[p++];if(x==="]")return a;if(x!==",")throw Error("array parse")}}
 if(c==="{"){p++;let o=Object.create(null);ws();if(s[p]==="}"){p++;return o}while(true){let k=value();if(typeof k!=="string"||Object.prototype.hasOwnProperty.call(o,k))throw Error("invalid/duplicate JSON key");ws();if(s[p++]!==":")throw Error("colon");o[k]=value();ws();let x=s[p++];if(x==="}")return o;if(x!==",")throw Error("object parse")}}
 if(c==='"'){let a=p++;while(p<s.length){let v=s[p++];if(v==="\\")p++;else if(v==='"')return JSON.parse(s.slice(a,p))}throw Error("string parse")}
 if(c==="-"||(c>="0"&&c<="9")){let a=p++;while(p<s.length&&s[p]>="0"&&s[p]<="9")p++;return BigInt(s.slice(a,p))}
 for(let [t,v] of [["true",true],["false",false],["null",null]])if(s.startsWith(t,p)){p+=t.length;return v}
 throw Error("JSON parse at "+p)
 }let a=value();ws();if(p!==s.length)throw Error("trailing data");return a;}
function audit(c){
const fail=(ok,msg)=>{if(!ok)throw Error(msg)}, integer=x=>typeof x==="bigint", abs=x=>x<0n?-x:x, zero=n=>Array.from({length:n},()=>Array(n).fill(0n));
const num=(x,lim)=>{fail(integer(x)&&x>=0n&&x<BigInt(lim),"index range");return Number(x)};
const mat=(a,n)=>{fail(Array.isArray(a)&&a.length===n,"matrix row count");let M=zero(n);for(let i=0;i<n;i++){fail(Array.isArray(a[i])&&a[i].length===i+1,"lower triangle shape");for(let j=0;j<=i;j++){fail(integer(a[i][j]),"integer matrix");M[i][j]=M[j][i]=a[i][j]}}return M};
fail(c.format==="c59a-k20-swap-chol-v2"&&c.K===20n&&c.sbits===60n&&c.wbits===80n,"pinned format");
const [p,q]=c.r0,[bn,bd]=c.B;fail(p===6056505587n&&q===20000000000n&&bn*2n**52n===4503599626089511n*bd&&bd===2n**60n,"pinned scalar values");
const N=231,mons=[];for(let d=0;d<=20;d++)for(let a=d;a>=0;a--)mons.push([a,d-a]);const ix=(a,b)=>a<0||b<0||a+b>20?-1:(a+b)*(a+b+1)/2+b;
const swap=mons.map(([a,b])=>ix(b,a)), shift=mons.map(([a,b])=>ix(a+1,b));
let reserve=null;let diagRows=0n, cubeRows=0n, lowerEntries=0n, minCube=null, mainMin=null;
function pd(A,w,tag){const n=A.length;fail(n>0&&Array.isArray(w.k)&&w.k.length===n&&Array.isArray(w.L)&&w.L.length===n&&integer(w.t)&&integer(w.sh)&&w.t>=0n&&w.t<=4096n&&w.sh>=0n&&w.sh<=4096n&&w.sh%2n===0n,tag+" witness shape");
const k=w.k,L=w.L;
for(let i=0;i<n;i++)fail(integer(k[i])&&k[i]>=0n&&k[i]<=4096n&&Array.isArray(L[i])&&L[i].length===i+1&&L[i].every(integer),tag+" witness row");
const dd=Array(n).fill(0n), diag=Array(n).fill(0n);
for(let i=0;i<n;i++)for(let j=0;j<=i;j++){fail(A[i][j]===A[j][i],tag+" nonsymmetric");let v=0n;for(let h=0;h<=j;h++)v+=L[i][h]*L[j][h];let R=(A[i][j]<<(2n*w.t+k[i]+k[j]))-(v<<w.sh);if(i===j)diag[i]=R;else{let a=abs(R);dd[i]+=a;dd[j]+=a}lowerEntries++}
let m=null;for(let i=0;i<n;i++){let delta=diag[i]-dd[i];fail(delta>0n,tag+" residual DD row "+i);if(m===null||delta<m)m=delta;diagRows++}
if(tag==="main"){
 const margin=diag[0]-dd[0];
 const scale=(2n*q*bd*2n**80n)<<(2n*w.t+2n*w.k[0]);
 const deltaDen=2500000000000n;
 fail(2n*margin*deltaDen>scale,"row-zero reserve too small");
 fail(2n*margin*1000000000000n<scale,"oversized reserve control did not fail");
 reserve={row0Margin:String(margin),perturbationScale:String(scale),delta:"1/2500000000000",residualNumeratorOver2DeltaDen:String(2n*margin*deltaDen-scale)};
}
return m}
const Z0=mat(c.Z0_lower,N);for(let i=0;i<N;i++){fail(Z0[i][0]===0n,"Z0 placeholder");for(let j=0;j<N;j++)fail(Z0[i][j]===Z0[swap[i]][swap[j]],"Z0 swap")}
// Construct the actual rational Z0 numerator at denominator 2*q*bd,
// then the D1 numerator and lift to the common weight denominator 2^80.
const denom=bd, wScale=2n**80n, z0Scale=2n*q;
const Z=Z0.map(row=>row.map(x=>x*z0Scale));Z[0][0]=-bn*q;
for(let i of [1,2])Z[i][0]=Z[0][i]=p*denom;
const main=zero(N);
for(let i=0;i<N;i++)for(let j=0;j<N;j++)main[i][j]=((shift[i]!==-1&&shift[j]!==-1?Z[shift[i]][shift[j]]:0n)-Z[i][j])*wScale;
fail(Array.isArray(c.cube)&&c.cube.length===N-3,"cube coverage count");
let by=new Map(), sparse=new Map();
for(let cb of c.cube){let m=num(cb.m,N);fail(m>=3&&!by.has(m),"cube omission/duplicate");by.set(m,cb);let D=new Map();fail(Array.isArray(cb.Z),"sparse Z");for(let e of cb.Z){fail(Array.isArray(e)&&e.length===3&&integer(e[2]),"sparse tuple");let a=num(e[0],N),b=num(e[1],N),key=a*N+b;fail(a>0&&b>0&&!D.has(key),"sparse Z invalid/duplicate");D.set(key,e[2])}D.set(m*N,denom/2n);sparse.set(m,D)}
const weight=Array(21).fill(0n);for(let d=2;d<=20;d++){let t=BigInt(d),n=(p**t)*wScale,v=q**t;weight[d]=(n+v-1n)/v;fail(weight[d]*v>=n,"weight enclosure")}
let supportCells=0n;
for(let m=3;m<N;m++){fail(by.has(m),"cube coverage");let D=sparse.get(m),other=sparse.get(swap[m]);fail(other!==undefined,"swap cube missing");for(let [key,v] of D){let i=Math.floor(key/N),j=key%N;fail((other.get(swap[i]*N+swap[j])??0n)===v,"cube swap equivariance")}
let cb=by.get(m),R=cb.Rd.map(v=>num(v,N)),C=cb.Cd.map(v=>num(v,N));fail(new Set(R).size===R.length&&new Set(C).size===C.length&&R.length>0&&C.length>0,"support indices");
const P=mat(cb.P_lower,R.length),Q=mat(cb.Q_lower,C.length),block=zero(R.length+C.length);
const wm=weight[mons[m][0]+mons[m][1]]*z0Scale;
for(let i=0;i<R.length;i++)for(let j=0;j<R.length;j++){block[i][j]=P[i][j];main[R[i]][R[j]]-=wm*P[i][j]}
for(let i=0;i<C.length;i++)for(let j=0;j<C.length;j++){block[R.length+i][R.length+j]=Q[i][j];main[C[i]][C[j]]-=wm*Q[i][j]}
let ri=new Map(R.map((v,i)=>[v,i])),ci=new Map(C.map((v,i)=>[v,i]));
// Check every pair, including implicit zero entries, directly against J^* Z_m J - Z_m.
for(let i=0;i<N;i++)for(let j=0;j<N;j++){let v=(shift[i]>=0&&shift[j]>=0?(D.get(shift[i]*N+shift[j])??0n):0n)-(D.get(i*N+j)??0n);supportCells++;if(v!==0n){fail(ri.has(i)&&ci.has(j),"cube support "+m);let a=ri.get(i),b=R.length+ci.get(j);block[a][b]=block[b][a]=v}}
let delta=pd(block,cb.w,"cube "+m);cubeRows+=BigInt(block.length);if(minCube===null||delta<minCube)minCube=delta;
}
mainMin=pd(main,c.M1_witness,"main");
return {cubeCount:by.size,mainCount:1,dimension:N,cubeRows:String(cubeRows),allResidualRows:String(diagRows),lowerEntries:String(lowerEntries),supportCells:String(supportCells),minCubeResidual:String(minCube),mainMinResidual:String(mainMin),reserve};
}
const fs=require('node:fs'),zlib=require('node:zlib'),crypto=require('node:crypto');
const bytes=fs.readFileSync(process.argv[2]);const sha=crypto.createHash('sha256').update(bytes).digest('hex');if(sha!=='375c112bce79bffb876776064887a8997c7ba43f615ac5ba297b8d9775796c2f')throw Error('source digest');const c=parseExactAscii(zlib.gunzipSync(bytes));console.log(JSON.stringify(audit(c),null,2));
const tests=[];function bad(name,apply,undo){apply();try{audit(c);throw Error('UNEXPECTED ACCEPT')}catch(e){if(String(e).includes('UNEXPECTED ACCEPT'))throw e;tests.push({name,error:String(e)})}finally{undo()}}
const item=c.cube[c.cube.length-1];bad('omitted cube',()=>c.cube.pop(),()=>c.cube.push(item));const old=c.Z0_lower[1][1];bad('broken swap',()=>c.Z0_lower[1][1]=old+1n,()=>c.Z0_lower[1][1]=old);const v=c.cube[0].w.L[0][0];bad('corrupted Gram witness',()=>c.cube[0].w.L[0][0]=v+(1n<<100n),()=>c.cube[0].w.L[0][0]=v);console.log(JSON.stringify(tests,null,2));
