// Standalone exact verifier: node verify.cjs /path/to/pinned/matching.tsv
function compareRequests(text,patch){
 const M=new Uint8Array(32768);for(const line of text.trim().split(/\r?\n/).slice(1)){const [r,w,h,t]=line.split("\t");if(+r===7&&+w===15)M[parseInt(h,16)]=+t;}
 let N=M.slice();for(const [h,o,t] of patch){let a=parseInt(h,16);if(N[a]!==o)throw Error("patch mismatch");N[a]=t;}
 function tau(P,m){let u=P.length>7?P[P.length-8]:0,h=0;for(let i=Math.max(0,P.length-7);i<P.length;i++){let j=P[i]-u;if(j<=15)h|=1<<(j-1);}return m[h]?u+m[h]:0}
 function req(P,m){let del=[],add=[],set=new Set(P);for(let i=0;i<P.length;i++){let e=P[i],Q=P.filter((_,j)=>i!==j);for(let j=0;j<Q.length&&Q[j]<e;j++){let d=Q[j];if(tau(Q.filter((_,k)=>k!==j),m)===d)del.push([e,d]);}}
 for(let a=1;a<=P[P.length-1]+15;a++)if(!set.has(a)){let Q=[...P,a].sort((x,y)=>x-y),d=tau(Q,m);if(d>a)add.push([a,d]);}return {del,add}}
 let count=0,diff=0,delDiff=0,addDiff=0,oldD=0,newD=0,oldA=0,newA=0,first=[],contiguous=[];let affected=[];
 function compare(P,tag){let x=req(P,M),y=req(P,N),dc=JSON.stringify(x.del)!==JSON.stringify(y.del),ac=JSON.stringify(x.add)!==JSON.stringify(y.add);count++;oldD+=x.del.length;newD+=y.del.length;oldA+=x.add.length;newA+=y.add.length;if(dc||ac){diff++;delDiff+=+dc;addDiff+=+ac;if(first.length<8)first.push({tag,P,x,y});affected.push({tag,P,old:x,new:y})}return dc||ac}
 function rec(P,prev,left){if(P.length===16){compare(P,"central");return;}for(let d=prev;d<=16&&d<=left;d++){if((16-P.length)*d>left)break;rec([...P,P.length+1+d],d,left-d)}}
 rec([],0,30);let central=count;for(let k=9;k<=16;k++){let P=Array.from({length:k},(_,i)=>i+1);contiguous.push({k,diff:compare(P,"contiguous")})}
 // Exact change in W(m), with numerator at scale 2^176. Only rank seven altered.
 let ds=[];for(let m=7;m<=15;m++){let a=0n,z=0n;for(let h=0;h<32768;h++){let pc=0,sum=0;for(let j=0;j<15;j++)if(h>>j&1){pc++;sum+=j+1;}if(pc!==7)continue;for(const [t,old] of [[M[h],true],[N[h],false]])if(t&&!( (h|(1<<(t-1)))>>m)){let below=0;for(let j=0;j<t-1;j++)below+=h>>j&1;let v=BigInt(176-(sum-28)-(t-below));if(old)a+=1n<<v;else z+=1n<<v;}}ds.push({m,old:String(a),new:String(z),delta:String(z-a),nonnegative:z>=a});}
 return {central,contiguous,count,diff,delDiff,addDiff,oldD,newD,oldA,newA,first,affected,W_delta:ds}
}


function finiteIncrement(text,patch){
 const D=1n<<176n,bs=[144,182,183,252,641],max=641,F=32767,M=new Uint8Array(32768);for(const line of text.trim().split(/\r?\n/).slice(1)){const [r,w,h,t]=line.split("\t");if(+r===7&&+w===15)M[parseInt(h,16)]=+t;}
 const N=M.slice();for(const [h,o,t] of patch){let a=parseInt(h,16);if(N[a]!==o)throw Error("patch mismatch");N[a]=t;}
 const L=[],U=[];for(let a=0;a<=max;a++){L.push(Array(max-a+1));U.push(Array(max-a+1));for(let e=0;e<=max-a;e++){if(a===0||e===0){L[a][e]=D;U[a][e]=D;}else if(a>e){L[a][e]=L[e][a];U[a][e]=U[e][a];}else{let v=1n<<BigInt(a);L[a][e]=L[a-1][e]+L[a][e-1]/v;U[a][e]=U[a-1][e]+(U[a][e-1]+v-1n)/v;}}}
 function suffix(m){let A=Array(8).fill(0n),W=Array(max+1).fill(0n);for(let h=0;h<=F;h++){let t=m[h];if(!t)continue;let i=0,s=0,below=0;for(let k=1;k<=15;k++)if(h>>(k-1)&1){i++;s+=k;if(k<t)below++;}
 let delta=s-i*(i+1)/2,v=t-below,j=7-i,exp=176-delta-v-j*(15-i);if(exp<0||j<0)throw Error("weight");let value=1n<<BigInt(exp);A[j]+=value;
 if(j===0){let last=Math.max(t,32-Math.clz32(h));for(let n=last;n<15;n++)W[n]+=value;}
 }
 for(let n=15;n<=max;n++)for(let j=0;j<=Math.min(7,n-15);j++)W[n]+=A[j]*L[j][n-15-j]/D;
 return {A,W};}
 let x=suffix(M),y=suffix(N);if(!x.A.every((v,j)=>j===0?y.A[j]>v:y.A[j]===v))throw Error("not rank7-only");
 if(!x.W.every((v,n)=>y.W[n]>=v))throw Error("nonmonotone suffix");
 function vertex(s,d,W){if(s<7)throw Error("short");let c=s-7,T=0n;for(let j=0;j<=(c===0?0:Math.min(d,21));j++){let prefix=c===0?D:L[c-1][j];T+=(prefix*W[7+d-j]/D)>>BigInt(9*j);}return (D*T*(1n<<BigInt(d)))/(U[s][d]*((1n<<BigInt(d))-1n));}
 let out=[];for(let b of bs){let del=Array(b).fill(0n);for(let s=7;s<b;s++){let d=b-s;let a=vertex(s,d,x.W),z=vertex(s,d,y.W);if(z<a)throw Error("negative vertex");del[s]=z-a;}
 let num=0n,bin=1n,nonzero=0,interior=0;for(let h=0;h<b;h++){let v=del[h]<del[b-1-h]?del[h]:del[b-1-h];if(v>0n)nonzero++;if(h>=7&&h<=b-8){if(v<=0n)throw Error("not positive interior");interior++;}num+=bin*v;bin=bin*BigInt(b-1-h)/BigInt(h+1);}
 let den=(1n<<BigInt(b-1))*D;let scaled=num*10n**24n/den;
 out.push({b,numerator:String(num),denominator:String(den),increment_floor_1e24:String(scaled),increment_approx:Number(num)/Number(den),nonzero_orientation_independent_heights:nonzero,interior,vertex_count:b});
 }
 return {D:String(D),A_delta:y.A.map((v,i)=>String(v-x.A[i])),W_monotone_count:x.W.length,vertex_floor_checks:bs.reduce((n,b)=>n+b-7,0),out};
}


function validateGeometry(M){
 const upper=new Map(),adj=new Map();for(const [h,t] of M){if(!Number.isInteger(h)||h<0||h>=32768||!Number.isInteger(t)||t<1||t>15||h.toString(2).replace(/0/g,"").length>7||(h&(1<<(t-1))))throw Error("geometry");let u=h|(1<<(t-1));if(upper.has(u))throw Error("upper collision");upper.set(u,h);}
 for(const [u,h] of upper){let A=new Set();for(let j=0;j<15;j++)if(u>>j&1){let k=u^(1<<j);if(k!==h&&M.has(k))A.add(k);}adj.set(h,A);}
 let edges=0,paths=0;for(const [h,A] of adj){edges+=A.size;for(const k of A)for(const l of adj.get(k)){paths++;if(adj.get(l).has(h))throw Error("triangle");}}return {count:M.size,edges,paths};
}
function certificate(text,changes,compareRequests,finiteIncrement){
 const M=new Map();for(const line of text.trim().split(/\r?\n/).slice(1)){let [r,w,h,t]=line.split("\t");if(+r===7&&+w===15){let a=parseInt(h,16);if(M.has(a))throw Error("duplicate lower");M.set(a,+t);}}
 const N=new Map(M),patch=[],seen=new Set();for(const [h,t] of changes){let a=parseInt(h,16);if(seen.has(a)||a.toString(2).replace(/0/g,"").length!==7)throw Error("patch");seen.add(a);patch.push([h,M.get(a)??0,t]);if(t)N.set(a,t);else N.delete(a);}
 let before=validateGeometry(M),after=validateGeometry(N);if(before.count!==15828||after.count!==15831)throw Error("count");
 let req=compareRequests(text,patch);if(req.central!==26103||req.diff!==0||!req.W_delta.every(x=>x.nonnegative)||req.oldD!==132665||req.oldA!==136467)throw Error("reader or suffix");
 let inc=finiteIncrement(text,patch);if(inc.vertex_floor_checks!==1367||inc.out.some(x=>BigInt(x.increment_floor_1e24)<9699498334n))throw Error("increment");
 function rejects(g){try{g()}catch(e){return true}throw Error("negative control accepted");}
 const controls=[rejects(()=>validateGeometry(new Map([[1,2],[2,1]]))),rejects(()=>validateGeometry(new Map([[1,2],[2,3],[4,1]]))),rejects(()=>validateGeometry(new Map([[1,1]]))),rejects(()=>finiteIncrement(text,[]))];
 return {before,after,requests:{central:req.central,contiguous:req.contiguous.length,delta:req.diff,deletions:req.oldD,additions:req.oldA},increment:inc,negative_controls:controls.length};
}
const PATCH=[["3e88",15],["3ec0",0],["5e0a",9],["5e42",3],["5e48",2],["5ec0",4],["6e82",3],["6e84",4],["6e88",5],["6e90",2],["6ec0",13],["7606",9],["7682",1],["7684",2],["7688",0],["7702",0],["7704",7],["7942",5],["7950",8],["7960",1],["7e80",3]];
if(require.main===module){const fs=require('fs'),crypto=require('crypto');if(process.argv.length!==3)throw Error('supply the pinned matching.tsv');const raw=fs.readFileSync(process.argv[2]);if(crypto.createHash('sha256').update(raw).digest('hex')!=='992d2411f04680aa866428c5f8817b3d23f82b048e1414ce0676acc713ba27f2')throw Error('source digest mismatch');console.log(JSON.stringify(certificate(raw.toString('utf8'),PATCH,compareRequests,finiteIncrement),null,2));}
module.exports={certificate,compareRequests,finiteIncrement,PATCH};
