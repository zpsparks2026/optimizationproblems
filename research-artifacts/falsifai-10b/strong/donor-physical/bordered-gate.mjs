function independentGate(x,c,p){
 const Q=10n**70n,O=[0n,0n],U=[Q,Q];
 function fl(a,b){if(b<=0n)throw Error("den");return a/b-(a<0n&&a%b!==0n?1n:0n)}
 const ce=(a,b)=>-fl(-a,b),rat=(a,b)=>[fl(a*Q,b),ce(a*Q,b)];
 function val(s){s=String(s);if(s.includes("/")){let [a,b]=s.split("/").map(BigInt);return rat(a,b)}let m=s.match(/^(-?)(\d+)(?:\.(\d+))?$/);if(!m)throw Error("decimal "+s);let frac=m[3]||"";return rat(BigInt(m[1]+m[2]+frac),10n**BigInt(frac.length))}
 const A=(a,b)=>[a[0]+b[0],a[1]+b[1]],N=a=>[-a[1],-a[0]],S=(a,b)=>A(a,N(b)),M=(a,b)=>{let t=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[fl(t.reduce((x,y)=>x<y?x:y),Q),ce(t.reduce((x,y)=>x>y?x:y),Q)]},D=(a,b)=>{if(b[0]<=0n)throw Error("nonpositive division");return M(a,[fl(Q*Q,b[1]),ce(Q*Q,b[0])])},sum=a=>a.reduce(A,O),scale=(a,n)=>M(a,val(n));
 function isqrt(n){let v=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let t=(v+n/v)/2n;if(t>=v)return v;v=t}}
 const q=isqrt(Q*Q/2n),h=[q,q+1n];
 // Each term is [radial power, Fourier charge, complex coefficient].
 const B=[[[0,0,U,O]],[[2,0,U,O],[0,0,N(U),O]],[[2,2,h,O]],[[0,0,O,U]],[[2,0,O,U],[0,0,O,N(U)]],[[2,2,O,N(h)]],[[1,1,U,O]],[[3,1,h,O],[1,1,scale(h,-2),O]],[[1,1,O,U]],[[3,1,O,h],[1,1,O,scale(h,-2)]],[[1,-1,U,O]],[[1,-1,O,U]]];
 let old=String(c.profile).startsWith("base"),eps=val(old?"0.74":"0.7414"),beta=val(p.beta),ell=val(p.ell),node=val(c.node),lam=val(c.lambda);
 if(JSON.stringify(p.nodes[x.index].slice(0,2))!==JSON.stringify([c.node,c.cap])||(!old&&p.nodes[x.index][2]!==c.lambda)||(old&&c.lambda!=="1"))throw Error("source mapping");
 let conv=v=>v.map(t=>BigInt(t)*100000n);
 let P=x.symmetric.map(row=>row.map(a=>D(conv(a),lam))),T=x.antisymmetric.map(row=>row.map(a=>D(conv(a),lam))),mass=M(conv(x.mass),lam);
 let L=[[1,1,S(ell,scale(beta,2)),O],[3,1,beta,O]];
 function form(f,g,bank){let out=O;for(let [k,m,a,b] of f)for(let [l,n,c,d] of g){let freq=n-m,real=A(M(a,c),M(b,d)),imag=S(M(a,d),M(b,c));out=A(out,S(M(real,bank[k+l][2*Math.abs(freq)]),M(imag,freq<0?N(bank[k+l][2*Math.abs(freq)+1]):bank[k+l][2*Math.abs(freq)+1])))}return out}
 let G=Array.from({length:12},(_,i)=>Array.from({length:12},(_,j)=>form(B[i],B[j],P)));
 let v=B.map(b=>form(b,L,T)),z=v.map((a,i)=>A(a,M(node,G[i][0]))),K=A(A(A(mass,form(L,L,P)),scale(M(node,v[0]),2)),A(M(M(node,node),G[0][0]),D(scale(M(beta,beta),2),eps)));
 let E=p.E.map(row=>row.map(val)),R=p.R.map(row=>row.map(val)),W=Array.from({length:12},()=>Array(12).fill(O));
 for(let [k,H] of [[0,E],[3,E],[6,R],[8,R],[10,[[eps,O],[O,eps]]]])for(let i=0;i<H.length;i++)for(let j=0;j<H.length;j++)W[k+i][k+j]=H[i][j];
 const mult=(A,B)=>A.map(row=>B[0].map((_,j)=>sum(row.map((a,i)=>M(a,B[i][j])))));
 let C=mult(mult(W,G),W),wz=mult(W,z.map(a=>[a])).map(row=>row[0]);
 const cap=val(c.cap);
 let J=Array.from({length:13},(_,i)=>Array.from({length:13},(_,j)=>i===12&&j===12?S(cap,K):i===12?N(wz[j]):j===12?N(wz[i]):S(W[i][j],C[i][j])));
 // symmetric hull, subtract uncertainty row sums from exact integer midpoint.
 let mid=Array.from({length:13},()=>Array(13).fill(0n)),rad=Array(13).fill(0n);
 for(let i=0;i<13;i++)for(let j=i;j<13;j++){let lo=J[i][j][0]<J[j][i][0]?J[i][j][0]:J[j][i][0],hi=J[i][j][1]>J[j][i][1]?J[i][j][1]:J[j][i][1],m=fl(lo+hi,2n),rr=hi-m>m-lo?hi-m:m-lo;mid[i][j]=mid[j][i]=m;rad[i]+=rr;if(j!==i)rad[j]+=rr}
 let lower=mid.map((row,i)=>row.map((a,j)=>i===j?a-rad[i]:a)),upper=mid.map((row,i)=>row.map((a,j)=>i===j?a+rad[i]:a));
 // Exact fraction-free Bareiss elimination; all leading principal minors positive iff SPD.
 function minors(mat){let a=mat.map(row=>row.slice()),prior=1n,signs=[],min=[];for(let k=0;k<a.length;k++){let p=a[k][k];signs.push(p>0n?1:p<0n?-1:0);min.push(String(p));if(p<=0n)break;for(let i=k+1;i<a.length;i++)for(let j=k+1;j<a.length;j++){let n=a[i][j]*p-a[i][k]*a[k][j];if(n%prior)throw Error("nonexact Bareiss");a[i][j]=n/prior}prior=p}return{signs,min}}
 let pos=minors(lower);upper[12][12]-=Q/1000n;let red=minors(upper);if(pos.signs.length!==13||pos.signs.some(a=>a!==1)||red.signs.length!==13||red.signs[12]!==-1)throw Error("independent PSD or negative control failed "+JSON.stringify({profile:c.profile,index:x.index,pos:pos.signs,red:red.signs}));
 return{index:x.index,profile:c.profile,basePenalty:old,noAllowance:true,positiveLeadingMinors:pos.signs.length,negativeControlLastMinor: red.signs[12],minFinalDigits:pos.min[12].length,positiveFinalMinor:pos.min[12],negativeFinalMinor:red.min[12],maxRowRadius:String(rad.reduce((a,b)=>a>b?a:b,0n))};
}
export {independentGate};
