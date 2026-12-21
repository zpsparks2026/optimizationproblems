'use strict';
const H=[1125,1200,1300,1400,1440,1460], C=[0,1,2,3,4,6], active=[2,3,4,5,8,9,10,11,14,15,16,17,20,21,22,26,27,28,32,33,34,38,39,40,41,44,45,46,50,51,52,56,57,58,62,63,64,68,69,70,74,75,76,80,81,86,87,92,93,98,104,110,116,122,128,129,130,131,135,136,137,141,142,143,147,148,149,153,154,155,158,159,160,161,164,165,166,167,170,171,172,173,176,177,178,179,182,183,184,188,189,190,194,195,196,200,201,206,207,212,217,218,219,220,221,223,224,225,226,227,229,230,231,232,235,236,237,238,241,242,243,244,247,248,249,250,253,254,255,256,259,260,261,262,265,266,267,268,271,272,273,274,277,278,279,283,284,285,289,290,295,296,301,302];
function makeCompiler(H,C,active){
 const old=[],fresh=[];
 for(const kind of ['self','union','cross'])for(const h of H)for(const k of H)if(kind==='self'?h<=k:h<k)for(const c of C)old.push([kind,h,k,c]);
 for(const kind of ['union','intersection','cross'])for(const h of H)for(const k of H)if(h<k)for(const c of C)fresh.push([kind,h,k,c]);
 const ck=(d,t,h,k)=>{if(t===-d)return 0;const a=d*(h*h+k*k)-2n*t*h*k,b=d*(d*d-t*t);if(2n*a<b)return 6;for(let m=4n;m>=1n;m--)if(2n*m*a<(m+1n)*b)return Number(m);return 0};
 const cop2=(a,b,c)=>a>=0n&&c>=0n&&(b>=0n||b*b<=a*c);
 function cop(M){for(let i=0;i<M.length;i++){if(M[i][i]<0n)return false;for(let j=i+1;j<M.length;j++)if(!cop2(M[i][i],M[i][j],M[j][j]))return false}
 if(M.length===3)for(let i=0;i<3;i++){let [j,k]=[0,1,2].filter(v=>v!==i),a=M[i][i],b=M[i][j],c=M[i][k];if(b<0n&&c<0n)return cop2(a*M[j][j]-b*b,a*M[j][k]-b*c,a*M[k][k]-c*c)}return true}
 function profiles(d,t,h,k,brute=false){
 if(t===-d)return [[0,0,0]];
 const den=d*(d*d-t*t), Q=(x,y,u,v)=>d*(x*u+y*v)-t*(x*v+y*u);
 const old=ck(d,t,h,h), single=ck(d,t,h,k), inter=ck(d,t,k,k), rank=2n*Q(h,k,k,h)>=den?4:6;
 const local=(a,b,c)=>{let m=BigInt(a+b+c);if(!m)return true;
 let x=BigInt(a)*h+BigInt(b+c)*k,y=BigInt(b)*h+BigInt(a+c)*k;
 if(2n*Q(x,y,x,y)>=m*(m+1n)*den)return false;
 let arr=[[a,h,k],[b,k,h],[c,k,k]].filter(z=>z[0]).map(([n,x,y])=>[BigInt(n),BigInt(n)*x,BigInt(n)*y]);
 return cop(arr.map(([n,x,y],i)=>arr.map(([m,u,v],j)=>(n*m+(i===j?n:0n))*den-2n*Q(x,y,u,v))))};
 const ok=new Set(),P=[];
 for(let a=0;a<=old;a++)for(let b=0;b<=old-a;b++)for(let c=0;c<=old-a-b;c++){
 if(a+c>single||b+c>single||c>inter||a+b+c>rank)continue;
 let valid=local(a,b,c);
 if(brute){for(let i=0;i<=a&&valid;i++)for(let j=0;j<=b&&valid;j++)for(let l=0;l<=c&&valid;l++)valid=local(i,j,l)}
 else valid=valid&&(!a||ok.has(`${a-1},${b},${c}`))&&(!b||ok.has(`${a},${b-1},${c}`))&&(!c||ok.has(`${a},${b},${c-1}`));
 if(valid){ok.add(`${a},${b},${c}`);P.push([a,b,c])}}
 return P}
 function bounds(P){let U=0,I=0,V=0;for(const [a,b,c] of P){U=Math.max(U,a+b+c);if(c)I=Math.max(I,a+b+c);if(a+c)V=Math.max(V,b+c)}return [U,I,V]}
 const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
 function matrix(D,dots){D=BigInt(D);const M=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?D:0n));E.forEach(([i,j],k)=>M[i][j]=M[j][i]=BigInt(dots[k]));return M}
 function compile(D,dots,N=43){if(!Number.isInteger(N)||N<4)throw Error('N');let G=matrix(D,dots);D=BigInt(D);
 const d=D*2000n,M=G.map(row=>row.map(x=>x*2000n));if(D<=0n||dots.some(x=>BigInt(x)<-D||2n*BigInt(x)>D))throw Error('Gram domain');
 const all=Array(306).fill(0),out=Array(fresh.length).fill(0),cache=new Map(),K=N-3;
 const labels=new Map(old.map((x,i)=>[x.join(','),i])),F=new Map(fresh.map((x,i)=>[x.join(','),i]));
 const add=(A,L,key,val)=>{const i=L.get(key.join(','));if(i===undefined)throw Error('label');A[i]+=val};
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(i!==j){
 const [x,y]=[0,1,2,3].filter(v=>v!==i&&v!==j),t=M[i][j];
 for(const h0 of H)for(const k0 of H)if(h0<=k0){
 const h=BigInt(h0)*D,k=BigInt(k0)*D;
 const a=+(M[i][x]<-h&&M[j][x]<-k),b=+(M[i][y]<-h&&M[j][y]<-k);
 const e=+(M[i][x]<-k&&M[j][x]<-h),f=+(M[i][y]<-k&&M[j][y]<-h);
 if(!(a+b+e+f))continue;
 const ca=ck(d,t,h,k),cu=ck(d,t,h,h),dx=Math.max(a,e),dy=Math.max(b,f),ix=a*e,iy=b*f;
 add(all,labels,['self',h0,k0,ca],(ca-1)*(a+b)-2*K*a*b);
 if(h0===k0)continue;
 add(all,labels,['union',h0,k0,cu],(cu-1)*(a+b)-K*(a*dy+b*dx));
 add(all,labels,['cross',h0,k0,ca],ca*(a+b)-ix-iy-K*(a*f+b*e));
 const key=`${t},${h},${k}`;if(!cache.has(key))cache.set(key,bounds(profiles(d,t,h,k)));
 const [U,I,V]=cache.get(key);
 add(out,F,['union',h0,k0,cu],(U-1)*(a+b)-K*(a*dy+b*dx));
 add(out,F,['intersection',h0,k0,cu],(I-1)*(ix+iy)-K*(ix*dy+iy*dx));
 add(out,F,['cross',h0,k0,ca],V*(a+b)-ix-iy-K*(a*f+b*e));
 }}
 return {oldAll:all,legacy:active.map(i=>all[i]),strengthened:out}}
 return {old,fresh,active,profiles,bounds,compile,matrix,E,ck}
}
module.exports=makeCompiler(H,C,active);
