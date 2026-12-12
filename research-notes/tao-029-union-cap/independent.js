'use strict';
function replay(W=[]){
const assert=(b,m)=>{if(!b)throw Error(m)}, B=BigInt;
function max3(n,d){assert(d>0n,"den");if(n < -d)return 1;if(2n*n < -d)return 2;if(3n*n < -d)return 3;if(n<0n)return 4;if(3n*n>=d){assert(5n*n<2n*d,"10 code threshold");return 9}if((7n*n+d)**2n>=8n*d*d)return 8;if(3n*n**3n-9n*n*n*d-3n*n*d*d+d**3n<=0n)return 7;return 6}
function single(q,d){return q>d?0:q===d?1:max3(d-2n*q,2n*(d-q))}
function bound(t,d,l,h,b=100){
t=B(t);d=B(d);l=B(l);h=B(h);b=B(b);if(t===-d)return [0,0,0,0];let D=2n*b*b*(d*d-t*t),X=d*(l+h)**2n*(d-t),Y=d*(h-l)**2n*(d+t);
let sym=single(2n*d*l*l,b*b*(d+t)),mix=single(X+Y,D);
if(mix===0)return [sym,mix,0,0];
let old;if(5n*t>=-2n*d){old=max3(D-2n*X+2n*Y,2n*(D-X-Y))}else{old=4;while(old>0&&2n*B(old)*X>B(old+1)*D)old--}
old=Math.min(sym,2*mix,old);
let cap=X+Y===D?1:Math.min(sym,2*mix,max3(D-2n*X+2n*Y,2n*(D-X-Y)));
let newBound=cap;while(newBound>0&&2n*(B(newBound*newBound)*X+B(newBound%2)*Y)>B(newBound*(newBound+1))*D)newBound--;
return [sym,mix,old,Math.min(old,newBound)];
}
let grid=0,strict=0,strong=0,refined=0,hist={},ex=null;
for(let t=-100;t<=50;t++)for(let l=40;l<=50;l++)for(let h=l;h<=50;h++){let [s,m,o,c]=bound(t,100,l,h);grid++;assert(m<=c&&c<=s,"union consistency");if(o<s)strict++;let k=Math.min(s,2*m)-o;if(k>0)strong++;if(c<o)refined++;hist[k]=(hist[k]||0)+1;if(t===-36&&l===40&&h===50)ex={s,m,o,c}}
let roots=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let a of [-1,1])for(let b of [-1,1]){let v=Array(5).fill(0);v[i]=a;v[j]=b;roots.push(v)}
let G=roots.map(v=>roots.map(w=>v.reduce((s,x,i)=>s+x*w[i],0)));let pairs=0,completions=0;
for(let l=40;l<=49;l++)for(let h=l+1;h<=50;h++)for(let i=0;i<40;i++)for(let j=i+1;j<40;j++){let M=bound(G[i][j],2,l,h)[3],I=roots.map((_,z)=>z).filter(z=>z!==i&&z!==j).map(z=>+(100*Math.min(G[i][z],G[j][z])>=2*l&&100*Math.max(G[i][z],G[j][z])>=2*h));let k=I.reduce((s,x)=>s+x,0),f=0,g=0;assert(k<=M,"root cap");for(let z=0;z<38;z++)for(let w=z+1;w<38;w++){f+=2*M-38*(I[z]+I[w]);g+=(M-1)*(I[z]+I[w])-74*I[z]*I[w];completions++}assert(f===38*37*(M-k)&&g===37*k*(M-k),"transfer");pairs++}
const rows=[];for(const [name,w] of W){let pair=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)pair.push([i,j]);let checks=[];for(const [l,h] of [[40,45],...[40,41,42,43,44,45,46,47,48,49].map(l=>[l,50])]){let bins={};for(const a of w.support){let G=Array.from({length:4},()=>Array(4).fill(w.den));pair.forEach(([i,j],z)=>G[i][j]=G[j][i]=a[z]);for(const [i,j] of pair){let t=G[i][j],[s,m,o,c]=bound(t,w.den,l,h);let I=[0,1,2,3].filter(z=>z!==i&&z!==j).map(z=>+(100*Math.min(G[i][z],G[j][z])>=l*w.den&&100*Math.max(G[i][z],G[j][z])>=h*w.den));let row=bins[t]??=[0n,0n,0n,0n];for(const [idx,M] of [[0,Math.min(s,2*m)],[2,c]]){row[idx]+=B(a[6])*B(2*M-(w.N-2)*(I[0]+I[1]));row[idx+1]+=B(a[6])*B((M-1)*(I[0]+I[1])-2*(w.N-3)*I[0]*I[1]);}}}checks.push({l,h,negative:Object.values(bins).filter(v=>v[2]<0n||v[3]<0n).length,additional:Object.entries(bins).filter(([t,v])=>(v[0]>=0n&&v[2]<0n)||(v[1]>=0n&&v[3]<0n)).map(([t,v])=>[t,...v.map(String)])})}rows.push({name,atoms:w.support.length,checks})}
return {grid,strict,strong,refined,hist,example:ex,D5:{pairs,completions,equalities:2*pairs},rows};
}
const fs=require('fs'); console.log(JSON.stringify(replay(process.argv.slice(2).map(p=>[require('path').basename(p),JSON.parse(fs.readFileSync(p,'utf8'))])),null,2));
