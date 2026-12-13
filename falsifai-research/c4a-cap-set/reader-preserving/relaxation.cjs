function restrictedRelaxation(text){
 const R=7,W=15,N=1<<W,F=N-1,M=new Uint8Array(N),pop=new Uint8Array(N);for(let i=1;i<N;i++)pop[i]=pop[i>>1]+(i&1);
 for(const l of text.trim().split(/\r?\n/).slice(1)){let [r,w,h,t]=l.split("\t");if(+r===R&&+w===W)M[parseInt(h,16)]=+t;}
 const forbid=new Uint16Array(N),fixed=new Uint8Array(N);
 function touch(P,row,kind){let u=P.length>7?P[P.length-8]:0,h=0;for(let i=Math.max(0,P.length-7);i<P.length;i++){let j=P[i]-u;if(j<=15)h|=1<<(j-1);}
 let t=row-u,mask=kind==="del"?(t>=1&&t<=15?1<<(t-1):0):(t<1?F:t>=15?0:F^((1<<t)-1));
 if(M[h]&&(mask&(1<<(M[h]-1))))fixed[h]=1;else forbid[h]|=mask;
 }
 function requests(P){let set=new Set(P);for(let i=0;i<P.length;i++){let e=P[i],Q=P.filter((_,j)=>i!==j);for(let j=0;j<Q.length&&Q[j]<e;j++)touch(Q.filter((_,k)=>k!==j),Q[j],"del");}for(let a=1;a<=P[P.length-1]+15;a++)if(!set.has(a))touch([...P,a].sort((x,y)=>x-y),a,"add");}
 let profiles=0;function rec(P,prev,left){if(P.length===16){profiles++;requests(P);return;}for(let d=prev;d<=16&&d<=left;d++){if((16-P.length)*d>left)break;rec([...P,P.length+1+d],d,left-d)}}
 rec([],0,30);for(let k=9;k<=16;k++)requests(Array.from({length:k},(_,i)=>i+1));
 function weight(h,t){let d=0,k=R,v=255n;for(let j=0;j<W;j++){d+=k;if(h&(1<<j)){v*= (1n<<BigInt(k))-1n;k--;}}return v<<BigInt(128-d-t+pop[h&((1<<(t-1))-1)]-8);}
 const all=[];
 for(let rank=0;rank<=7;rank++){
 const H=[],fixedU=new Set(),E=new Map(),V=new Set();let orig=0n,base=0n;
 for(let a=0;a<N;a++)if(pop[a]===rank){if(M[a])orig+=weight(a,M[a]);if(fixed[a]){if(!M[a])throw Error("fixed absent");let u=a|(1<<(M[a]-1));if(fixedU.has(u))throw Error("fixed collision");fixedU.add(u);base+=weight(a,M[a]);}else H.push(a);}
 for(let a of H){let es=[];for(let j=0;j<W;j++)if(!(a>>j&1)&&!(forbid[a]>>j&1)){let u=a|(1<<j);if(fixedU.has(u))continue;es.push([u,weight(a,j+1)]);V.add(u);}if(M[a]&&!es.some(x=>x[0]===(a|(1<<(M[a]-1)))))throw Error("old edge excluded");E.set(a,es);}
 H.sort((a,b)=>{let x=E.get(a).reduce((v,e)=>e[1]>v?e[1]:v,0n),y=E.get(b).reduce((v,e)=>e[1]>v?e[1]:v,0n);return x>y?-1:x<y?1:a-b;});
 const owner=new Map(),match=new Map(),mw=new Map();let gainSum=0n,relax=0,aug=0;
 for(let a of H){if(!E.get(a).length)continue;let ds=new Map([[a,0n]]),prev=new Map(),via=new Map(),que=[a],queued=new Set([a]),best=0n,end=a,endU=null;
 for(let z=0;z<que.length;z++){let h=que[z];queued.delete(h);let d=ds.get(h);if(d>best){best=d;end=h;endU=null;}
 for(let [u,w] of E.get(h)){let k=owner.get(u);if(k===h)continue;if(k===undefined){if(d+w>best){best=d+w;end=h;endU=u;}}else{let v=d+w-mw.get(k);if(!ds.has(k)||v>ds.get(k)){ds.set(k,v);prev.set(k,h);via.set(k,u);relax++;if(!queued.has(k)){que.push(k);queued.add(k);}if(que.length>1000000)throw Error("relax loop");}}}}
 if(best<=0n)continue;let assignments=[[end,endU]],visited=new Set([end]),cur=end;while(cur!==a){let h=prev.get(cur),u=via.get(cur);if(h===undefined||visited.has(h))throw Error("path");visited.add(h);assignments.push([h,u]);cur=h;}
 for(let [h,u] of assignments)if(match.has(h)){owner.delete(match.get(h));match.delete(h);mw.delete(h);}
 for(let [h,u] of assignments)if(u!==null){if(owner.has(u))throw Error("augment collision");let w=E.get(h).find(e=>e[0]===u)[1];owner.set(u,h);match.set(h,u);mw.set(h,w);}
 gainSum+=best;aug++;
 }
 const primal=[...mw.values()].reduce((a,b)=>a+b,0n);if(primal!==gainSum)throw Error("gain accounting");
 // Independently certify with exact integer dual. Unmatched lower and unused upper potentials vanish.
 const price=new Map([...V].map(u=>[u,0n])),adj=new Map([...V].map(u=>[u,[]]));
 for(let a of H){let m=match.get(a);if(m===undefined){for(let [u,w] of E.get(a))if(w>price.get(u))price.set(u,w);}else for(let [u,w] of E.get(a))adj.get(m).push([u,w-mw.get(a)]);}
 let q=[...V],queued=new Set(q),dualSteps=0;for(let z=0;z<q.length;z++){let u=q[z];queued.delete(u);let v=price.get(u);for(let [t,d] of adj.get(u))if(v+d>price.get(t)){price.set(t,v+d);if(!queued.has(t)){q.push(t);queued.add(t);}if(q.length>1000000)throw Error("dual cycle");}dualSteps++;}
 let loSum=0n,ineq=0;for(let a of H){let m=match.get(a),lo=m===undefined?0n:mw.get(a)-price.get(m);if(lo<0n)throw Error("negative lower");loSum+=lo;for(let [u,w] of E.get(a)){if(lo+price.get(u)<w)throw Error("dual inequality");ineq++;}}
 let hiSum=0n;for(let [u,v] of price){if(v<0n||(!owner.has(u)&&v!==0n))throw Error("upper complementary");hiSum+=v;}
 if(loSum+hiSum!==primal)throw Error("dual gap");
 all.push({rank,fixed:fixedU.size,free:H.length,edges:ineq,upper:V.size,augmentations:aug,relax,dualSteps,original:String(orig),relaxed:String(base+primal),gain:String(base+primal-orig)});
 }
 return {profiles,rows:all,original:String(all.reduce((s,x)=>s+BigInt(x.original),0n)),relaxed:String(all.reduce((s,x)=>s+BigInt(x.relaxed),0n)),gain:String(all.reduce((s,x)=>s+BigInt(x.gain),0n)),gainDecimal:Number(all.reduce((s,x)=>s+BigInt(x.gain),0n))/2**128};
}
if(require.main===module){const fs=require('fs'),crypto=require('crypto');if(process.argv.length!==3)throw Error('supply pinned matching.tsv');const raw=fs.readFileSync(process.argv[2]);if(crypto.createHash('sha256').update(raw).digest('hex')!=='992d2411f04680aa866428c5f8817b3d23f82b048e1414ce0676acc713ba27f2')throw Error('source digest mismatch');const v=restrictedRelaxation(raw.toString('utf8'));if(v.original!=='106656924751986385749975958101430272000'||v.relaxed!=='106656924804074060679685780085365800960')throw Error('certificate mismatch');console.log(JSON.stringify(v,null,2));}
module.exports=restrictedRelaxation;
