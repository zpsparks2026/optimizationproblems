console.log(JSON.stringify((function patchAudit(){
 const ok=(v,m)=>{if(!v)throw Error(m)};
 const next=(i,m,k)=>(i+m-k%m)%m,prev=(i,m,k)=>(i+k)%m,d=(i,m,k)=>(k+next(i,m,k)-i)/m;
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 function polynomial(n,h){let p=new Map([[0,-1],[1,1]]);for(let j=0;j<n;j++){let s=2**j*h,q=new Map;for(let [i,c] of p){q.set(i,(q.get(i)||0)-c);q.set(i+s,(q.get(i+s)||0)+c)}p=q}return [...p].filter(([i,c])=>c!==0).sort((a,b)=>a[0]-b[0])}
 const c={clockControls:0,stencilControls:0,patchWindows:0,constrainedSites:0,freeFillReplays:0,localForcingChecks:0,integralTransitionChecks:0,exactScalarGuards:0,examples:[]};
 let seed=0x1263;
 const bit=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>31};
 for(const [m,k,n,H,L] of [[15601,24727,4,3,4],[190537,301994,4,5,8]]){
   ok(gcd(m,k)===1,"primitive");let A=1n<<BigInt(k),B=3n**BigInt(m),R=A-B;ok(R>0n&&10000n*A<10001n*B,"positive small Lambda");ok(R*BigInt(2*m)**14n>A,"Lambda lower bound");
   ok(4n*2n**BigInt(n*(n-1)/2)*BigInt(H)**BigInt(n)*A<3n*BigInt(m)**BigInt(n-1)*R,"tiny weighted trace");
   const cap=Math.floor(87*m/200),a=2*m-k,D=(2**n-1)*H+1,W=2*L;
   for(let t=1;t<W;t++){let s=(t*k)%m;ok(Math.min(s,m-s)>D,"within-window rank spacing")}
   let occupied=new Uint8Array(m),fixed=new Int8Array(m);fixed.fill(-1);let plans=[];
   for(let h=1;h<=H;h++){let poly=polynomial(n,h);ok(poly.reduce((s,[i,v])=>s+v,0)===0,"zero sum");for(let sign of [-1,1]){let M=poly.filter(([s,v])=>v===sign*(h===1?2:1));ok(M.length>=(h===1?4:8),"sign taps");c.stencilControls++}
     for(let sign of [1,-1]){let chosen=null;for(let i=a+D+1;i<cap;i++){let ranks=[];let j=i;for(let t=0;t<L;t++)j=prev(j,m,k);let safe=true;for(let t=-L;t<L;t++){if(j<=D){safe=false;break}for(let s=j-D;s<=j;s++)if(occupied[s]){safe=false;break}if(!safe)break;ranks.push(j);j=next(j,m,k)}if(safe){chosen={i,ranks};break}}
       ok(chosen!==null,"greedy center");let {i,ranks}=chosen;ok(ranks[L]===i&&ranks[L-1]===prev(i,m,k)&&d(ranks[L-1],m,k)===2,"center physical eligibility");
       for(let j of ranks)for(let s=j-D;s<=j;s++){ok(!occupied[s],"no overlap");occupied[s]=1;fixed[s]=0;c.constrainedSites++}
       for(let [j,target] of [[ranks[L-1],8*sign],[i,-6*sign]]){let unit=h===1?2:1, taps=poly.filter(([s,v])=>v===Math.sign(target)*unit).slice(0,Math.abs(target)/unit);ok(taps.length===Math.abs(target)/unit,"tap count");for(let [s,v] of taps){ok(j-s>0&&j-s<cap,"eligible tap");fixed[j-s]=1}}
       plans.push({h,sign,i,ranks,poly});c.patchWindows++;
     }
   }
   let free=0;for(let i=1;i<cap;i++)if(fixed[i]===-1)free++;
   ok(free>0,"free positions");
   for(let fill=0;fill<5;fill++){let e=new Uint8Array(m);for(let i=1;i<cap;i++)e[i]=fixed[i]===-1?(fill===0?0:fill===1?1:bit()):fixed[i];for(let {h,sign,i,ranks,poly} of plans){for(let t=-L;t<L;t++){let j=ranks[t+L],q=poly.reduce((v,[s,w])=>v+w*(1+e[j-s]),0),expect=t===-1?8*sign:t===0?-6*sign:0;ok(q===expect,"independent forcing reconstruction");c.localForcingChecks++;let x=t===0?2*sign:0,xn=t+1===0?2*sign:0;ok(2**d(j,m,k)*xn===3*x+q,"local integer patch");c.integralTransitionChecks++}}
     c.freeFillReplays++
   }
   c.clockControls++;c.examples.push({m,k,H,L,D,cap,free,windows:plans.map(x=>({h:x.h,sign:x.sign,center:x.i}))})
 }
 for(const v of [19*18<7*32768,27*36<19*32768,64n*64n<(1n<<16n),67n*67n<(1n<<16n),68n*68n<=2n*64n*64n, 270383n**200n>(1n<<287n)*100000n**200n,3n*270383n*10000n*1000000000n<8114940414n*100000n*9999n]){ok(v,"scalar guard");c.exactScalarGuards++}
 return c;
})(),null,2));
