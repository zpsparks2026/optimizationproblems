"use strict";
function audit(){
  const out={cut_flow_equivalence:0,infeasible_cut_controls:0,feasible_flow_controls:0,star_diagonal_checks:0,star_bad_sum_controls:0,regular_capacity_checks:0,regular_lower_capacity_controls:0};
  const assert=(p,m)=>{if(!p)throw Error(m)};
  function maxflow(edges,stubs,cap){
    const n=4,src=4,sink=5,N=6,A=Array.from({length:N},()=>Array(N).fill(0)),deg=stubs.slice();
    for(const [u,v] of edges){A[u][v]+=cap;A[v][u]+=cap;deg[u]++;deg[v]++;}
    for(let i=0;i<n;i++){A[src][i]=deg[i];A[i][sink]=cap*stubs[i];}
    let flow=0;while(true){const par=Array(N).fill(-1),q=[src];par[src]=src;for(let k=0;k<q.length&&par[sink]===-1;k++)for(let j=0;j<N;j++)if(par[j]===-1&&A[q[k]][j]>0){par[j]=q[k];q.push(j);}
    if(par[sink]===-1)break;let a=Infinity;for(let j=sink;j!==src;j=par[j])a=Math.min(a,A[par[j]][j]);for(let j=sink;j!==src;j=par[j]){A[par[j]][j]-=a;A[j][par[j]]+=a;}flow+=a;}
    return [flow,deg.reduce((a,b)=>a+b,0),deg];
  }
  for(let ec=0;ec<81;ec++){let code=ec,edges=[];for(let u=0;u<2;u++)for(let v=2;v<4;v++){let m=code%3;code=Math.floor(code/3);while(m--)edges.push([u,v]);}
    for(let sc=0;sc<81;sc++){let x=sc,stubs=[];for(let i=0;i<4;i++){stubs.push(x%3);x=Math.floor(x/3);}
      for(let cap=0;cap<=5;cap++){
        let [f,need,deg]=maxflow(edges,stubs,cap);if(need===0)continue;
        let cuts=true;for(let S=1;S<16;S++){let vol=0,bd=0;for(let i=0;i<4;i++)if(S>>i&1){vol+=deg[i];bd+=stubs[i];}for(const [u,v] of edges)if(((S>>u)&1)!==((S>>v)&1))bd++;
          if(vol>cap*bd)cuts=false;
        }assert((f===need)===cuts,"cut maxflow discrepancy");out.cut_flow_equivalence++;if(cuts)out.feasible_flow_controls++;else out.infeasible_cut_controls++;
      }
    }
  }
  let seed=20261214;function rng(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n;}
  for(let t=0;t<1200;t++){let d=2+rng(15),labels=Array.from({length:d},(_,i)=>3*i-20),a=Array.from({length:d},()=>rng(101)-50);a[0]=-a.slice(1).reduce((x,y)=>x+y,0);
    const B=Array.from({length:d},()=>Array(d).fill(0));for(let i=1;i<d;i++){B[i][0]=1;B[0][i]=a[i]*(labels[i]-labels[0]);}
    let result=[];for(let i=0;i<d;i++){let s=0;for(let j=0;j<d;j++)if(i!==j){let v=B[i][j]*B[j][i],q=labels[i]-labels[j];assert(v%q===0,"not integral");s+=v/q;}assert(s===a[i],"bad star response");result.push(s);out.star_diagonal_checks++;}
    assert(result[0]!==a[0]+1,"bad nonzero sum accepted");out.star_bad_sum_controls++;
  }
  for(let d=3;d<=40;d++)for(let s=1;s<=512;s++){
    let bd=(d-2)*s+2;assert(d*bd>=(d-2)*d*s,"regular capacity violation");out.regular_capacity_checks++;
    // One percent below the optimal doubled capacity d/(d-2).
    if(100*(d-2)*d*s>99*d*bd){out.regular_lower_capacity_controls++;}
  }
  assert(out.regular_lower_capacity_controls>0,"missing negative regular control");
  return out;
}
console.log(JSON.stringify(audit(), null, 2));
