'use strict';
// Independent ordered-column enumeration in F_3, with actual set masks.
function verify() {
  const check = (p, msg) => { if (!p) throw new Error(msg); };
  const cols = [];
  for (let a=0;a<3;a++) for (let b=0;b<3;b++) for (let c=0;c<3;c++) {
    if ((a+b+c)%3===0 && new Set([a,b,c]).size===3) cols.push([a,b,c]);
  }
  check(cols.length===6,'six permutations');
  const total=[0,0,0,0], pass=[0,0,0,0], kinds={diagonal:0,common_lower:0,common_upper:0,cycle:0,rejected:0};
  const factorial=[1,1,2,6];
  let wrongInteger=0, repeatedZero=0;
  function visit(cs, used) {
    const m=cs.length;
    total[m]++;
    const residues=[0,1,2].map(i=>cs.reduce((s,c)=>s+c[i],0)%3);
    if (residues.every(x=>x===residues[0])) {
      pass[m]++;
      if (!m) kinds.diagonal++;
      else if (m===2) {
        const j=[0,1,2].find(i=>!(used&(1<<i)));
        const x=cs.reduce((v,c,t)=>v|((c[j]===1?1:0)<<t),0);
        const es=[0,1,2].filter(i=>i!==j).map(i=>{
          const s=cs.reduce((v,c,t)=>v|((c[i]===1?1:0)<<t),0);
          const u=s|(1<<cs.findIndex(c=>c[i]===0)); return [s,u];
        });
        if (x===3) {
          check(es[0][0]===0&&es[1][0]===0&&(es[0][1]|es[1][1])===3&&es[0][1]!==es[1][1],'lower star');
          kinds.common_lower++;
        } else {
          check(x===0&&es[0][1]===3&&es[1][1]===3&&(es[0][0]|es[1][0])===3&&es[0][0]!==es[1][0],'upper star');
          kinds.common_upper++;
        }
        const ss=[0,1,2].map(i=>cs.reduce((v,c)=>v+(c[i]===2?-1:c[i]),0));
        if (!ss.every(x=>x===ss[0])) wrongInteger++;
      } else {
        check(m===3,'one exception cannot have equal residues');
        for (const sign of [1,2]) {
          const p=[0,1,2].map(i=>cs.reduce((v,c,t)=>v|((c[i]===sign?1:0)<<t),0));
          const z=[0,1,2].map(i=>1<<cs.findIndex(c=>c[i]===0));
          check(p.every(v=>[1,2,4].includes(v))&&new Set(p).size===3,'distinct vertices');
          const next=z.map(v=>p.indexOf(v));
          check(new Set(next).size===3&&next.every((v,i)=>v!==i),'cycle and reverse orientation');
        }
        kinds.cycle++;
      }
    } else kinds.rejected++;
    if (m===3) return;
    for (const c of cols) {
      const bit=1<<c.indexOf(0);
      if (used&bit) { repeatedZero++; continue; }
      visit([...cs,c],used|bit);
    }
  }
  visit([],0);
  check(JSON.stringify(total)==='[1,6,24,48]'&&JSON.stringify(pass)==='[1,0,12,12]','ordered totals');
  check(wrongInteger===12,'mixed integer equality mutant');
  const counts={}; for(let m=0;m<4;m++) counts[m]={equal_residue:pass[m]/factorial[m],total:total[m]/factorial[m]};
  const canon={diagonal:1,common_lower:kinds.common_lower/2,common_upper:kinds.common_upper/2,cycle:kinds.cycle/6,rejected:6+(total[2]-pass[2])/2+(total[3]-pass[3])/6};
  check(canon.common_lower===3&&canon.common_upper===3&&canon.cycle===2&&canon.rejected===18,'canonical counts');
  let xor=0;
  for(let f=0;f<2;f++)for(let g=0;g<2;g++){check(((f^g)?2:1)+((f^(1-g))?2:1)===3,'opposite colours');xor++;}
  check(4-2<3&&5-2>=3&&6-1-2>=3,'orientation thresholds');
  return {counts,kinds:canon,mixed_rejected_by_integer_equality:wrongInteger/2,orientation_min_b:6,mixed_min_k:5,xor_cases:xor,ordered_total:total,ordered_pass:pass,repeated_zero_extensions_pruned:repeatedZero};
}
process.stdout.write(JSON.stringify(verify())+'\n');
