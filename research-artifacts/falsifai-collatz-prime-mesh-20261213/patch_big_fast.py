from pathlib import Path
p=Path
s=p('finite_mesh.cpp').read_text().replace('cap<=110000000','cap<=1650000000').replace('void sieve(u cap){','void sieve(u cap){primes.reserve(90000000);lows.reserve(90000001);highs.reserve(90000001);')
a=s.index('  // Approximate monotonicity');b=s.index('  if(!best.n',a)
s=s[:a]+'''  // Rational proposal only, verified by the exact endpoint inequalities below.
  u proposal=std::min<u>((cap-3)/28,w(f)*1000/56576);
  Row r=row(proposal,cap);tests++;if(w(r.G)*1000000000ULL<=w(nu)*f)best=r;
  if(!best.n||best.E<=f+1){
   while(lo<=hi){u n=lo+(hi-lo)/2;Row r=row(n,cap);tests++;if(w(r.G)*1000000000ULL<=w(nu)*f){if(r.E>best.E)best=r;lo=n+1;}else hi=n-1;}
   u center=best.n?best.n:hi;for(u n=std::max<u>(1,center-8);n<=center+8&&28*n+3<=cap;n++){Row r=row(n,cap);tests++;if(w(r.G)*1000000000ULL<=w(nu)*f&&r.E>best.E)best=r;}
  }
'''+s[b:]
p('finite_mesh_big_fast.cpp').write_text(s)
s=p('replay_mesh.cpp').read_text()
s=s.replace('Q=1ULL<<36','Q=1ULL<<32').replace('110000000','1650000000').replace('6303309','81809269').replace('1461','4581').replace('prev=50000000','prev=800102993').replace('rows==5405','rows==6289').replace('prev==200037104','prev==3200089197').replace('margin==2800000','margin==159460677160000ULL')
s=s.replace('std::vector<unsigned char> c(cap+1);for(I p=2;p*p<=cap;p++)if(!c[p])for(I j=p*p;j<=cap;j+=p)c[j]=1;','pr.reserve(90000000);pl.reserve(90000001);ph.reserve(90000001);std::vector<unsigned char> c(cap/2+1);for(I p=3;p*p<=cap;p+=2)if(!c[p/2])for(I j=p*p;j<=cap;j+=2*p)c[j/2]=1;').replace('if(!c[p]){auto [l,h]=lg(p);','if(p==2||(p%2&&!c[p/2])){auto [l,h]=lg(p);')
p('replay_mesh_big_fast.cpp').write_text(s)
s=p('check_math.py').read_text().replace('front=50_000_000','front=800102993').replace('len(rows)==5405','len(rows)==6289').replace('front==200037104','front==3200089197').replace('mn==2800000','mn==159460677160000').replace('front*4**4','front*4**2').replace('conditional cap four','conditional cap two')
p('check_math_big_fast.py').write_text(s)
