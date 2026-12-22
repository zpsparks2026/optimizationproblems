import verify as v,sys
for m in v.masks():
 b=v.box(m);es=[(e,v.canon(v.flags(m,*e)))for e in v.EDGES if not m[v.I[e]]and any(a*b for a,b in v.flags(m,*e))]; opts={e:list(v.options(f).values())for e,f in es}; print(len(es),*m); 
 for e in v.EDGES:
  o=opts.get(e,[b[e]]); print(len(o),*(x for z in o for x in z))
