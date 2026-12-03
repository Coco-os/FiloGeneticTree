#!/usr/bin/env python3
"""
Regenera arbol-upgma.nwk a partir de distancias.csv, sin necesitar genbank/.

CODIGO PROPORCIONADO (no propio): el bucle es el de UPGMA de procesar_datos.py,
copiado tal cual. Lo unico anadido es la lectura del CSV y la escritura final.
Uso: python upgma_desde_csv.py [distancias.csv] [arbol-upgma.nwk]
"""
import csv, sys
entrada = sys.argv[1] if len(sys.argv) > 1 else 'distancias.csv'
salida = sys.argv[2] if len(sys.argv) > 2 else 'arbol-upgma.nwk'
filas = list(csv.reader(open(entrada)))
names = filas[0][1:]
dist = {frozenset([f[0], n]): float(v) for f in filas[1:] for n, v in zip(names, f[1:]) if f[0] != n}

# ---- a partir de aqui, bucle UPGMA de procesar_datos.py sin modificar ----
clusters={n:{'members':[n],'height':0.,'newick':n.replace(' ','_')} for n in names};dists=dist.copy();steps=[]
while len(clusters)>1:
 key=min(dists,key=lambda k:(dists[k],tuple(sorted(k))));x,y=sorted(key);d=dists[key];h=d/2;cx,cy=clusters[x],clusters[y];new=f'G{len(steps)+1}'
 nd={z:(len(cx['members'])*dists[frozenset([x,z])]+len(cy['members'])*dists[frozenset([y,z])])/(len(cx['members'])+len(cy['members'])) for z in clusters if z not in (x,y)}
 steps.append({'step':len(steps)+1,'a':x,'b':y,'distance':d,'height':h,'new':new,'updated':nd})
 nw=f"({cx['newick']}:{h-cx['height']:.9f},{cy['newick']}:{h-cy['height']:.9f})"
 dists={k:v for k,v in dists.items() if x not in k and y not in k};del clusters[x];del clusters[y]
 clusters[new]={'members':cx['members']+cy['members'],'height':h,'newick':nw}
 for z,v in nd.items():dists[frozenset([new,z])]=v
newick=next(iter(clusters.values()))['newick']+';'
# ---- fin del codigo proporcionado ----

for s in steps:
    print(f"Paso {s['step']}: {s['a']} + {s['b']} -> {s['new']}  d={s['distance']:.9f}  altura={s['height']:.9f}")
open(salida, 'w').write(newick + '\n')
print(newick)
