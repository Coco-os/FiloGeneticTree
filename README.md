# Práctica A: reconstrucción filogenética (COX1)

Reconstrucción del árbol filogenético de cinco primates a partir del gen mitocondrial COX1, con dos métodos basados en distancias: UPGMA (código proporcionado) y Neighbor-Joining (implementación propia). Práctica de la asignatura de Bioinformática.

Especies y registros GenBank: *Homo sapiens* (NC_012920.1), *Pan troglodytes* (NC_001643.1), *Gorilla gorilla* (NC_001645.1), *Pongo pygmaeus* (NC_001646.1) e *Hylobates lar* (NC_002082.1).

## Código propio y código proporcionado

| Archivo | Autoría | Qué hace |
| --- | --- | --- |
| `nj.py` | Propio | Lee y valida la matriz de distancias, reconstruye el árbol con Neighbor-Joining, registra las iteraciones, dibuja el árbol y lo compara con Biopython y con UPGMA |
| `procesar_datos.py` | Proporcionado, sin modificar | Extrae y valida COX1, alinea, calcula distancias p y construye el árbol UPGMA |
| `generar_animacion.py` | Proporcionado, sin modificar | Genera la animación de UPGMA y la figura del árbol final |

El algoritmo NJ de `nj.py` (función `neighbor_joining`) no usa ninguna función de biblioteca que implemente NJ. `DistanceTreeConstructor.nj` de Biopython se llama únicamente para contrastar el resultado.

## Dependencias

Python 3 y:

```
pip install biopython numpy pandas matplotlib pillow
```

- NumPy y pandas: lectura y manipulación de matrices.
- Biopython: lectura de GenBank y Newick, alineamiento, dibujo de árboles y árbol NJ de referencia.
- Matplotlib y Pillow: figuras y GIF.

## Reproducción

Desde la carpeta del proyecto, en este orden:

```
python3 procesar_datos.py
python3 generar_animacion.py
python3 nj.py --test
python3 nj.py distancias.csv --upgma arbol-upgma.nwk
```

1. `procesar_datos.py` lee `genbank/` y genera `distancias.csv`, `arbol-upgma.nwk` y `resultados.json`, entre otros.
2. `generar_animacion.py` genera `imagenes/construccion-upgma.gif` e `imagenes/arbol-upgma.png`.
3. `nj.py --test` aplica NJ a una matriz aditiva de cinco taxones con resultado conocido.
4. `nj.py distancias.csv --upgma arbol-upgma.nwk` aplica NJ a COX1 y lo compara con Biopython y con UPGMA.

## Archivos

| Archivo | Generado por | Contenido |
| --- | --- | --- |
| `genbank/` | Entrada | Los cinco registros GenBank |
| `validacion-cox1.csv` | `procesar_datos.py` | Comprobaciones de cada CDS de COX1 |
| `secuencias-cox1.fasta`, `alineamiento-cox1.fasta` | `procesar_datos.py` | Secuencias extraídas y alineamiento (1560 columnas) |
| `distancias.csv`, `diferencias.csv` | `procesar_datos.py` | Matriz de distancias p y recuento de diferencias por par |
| `iteraciones-upgma.csv`, `arbol-upgma.nwk`, `resultados.json` | `procesar_datos.py` | Pasos y árbol de UPGMA |
| `imagenes/` | `generar_animacion.py` | Animación y figura de UPGMA |
| `arbol-nj.nwk`, `arbol-nj.png`, `arbol-nj-log.txt` | `nj.py` | Árbol NJ de COX1, su figura y el registro de iteraciones (D, Q, par elegido, ramas y distancias actualizadas) |
| `prueba-nj.nwk`, `prueba-nj.png`, `prueba-nj-log.txt` | `nj.py --test` | Lo mismo para la matriz de prueba |

## Resultados

Árbol NJ (no enraizado):

```
(Homo_sapiens:0.044990,Pan_troglodytes:0.041910,(Gorilla_gorilla:0.052286,(Pongo_pygmaeus:0.074903,Hylobates_lar:0.078145):0.019050):0.008998);
```

- Matriz de prueba: el árbol reproduce las distancias con error 0.
- Frente a Biopython: misma topología y diferencia máxima de 5,3e-07 en distancias patrísticas.
- Frente a UPGMA: misma topología no enraizada y diferencia máxima de 0,0026 en distancias patrísticas.

La figura `arbol-nj.png` se dibuja desde un nodo arbitrario: el árbol NJ no tiene raíz.

La discusión completa está en el informe de la práctica.
