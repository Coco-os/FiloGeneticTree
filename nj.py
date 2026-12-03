#!/usr/bin/env python3
"""
Neighbor-Joining (Saitou & Nei, 1987) - implementacion propia.

Uso:
    python nj.py --test                      # matriz de prueba con resultado conocido
    python nj.py distancias.csv              # datos COX1
    python nj.py distancias.csv --upgma arbol-upgma.nwk   # ademas compara con UPGMA

Bibliotecas: numpy y pandas (matrices y lectura), Biopython y matplotlib
(SOLO para dibujar el arbol y para la comparacion con la referencia).
El algoritmo NJ de la funcion neighbor_joining() es propio.
"""
import argparse
import itertools
from io import StringIO

import numpy as np
import pandas as pd

TOL = 1e-9


# ---------------------------------------------------------------- lectura
def leer_matriz(ruta):
    """Lee un CSV con la matriz de distancias (con o sin cabecera/indice)."""
    bruto = pd.read_csv(ruta, header=None, sep=None, engine="python")
    try:
        con_etiquetas = bool(np.isnan(float(bruto.iloc[0, 0])))  # esquina vacia
    except (TypeError, ValueError):
        con_etiquetas = True
    if con_etiquetas:
        df = pd.read_csv(ruta, index_col=0, sep=None, engine="python")
        # guion bajo en vez de espacio, igual que el Newick de procesar_datos.py
        nombres = [str(x).strip().replace(" ", "_") for x in df.index]
    else:
        df = bruto
        nombres = [f"T{i + 1}" for i in range(len(df))]
    return nombres, df.to_numpy(dtype=float)


def validar_matriz(D, tol=TOL):
    if D.ndim != 2 or D.shape[0] != D.shape[1]:
        raise ValueError(f"La matriz no es cuadrada: {D.shape}")
    if D.shape[0] < 3:
        raise ValueError("NJ necesita al menos 3 taxones")
    if np.isnan(D).any():
        raise ValueError("La matriz contiene valores vacios (NaN)")
    if not np.allclose(D, D.T, atol=tol):
        raise ValueError("La matriz no es simetrica")
    if not np.allclose(np.diag(D), 0.0, atol=tol):
        raise ValueError("La diagonal no es nula")
    if (D < -tol).any():
        raise ValueError("Hay distancias negativas")


# ---------------------------------------------------------------- NJ
def neighbor_joining(nombres, D, log=print):
    """Devuelve el arbol NJ (no enraizado) como cadena Newick."""
    D = D.astype(float).copy()
    # cada nodo activo guarda su subarbol ya escrito en Newick
    nodos = list(nombres)
    etiquetas = list(nombres)  # nombres cortos para el registro (U1, U2...)
    k = 0  # contador de nodos internos

    def mostrar(M, titulo):
        log(f"{titulo}\n{pd.DataFrame(M, index=etiquetas, columns=etiquetas).round(6).to_string()}")

    while len(nodos) > 3:
        n = len(nodos)
        k += 1
        log(f"\n===== Iteracion {k} (n = {n}) =====")
        mostrar(D, "Matriz D:")

        # 1) matriz Q:  Q(i,j) = (n-2) d(i,j) - r_i - r_j
        r = D.sum(axis=1)
        Q = (n - 2) * D - r[:, None] - r[None, :]
        np.fill_diagonal(Q, 0.0)
        mostrar(Q, "Matriz Q:")

        # 2) par con Q minimo
        i, j = min(itertools.combinations(range(n), 2), key=lambda p: Q[p])
        log(f"Par elegido: {etiquetas[i]} y {etiquetas[j]} -> nuevo nodo U{k}, Q = {Q[i, j]:.6f}")

        # 3) longitudes de las dos ramas nuevas
        li = 0.5 * D[i, j] + (r[i] - r[j]) / (2 * (n - 2))
        lj = D[i, j] - li
        log(f"Ramas: {etiquetas[i]}-U{k} = {li:.6f}, {etiquetas[j]}-U{k} = {lj:.6f}")

        # 4) distancias del nuevo nodo u al resto
        du = 0.5 * (D[i] + D[j] - D[i, j])
        nuevo = f"({nodos[i]}:{li:.6f},{nodos[j]}:{lj:.6f})"

        # 5) actualizar: quitar i, j y anadir u al final
        resto = [x for x in range(n) if x not in (i, j)]
        D2 = np.zeros((n - 1, n - 1))
        D2[:-1, :-1] = D[np.ix_(resto, resto)]
        D2[-1, :-1] = D2[:-1, -1] = du[resto]
        etiquetas = [etiquetas[x] for x in resto] + [f"U{k}"]
        nodos = [nodos[x] for x in resto] + [nuevo]
        D = D2
        log(f"Distancias de U{k} al resto: "
            f"{dict(zip(etiquetas[:-1], np.round(du[resto], 6).tolist()))}")

    # union final: los 3 nodos restantes se unen en un nodo central
    a = 0.5 * (D[0, 1] + D[0, 2] - D[1, 2])
    b = 0.5 * (D[0, 1] + D[1, 2] - D[0, 2])
    c = 0.5 * (D[0, 2] + D[1, 2] - D[0, 1])
    log("\n===== Union final (3 nodos) =====")
    mostrar(D, "Matriz D:")
    log(f"Ramas al nodo central: {etiquetas[0]} = {a:.6f}, {etiquetas[1]} = {b:.6f}, {etiquetas[2]} = {c:.6f}")
    return f"({nodos[0]}:{a:.6f},{nodos[1]}:{b:.6f},{nodos[2]}:{c:.6f});"


# ---------------------------------------------------------------- comparacion
def particiones(arbol):
    """Biparticiones no triviales del arbol, independientes de la raiz."""
    hojas = sorted(t.name for t in arbol.get_terminals())
    ref, total = hojas[0], set(hojas)
    res = set()
    for clado in arbol.get_nonterminals():
        lado = {t.name for t in clado.get_terminals()}
        if ref in lado:
            lado = total - lado
        if 1 < len(lado) < len(total) - 1:
            res.add(frozenset(lado))
    return res


def patristicas(arbol, nombres):
    return np.array([[arbol.distance(a, b) if a != b else 0.0 for b in nombres] for a in nombres])


def comparar_con_biopython(nombres, D, newick_propio, log=print):
    from Bio import Phylo
    from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

    tri = [[float(D[i, j]) for j in range(i + 1)] for i in range(len(nombres))]
    ref = DistanceTreeConstructor().nj(DistanceMatrix(list(nombres), tri))
    propio = Phylo.read(StringIO(newick_propio), "newick")

    misma_topo = particiones(propio) == particiones(ref)
    dif = np.abs(patristicas(propio, nombres) - patristicas(ref, nombres)).max()
    log("\n===== Comparacion con Biopython (DistanceTreeConstructor.nj) =====")
    log(f"Misma topologia (mismas biparticiones): {misma_topo}")
    log(f"Diferencia maxima en distancias patristicas: {dif:.2e}")
    return misma_topo, dif


def comparar_con_upgma(ruta_upgma, newick_nj, nombres, log=print):
    from Bio import Phylo

    upgma = Phylo.read(ruta_upgma, "newick")
    nj = Phylo.read(StringIO(newick_nj), "newick")
    pu, pn = particiones(upgma), particiones(nj)
    log("\n===== UPGMA frente a NJ =====")
    log(f"Agrupaciones UPGMA: {[sorted(p) for p in pu]}")
    log(f"Agrupaciones NJ:    {[sorted(p) for p in pn]}")
    log(f"Misma topologia no enraizada: {pu == pn}")
    try:
        dif = np.abs(patristicas(upgma, nombres) - patristicas(nj, nombres)).max()
        log(f"Diferencia maxima en distancias patristicas: {dif:.6f}")
        alturas = [upgma.distance(t) for t in upgma.get_terminals()]
        log(f"UPGMA, distancia raiz-hoja (min, max): {min(alturas):.6f}, {max(alturas):.6f}"
            "  -> iguales = ultrametrico")
    except Exception as e:  # nombres distintos entre archivos, etc.
        log(f"No se pudieron comparar longitudes: {e}")


def dibujar(newick, salida):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from Bio import Phylo

    arbol = Phylo.read(StringIO(newick), "newick")
    fig, ax = plt.subplots(figsize=(8, 4))
    Phylo.draw(arbol, axes=ax, do_show=False,
               branch_labels=lambda c: f"{c.branch_length:.4f}" if c.branch_length else None)
    ax.set_title("Neighbor-Joining (arbol no enraizado; la raiz del dibujo es arbitraria)")
    fig.tight_layout()
    fig.savefig(salida, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------- principal
# Matriz aditiva clasica (ejemplo de Wikipedia, "Neighbor joining").
# Resultado esperado: a-u 2, b-u 3, u-v 3, c-v 4, v-w 2, d-w 2, e-w 1
PRUEBA_NOMBRES = ["a", "b", "c", "d", "e"]
PRUEBA_D = np.array([[0, 5, 9, 9, 8],
                     [5, 0, 10, 10, 9],
                     [9, 10, 0, 8, 7],
                     [9, 10, 8, 0, 3],
                     [8, 9, 7, 3, 0]], dtype=float)


def main():
    ap = argparse.ArgumentParser(description="Neighbor-Joining propio")
    ap.add_argument("matriz", nargs="?", help="CSV con la matriz de distancias")
    ap.add_argument("--test", action="store_true", help="usar la matriz de prueba")
    ap.add_argument("--upgma", help="Newick de UPGMA para comparar (arbol-upgma.nwk)")
    ap.add_argument("--prefijo", default=None, help="prefijo de los archivos de salida")
    args = ap.parse_args()

    if args.test:
        nombres, D = PRUEBA_NOMBRES, PRUEBA_D
        prefijo = args.prefijo or "prueba-nj"
    elif args.matriz:
        nombres, D = leer_matriz(args.matriz)
        prefijo = args.prefijo or "arbol-nj"
    else:
        ap.error("indica un CSV o usa --test")

    lineas = []

    def log(texto=""):
        print(texto)
        lineas.append(str(texto))

    validar_matriz(D)
    log(f"Taxones: {nombres}")
    newick = neighbor_joining(nombres, D, log)
    log(f"\nNewick NJ: {newick}")

    if args.test:
        from Bio import Phylo
        arbol = Phylo.read(StringIO(newick), "newick")
        error = np.abs(patristicas(arbol, nombres) - D).max()
        log(f"\nPrueba: la matriz es aditiva, el arbol debe reproducirla exactamente.")
        log(f"Error maximo |patristica - D| = {error:.2e} -> {'OK' if error < 1e-5 else 'FALLO'}")

    comparar_con_biopython(nombres, D, newick, log)
    if args.upgma:
        comparar_con_upgma(args.upgma, newick, nombres, log)

    with open(f"{prefijo}.nwk", "w") as f:
        f.write(newick + "\n")
    with open(f"{prefijo}-log.txt", "w") as f:
        f.write("\n".join(lineas) + "\n")
    dibujar(newick, f"{prefijo}.png")
    print(f"\nGuardado: {prefijo}.nwk, {prefijo}-log.txt, {prefijo}.png")


if __name__ == "__main__":
    main()
