"""
VisualizarFruchterman.py
Visualiza con pygame la disposicion de Fruchterman-Reingold (Fruchterman.py)
mientras se calcula, en su version O(n^2) o con Barnes-Hut O(n log n).

Uso:
    python VisualizarFruchterman.py                          # malla 100, Barnes-Hut
    python VisualizarFruchterman.py barabasi 500 --alg fr    # O(n^2) directo
    python VisualizarFruchterman.py geografico 500 --alg bh --theta 0.5
    python VisualizarFruchterman.py dorogovtsev 100 --guardar captura.png   # sin ventana
    python VisualizarFruchterman.py erdos 100 --alg fr --marco --gravedad 0  # FR 1991 literal

Modelos: malla, erdos, gilbert, geografico, barabasi, dorogovtsev
Algoritmos: fr (Fruchterman-Reingold O(n^2)), bh (con Barnes-Hut O(n log n))

Teclas:
    ESPACIO  pausa / continua          R  reinicia con posiciones al azar
    1..6     cambia de modelo           +/-  cambia el numero de nodos (100 / 500)
    A        alterna fr / bh            Q  muestra / oculta el quadtree (solo bh)
    S        guarda captura PNG         ESC  salir
"""
import argparse
import math
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from GrafoLib import (Grafo, grafoMalla, grafoErdosRenyi, grafoGilbert, grafoGeografico,
                      grafoBarabasiAlbert, grafoDorogovtsevMendes)
from main import ALGORITMOS, M_ITERACIONES, THETA, GRAVEDAD, ANCHO_MARCO, ALTO_MARCO

MODELOS = ["malla", "erdos", "gilbert", "geografico", "barabasi", "dorogovtsev"]
TAMANOS = [100, 500]
ANCHO, ALTO, MARGEN = 1000-200, 800-200, 40
FONDO, ARISTA, NODO, TEXTO = (35, 30, 36), (0, 255, 213), (246, 214, 25), (235, 235, 235)
AISLADO, QUAD = (200, 60, 50), (225, 205, 150)


def construir(modelo, n):
    """Mismos parametros que Modelostest.py, salvo r del geografico (ver nota)."""
    if modelo == "malla":
        m = math.ceil(math.sqrt(n))
        return grafoMalla(m, math.ceil(n / m))
    if modelo == "erdos":
        return grafoErdosRenyi(n, 2 * n)
    if modelo == "gilbert":
        return grafoGilbert(n, min(0.1, 4 / n))
    if modelo == "geografico":
        # r = 0.3 da miles de aristas con 500 nodos; se usa un r que da grado medio ~6
        return grafoGeografico(n, min(0.3, math.sqrt(6 / (math.pi * n))))
    if modelo == "barabasi":
        return grafoBarabasiAlbert(n, 3)
    if modelo == "dorogovtsev":
        return grafoDorogovtsevMendes(n)
    raise ValueError(f"modelo desconocido: {modelo}")


def componenteMayor(g):
    """Devuelve un Grafo nuevo solo con la componente conexa mas grande (BFS, O(n+m))."""
    ady = {i: set() for i in g.nodos}
    for a in g.aristas:
        ady[a.u.id].add(a.v.id); ady[a.v.id].add(a.u.id)
    vistos, mejor = set(), set()
    for s in g.nodos:
        if s in vistos:
            continue
        comp, pila = {s}, [s]
        vistos.add(s)
        while pila:
            x = pila.pop()
            for y in ady[x]:
                if y not in vistos:
                    vistos.add(y); comp.add(y); pila.append(y)
        if len(comp) > len(mejor):
            mejor = comp
    h = Grafo(dirigido=g.dirigido)
    for i in mejor:
        h.agregarNodo(g.obtenerNodo(i))
    for a in g.aristas:
        if a.u.id in mejor:
            h.agregarArista(a.u, a.v)
    return h


class Escala:
    """Convierte coordenadas del marco W x L a pixeles, ajustando al dibujo actual."""

    def __init__(self, pos):
        xs = [p[0] for p in pos.values()]; ys = [p[1] for p in pos.values()]
        self.minx, self.miny = min(xs), min(ys)
        ancho, alto = max(max(xs) - self.minx, 1e-9), max(max(ys) - self.miny, 1e-9)
        self.esc = min((ANCHO - 2 * MARGEN) / ancho, (ALTO - 2 * MARGEN - 30) / alto)
        self.ox = (ANCHO - ancho * self.esc) / 2
        self.oy = 30 + (ALTO - 30 - alto * self.esc) / 2

    def __call__(self, x, y):
        return (int(self.ox + (x - self.minx) * self.esc), int(self.oy + (y - self.miny) * self.esc))


def dibujarQuadtree(pantalla, raiz, esc):
    """Dibuja los bordes de las celdas del quadtree (solo las que tienen nodos)."""
    import pygame
    pila = [raiz]
    while pila:
        c = pila.pop()
        if not c.masa:
            continue
        x0, y0 = esc(c.cx - c.mitad, c.cy - c.mitad)
        x1, y1 = esc(c.cx + c.mitad, c.cy + c.mitad)
        pygame.draw.rect(pantalla, QUAD, (x0, y0, max(1, x1 - x0), max(1, y1 - y0)), 1)
        if c.hijos:
            pila.extend(c.hijos)


def dibujar(pantalla, fuente, g, alg, modelo, mov, ms, pausado, verQuad):
    import pygame
    pantalla.fill(FONDO)
    esc = Escala(alg.pos)
    if verQuad and getattr(alg, "raiz", None) is not None:
        dibujarQuadtree(pantalla, alg.raiz, esc)
    p = {i: esc(*xy) for i, xy in alg.pos.items()}
    radio = 5 if g.numeroNodos() <= 50 else 3 if g.numeroNodos() <= 200 else 2
    for u, v in alg.pares:
        pygame.draw.aaline(pantalla, ARISTA, p[u], p[v])
    aislados = 0
    for i in p:
        if alg.ady[i]:
            pygame.draw.circle(pantalla, NODO, p[i], radio)
        else:                      # nodo sin aristas: en rojo
            aislados += 1
            pygame.draw.circle(pantalla, AISLADO, p[i], radio + 1)
    extra = f"  theta={alg.theta}  calculos repulsion={alg.calculos}" if hasattr(alg, "theta") else \
            f"  calculos repulsion={len(alg.ids) * (len(alg.ids) - 1) // 2}"
    info = (f"{alg.nombre}  |  {modelo} n={g.numeroNodos()} m={g.numeroAristas()} aislados={aislados}")
    info2 = (f"iteracion {alg.iteracion}/{alg.M}  t={alg.t:.1f}  mov. medio {mov:.2f}  "
             f"{ms:.0f} ms/iter{extra}" + ("  [PAUSA]" if pausado else ""))
    pantalla.blit(fuente.render(info, True, TEXTO), (10, 6))
    pantalla.blit(fuente.render(info2, True, TEXTO), (10, 24))


def main():
    ap = argparse.ArgumentParser(description="Fruchterman-Reingold (1991) / Barnes-Hut (1986) con pygame")
    ap.add_argument("modelo", nargs="?", default="malla", choices=MODELOS)
    ap.add_argument("n", nargs="?", type=int, default=100)
    ap.add_argument("--alg", default="bh", choices=list(ALGORITMOS),
                    help="fr = O(n^2) directo, bh = Barnes-Hut O(n log n)")
    ap.add_argument("--iter", type=int, default=M_ITERACIONES, help="iteraciones M")
    ap.add_argument("--theta", type=float, default=THETA,
                    help="umbral de Barnes-Hut s/d (0 = exacto, mayor = mas rapido)")
    ap.add_argument("--gravedad", type=float, default=GRAVEDAD,
                    help="atraccion debil al centroide (0 = FR original)")
    ap.add_argument("--marco", action="store_true",
                    help="FR original: los nodos no salen del marco W x L")
    ap.add_argument("--componente-mayor", action="store_true",
                    help="dibuja solo la componente conexa mas grande")
    ap.add_argument("--quadtree", action="store_true", help="muestra el quadtree al iniciar")
    ap.add_argument("--semilla", type=int, default=None)
    ap.add_argument("--guardar", metavar="PNG",
                    help="calcula sin ventana y guarda la imagen final")
    a = ap.parse_args()

    if a.guardar:
        os.environ.setdefault("SDL_VIDEODRIVER", "dummy")
    import pygame
    pygame.init()
    fuente = pygame.font.SysFont(None, 20)

    modelo, n, clave = a.modelo, a.n, a.alg

    def crear(modelo, n):
        g = construir(modelo, n)
        return componenteMayor(g) if a.componente_mayor else g

    def iniciar(g, clave, semilla=None):
        kw = dict(M=a.iter, semilla=semilla, gravedad=a.gravedad, marco=a.marco,
                  ancho=ANCHO_MARCO, alto=ALTO_MARCO)
        if clave == "bh":
            kw["theta"] = a.theta
        return ALGORITMOS[clave](g, **kw)

    g = crear(modelo, n)
    alg = iniciar(g, clave, a.semilla)
    mov = ms = 0.0

    if a.guardar:
        pantalla = pygame.Surface((ANCHO, ALTO))
        t0 = time.perf_counter()
        for _ in range(a.iter):
            mov = alg.paso()
        ms = (time.perf_counter() - t0) * 1000 / max(1, a.iter)
        dibujar(pantalla, fuente, g, alg, modelo, mov, ms, False, a.quadtree)
        pygame.image.save(pantalla, a.guardar)
        print(f"Guardado {a.guardar}: {alg.nombre} {modelo} n={g.numeroNodos()} "
              f"m={g.numeroAristas()}  {ms:.1f} ms/iter")
        return

    pantalla = pygame.display.set_mode((ANCHO, ALTO))
    pygame.display.set_caption("Fruchterman-Reingold (1991) / Barnes-Hut (1986)")
    reloj = pygame.time.Clock()
    pausado, verQuad, capturas = False, a.quadtree, 0
    while True:
        for e in pygame.event.get():
            if e.type == pygame.QUIT or (e.type == pygame.KEYDOWN and e.key == pygame.K_ESCAPE):
                pygame.quit(); return
            if e.type == pygame.KEYDOWN:
                nuevo = False
                if e.key == pygame.K_SPACE:
                    pausado = not pausado
                elif e.key == pygame.K_r:
                    nuevo = "reinicio"
                elif e.key == pygame.K_a:
                    clave, nuevo = ("fr" if clave == "bh" else "bh"), "reinicio"
                elif e.key == pygame.K_q:
                    verQuad = not verQuad
                elif pygame.K_1 <= e.key <= pygame.K_6:
                    modelo, nuevo = MODELOS[e.key - pygame.K_1], True
                elif e.unicode and e.unicode in "+=":
                    n, nuevo = TAMANOS[min(TAMANOS.index(n) + 1, len(TAMANOS) - 1)] if n in TAMANOS else TAMANOS[0], True
                elif e.unicode == "-":
                    n, nuevo = TAMANOS[max(TAMANOS.index(n) - 1, 0)] if n in TAMANOS else TAMANOS[0], True
                elif e.key == pygame.K_s:
                    capturas += 1
                    nombre = f"{clave}_{modelo}_{n}_{capturas}.png"
                    pygame.image.save(pantalla, nombre); print("Guardado", nombre)
                if nuevo is True:
                    g = crear(modelo, n)
                if nuevo:
                    alg, mov, ms = iniciar(g, clave), 0.0, 0.0
        if not pausado and alg.iteracion < alg.M:
            t0 = time.perf_counter()
            mov = alg.paso()
            ms = (time.perf_counter() - t0) * 1000
        dibujar(pantalla, fuente, g, alg, modelo, mov, ms, pausado, verQuad)
        pygame.display.flip()
        reloj.tick(60)


if __name__ == "__main__":
    main()
