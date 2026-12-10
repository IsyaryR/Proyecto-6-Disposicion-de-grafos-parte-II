"""
Fruchterman.py
Disposicion (layout) de un grafo con el algoritmo de equilibrio de fuerzas de
Fruchterman y Reingold (1991), en dos versiones:

  1) FruchtermanReingold : repulsion calculada entre TODOS los pares  -> O(n^2) por iteracion
  2) FruchtermanBarnesHut: repulsion aproximada con un quadtree de
                           Barnes y Hut (1986)                         -> O(n log n) por iteracion

Modelo de Fruchterman-Reingold (Kobourov 2012, Algoritmo 2):
  - Area del marco W x L y distancia ideal entre nodos  k = C * sqrt(area / n)
  - Fuerza de atraccion (solo entre adyacentes):   f_a(d) = d^2 / k
  - Fuerza de repulsion (entre todos los pares):   f_r(d) = k^2 / d
  - Cada nodo se mueve en la direccion de su fuerza total, pero a lo mas una
    distancia t ("temperatura"); los nodos no pueden salir del marco.
  - La temperatura baja en cada iteracion (enfriamiento) hasta casi 0, de modo
    que al principio hay movimientos grandes y al final solo ajustes finos.
  - Agregados opcionales:
      marco=True   -> FR original: los nodos no salen del marco W x L. Con grafos
                      dispersos la repulsion acumulada los amontona en los bordes,
                      por eso por defecto el plano es libre y se reescala al dibujar.
      gravedad > 0 -> fuerza gravedad * distancia hacia el centroide, para que los
                      nodos aislados y las componentes pequenas no se alejen sin fin.

Optimizacion de Barnes-Hut (articulo "Barnes-Hut galaxy simulator" y
Zhonghua & Lingda, "Accelerated Layout for Large-scale Network Based on Quadtree"):
  - BuildTree:   se inserta cada nodo en un quadtree; cada hoja tiene 0 o 1 nodo.
  - ComputeMassDistribution: cada celda guarda su masa (cuantos nodos tiene) y su
    centro de masa (promedio de las posiciones de sus nodos).
  - CalculateForce: para cada nodo se recorre el arbol desde la raiz. Para cada
    celda se calcula  theta = s / d  (s = lado de la celda, d = distancia del nodo
    al centro de masa de la celda). Si theta < THETA la celda esta "lejos" y todos
    sus nodos se tratan como un solo cuerpo de masa M en el centro de masa:
        f_r = M * k^2 / d
    Si no, se baja a sus 4 hijos. Con THETA = 0 se obtiene el calculo exacto.
  - La atraccion por aristas no cambia: O(m).

No modifica GrafoLib: las posiciones se guardan en un diccionario id -> [x, y].
"""
import math
import random

ANCHO_MARCO, ALTO_MARCO = 1000.0, 800.0   # W y L del articulo
C_K = 1.0            # constante C de k = C * sqrt(area / n)
M_ITERACIONES = 300  # iteraciones por defecto
THETA = 0.8          # umbral de Barnes-Hut (el articulo sugiere theta < 1)
GRAVEDAD = 0.3       # atraccion debil al centroide (0 = FR original)


def posicionesIniciales(grafo, ancho=ANCHO_MARCO, alto=ALTO_MARCO, semilla=None):
    """Coloca los nodos al azar dentro del marco W x L."""
    rnd = random.Random(semilla)
    return {i: [rnd.uniform(0, ancho), rnd.uniform(0, alto)] for i in grafo.nodos}


class FruchtermanReingold:
    """Version original O(n^2). Permite avanzar iteracion por iteracion (para animar)."""

    nombre = "Fruchterman-Reingold O(n^2)"

    def __init__(self, grafo, ancho=ANCHO_MARCO, alto=ALTO_MARCO, C=C_K,
                 M=M_ITERACIONES, semilla=None, pos=None, gravedad=GRAVEDAD, marco=False):
        self.g = grafo
        self.W, self.L = ancho, alto
        n = max(1, grafo.numeroNodos())
        self.k = C * math.sqrt(self.W * self.L / n)      # distancia ideal
        self.M = M
        self.t0 = self.W / 10.0                          # temperatura inicial
        self.t = self.t0
        self.iteracion = 0
        self.gravedad = gravedad
        self.marco = marco
        self.pos = pos if pos is not None else posicionesIniciales(grafo, ancho, alto, semilla)
        self.ids = list(self.pos.keys())
        # Aristas como pares de ids sin duplicados (u-v == v-u) y adyacencia simetrica.
        self.pares, vistos = [], set()
        self.ady = {i: set() for i in grafo.nodos}
        for a in grafo.aristas:
            u, v = a.u.id, a.v.id
            if u == v:
                continue
            par = (u, v) if u < v else (v, u)
            if par not in vistos:
                vistos.add(par)
                self.pares.append(par)
            self.ady[u].add(v)
            self.ady[v].add(u)

    # ---------- repulsion: se redefine en la version Barnes-Hut ----------
    def repulsion(self, disp):
        """Repulsion k^2/d entre todos los pares (u, v), u < v: n(n-1)/2 calculos."""
        pos, ids, k2 = self.pos, self.ids, self.k * self.k
        n = len(ids)
        for a in range(n):
            u = ids[a]
            xu, yu = pos[u]
            du = disp[u]
            for b in range(a + 1, n):
                v = ids[b]
                dx = xu - pos[v][0]
                dy = yu - pos[v][1]
                d2 = dx * dx + dy * dy
                if d2 < 1e-9:                      # nodos encimados: empuje al azar
                    dx, dy = random.uniform(-.1, .1), random.uniform(-.1, .1)
                    d2 = dx * dx + dy * dy
                # f = k^2/d en direccion (dx,dy)/d  ->  (dx,dy) * k^2/d^2
                f = k2 / d2
                du[0] += dx * f; du[1] += dy * f   # 3a ley de Newton: misma fuerza,
                disp[v][0] -= dx * f; disp[v][1] -= dy * f   # sentido contrario

    def atraccion(self, disp):
        """Atraccion d^2/k en cada arista: O(m)."""
        pos, k = self.pos, self.k
        for u, v in self.pares:
            dx = pos[u][0] - pos[v][0]
            dy = pos[u][1] - pos[v][1]
            d = math.hypot(dx, dy)
            if d < 1e-9:
                continue
            # f = d^2/k en direccion (dx,dy)/d  ->  (dx,dy) * d/k
            f = d / k
            disp[u][0] -= dx * f; disp[u][1] -= dy * f
            disp[v][0] += dx * f; disp[v][1] += dy * f

    # ---------- una iteracion ----------
    def paso(self):
        pos = self.pos
        disp = {i: [0.0, 0.0] for i in pos}
        self.repulsion(disp)
        self.atraccion(disp)

        # Gravedad hacia el centroide (0 = FR original).
        if self.gravedad > 0 and pos:
            cx = sum(p[0] for p in pos.values()) / len(pos)
            cy = sum(p[1] for p in pos.values()) / len(pos)
            for i, p in pos.items():
                disp[i][0] += self.gravedad * (cx - p[0])
                disp[i][1] += self.gravedad * (cy - p[1])

        # Mover cada nodo a lo mas t y mantenerlo dentro del marco.
        movimiento = 0.0
        t = self.t
        for i, (dx, dy) in disp.items():
            d = math.hypot(dx, dy)
            if d < 1e-9:
                continue
            paso = min(d, t)
            mx, my = dx / d * paso, dy / d * paso
            pos[i][0] += mx
            pos[i][1] += my
            if self.marco:                         # FR original: no salir del marco
                pos[i][0] = min(self.W, max(0.0, pos[i][0]))
                pos[i][1] = min(self.L, max(0.0, pos[i][1]))
            movimiento += paso

        # Enfriamiento lineal: t baja de t0 a casi 0 en M iteraciones.
        self.iteracion += 1
        self.t = self.t0 * max(0.005, 1.0 - self.iteracion / max(1, self.M))
        return movimiento / max(1, len(pos))      # movimiento promedio


# =========================================================
#  Quadtree de Barnes-Hut
# =========================================================
class NodoQuad:
    """Celda cuadrada del quadtree: centro (cx, cy) y medio lado `mitad`."""
    __slots__ = ("cx", "cy", "mitad", "hijos", "cuerpo", "masa", "comx", "comy")

    def __init__(self, cx, cy, mitad):
        self.cx, self.cy, self.mitad = cx, cy, mitad
        self.hijos = None     # None = hoja; si no, lista de 4 cuadrantes NW, NE, SW, SE
        self.cuerpo = None    # en una hoja: lista de (id, x, y); normalmente 0 o 1 elemento
        self.masa = 0
        self.comx = self.comy = 0.0   # centro de masa

    def _cuadrante(self, x, y):
        """Indice del cuadrante hijo que contiene (x, y)."""
        return (1 if x >= self.cx else 0) + (2 if y >= self.cy else 0)

    def _subdividir(self):
        h = self.mitad / 2
        self.hijos = [NodoQuad(self.cx - h, self.cy - h, h), NodoQuad(self.cx + h, self.cy - h, h),
                      NodoQuad(self.cx - h, self.cy + h, h), NodoQuad(self.cx + h, self.cy + h, h)]

    def insertar(self, i, x, y):
        """InsertToNode del pseudocodigo (version iterativa)."""
        nodo = self
        while True:
            if nodo.hijos is not None:                 # nodo interno: bajar al cuadrante
                nodo = nodo.hijos[nodo._cuadrante(x, y)]
                continue
            if nodo.cuerpo is None:                    # hoja vacia: guardar aqui
                nodo.cuerpo = [(i, x, y)]
                return
            if nodo.mitad < 1e-6:                      # puntos (casi) iguales: misma hoja
                nodo.cuerpo.append((i, x, y))
                return
            # hoja ocupada: subdividir y reinsertar el cuerpo que ya estaba
            viejos, nodo.cuerpo = nodo.cuerpo, None
            nodo._subdividir()
            for (j, xj, yj) in viejos:
                nodo.hijos[nodo._cuadrante(xj, yj)].insertar(j, xj, yj)
            nodo = nodo.hijos[nodo._cuadrante(x, y)]

    def calcularMasa(self):
        """ComputeMassDistribution: masa y centro de masa de cada celda (recursivo)."""
        if self.hijos is None:
            if self.cuerpo:
                self.masa = len(self.cuerpo)
                self.comx = sum(c[1] for c in self.cuerpo) / self.masa
                self.comy = sum(c[2] for c in self.cuerpo) / self.masa
            return
        m = sx = sy = 0.0
        for h in self.hijos:
            h.calcularMasa()
            if h.masa:
                m += h.masa
                sx += h.masa * h.comx
                sy += h.masa * h.comy
        self.masa = m
        if m:
            self.comx, self.comy = sx / m, sy / m


def construirQuadtree(pos):
    """BuildTree: raiz cuadrada que cubre todos los nodos, luego insertar uno por uno."""
    xs = [p[0] for p in pos.values()]; ys = [p[1] for p in pos.values()]
    minx, maxx, miny, maxy = min(xs), max(xs), min(ys), max(ys)
    mitad = max(maxx - minx, maxy - miny) / 2 + 1e-3
    raiz = NodoQuad((minx + maxx) / 2, (miny + maxy) / 2, mitad)
    for i, (x, y) in pos.items():
        raiz.insertar(i, x, y)
    raiz.calcularMasa()
    return raiz


class FruchtermanBarnesHut(FruchtermanReingold):
    """Fruchterman-Reingold con la repulsion aproximada por Barnes-Hut: O(n log n)."""

    nombre = "Fruchterman-Reingold + Barnes-Hut O(n log n)"

    def __init__(self, grafo, theta=THETA, **kw):
        super().__init__(grafo, **kw)
        self.theta = theta
        self.raiz = None
        self.calculos = 0     # interacciones nodo-celda de la ultima iteracion (para comparar)

    def repulsion(self, disp):
        pos, k2, theta = self.pos, self.k * self.k, self.theta
        self.raiz = raiz = construirQuadtree(pos)       # O(n log n)
        calculos = 0
        for i, (x, y) in pos.items():                   # n recorridos de O(log n) cada uno
            fx = fy = 0.0
            pila = [raiz]
            while pila:                                 # CalculateForce (sin recursion)
                c = pila.pop()
                if not c.masa:
                    continue
                dx = x - c.comx
                dy = y - c.comy
                d2 = dx * dx + dy * dy
                if c.hijos is None:
                    # Hoja: repulsion exacta con cada cuerpo distinto de i
                    for (j, xj, yj) in c.cuerpo:
                        if j == i:
                            continue
                        ex, ey = x - xj, y - yj
                        e2 = ex * ex + ey * ey
                        if e2 < 1e-9:
                            ex, ey = random.uniform(-.1, .1), random.uniform(-.1, .1)
                            e2 = ex * ex + ey * ey
                        f = k2 / e2
                        fx += ex * f; fy += ey * f
                        calculos += 1
                    continue
                # theta = s / d  <  THETA   <=>   s^2 < THETA^2 * d^2   (evita la raiz)
                s = 2 * c.mitad
                if s * s < theta * theta * d2:
                    f = c.masa * k2 / d2                # celda lejana = un cuerpo de masa M
                    fx += dx * f; fy += dy * f
                    calculos += 1
                else:
                    pila.extend(c.hijos)                # celda cercana: abrir sus hijos
            disp[i][0] += fx
            disp[i][1] += fy
        self.calculos = calculos


ALGORITMOS = {"fr": FruchtermanReingold, "bh": FruchtermanBarnesHut}


def disposicion(grafo, algoritmo="bh", M=M_ITERACIONES, **kw):
    """Calcula la disposicion completa y devuelve {id: (x, y)}."""
    alg = ALGORITMOS[algoritmo](grafo, M=M, **kw)
    for _ in range(M):
        alg.paso()
    return {i: tuple(p) for i, p in alg.pos.items()}
