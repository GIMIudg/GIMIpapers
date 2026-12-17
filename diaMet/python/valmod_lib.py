"""Funciones base para validar un modelo COBRA (.mat de MATLAB) con scipy/HiGHS."""
import re
import numpy as np
import scipy.io as sio
import scipy.sparse as sp
from scipy.optimize import linprog


class Modelo:
    """Modelo metabolico cargado desde un .mat de COBRA (variable `model`)."""

    def __init__(self, ruta, var='model'):
        D = sio.loadmat(ruta, squeeze_me=True, struct_as_record=False)
        M = D[var]
        self.raw = M
        self.S = sp.csc_matrix(M.S, dtype=float)
        self.rxns = [str(r) for r in np.atleast_1d(M.rxns)]
        self.mets = [str(x) for x in np.atleast_1d(M.mets)]
        self.lb = np.array(M.lb, float)
        self.ub = np.array(M.ub, float)
        self.rxnNames = [str(x) for x in np.atleast_1d(M.rxnNames)]
        self.grRules = [x if isinstance(x, str) else '' for x in np.atleast_1d(M.grRules)]
        self.subSystems = [self._ss(x) for x in np.atleast_1d(M.subSystems)]
        self.metFormulas = [x if isinstance(x, str) else '' for x in np.atleast_1d(M.metFormulas)]
        self.metCharges = np.array(M.metCharges, float)
        self.genes = [str(g) for g in np.atleast_1d(M.genes)]
        self.ri = {r: i for i, r in enumerate(self.rxns)}
        self.mi = {x: i for i, x in enumerate(self.mets)}
        nnz = np.diff(self.S.indptr)
        self.exch = nnz == 1                      # reacciones de un solo metabolito
        self.n_orig = len(self.rxns)

    @staticmethod
    def _ss(x):
        if isinstance(x, str):
            return x
        try:
            return str(np.atleast_1d(x)[0])
        except Exception:
            return ''

    # ------------------------------------------------------------------ edicion
    def agregar_reaccion(self, nombre, estequiometria, lb=0.0, ub=1000.0):
        """Agrega una columna (p. ej. una demanda de ATP) sin tocar el .mat."""
        col = np.zeros(len(self.mets))
        for met, coef in estequiometria.items():
            col[self.mi[met]] = coef
        self.S = sp.hstack([self.S, sp.csc_matrix(col[:, None])]).tocsc()
        self.rxns.append(nombre)
        self.rxnNames.append(nombre)
        self.grRules.append('')
        self.subSystems.append('agregada para validacion')
        self.lb = np.r_[self.lb, lb]
        self.ub = np.r_[self.ub, ub]
        self.exch = np.r_[self.exch, False]
        self.ri[nombre] = len(self.rxns) - 1

    def bounds_medio(self, captaciones, abrir_salidas=True, insulina_lb=None):
        """Cierra TODAS las captaciones y abre solo las de `captaciones` {EX_: max}."""
        lb = self.lb.copy()
        ub = self.ub.copy()
        lb[self.exch] = 0.0
        if not abrir_salidas:
            ub[self.exch] = 0.0
        for r, mx in captaciones.items():
            if r in self.ri:
                lb[self.ri[r]] = -abs(mx)
        if insulina_lb is not None and 'EX_inshex[e]' in self.ri:
            lb[self.ri['EX_inshex[e]']] = insulina_lb
        return lb, ub

    # ------------------------------------------------------------------- LP
    def lp(self, objetivo, lb=None, ub=None, sentido='max', fijas=None):
        """Optimiza una combinacion lineal {rxn: coef}. Devuelve (valor, v, estado)."""
        lb = self.lb.copy() if lb is None else lb.copy()
        ub = self.ub.copy() if ub is None else ub.copy()
        for r, val in (fijas or {}).items():
            lb[self.ri[r]] = val
            ub[self.ri[r]] = val
        c = np.zeros(len(self.rxns))
        for r, w in objetivo.items():
            c[self.ri[r]] = w
        sgn = -1.0 if sentido == 'max' else 1.0
        res = linprog(sgn * c, A_eq=self.S, b_eq=np.zeros(self.S.shape[0]),
                      bounds=np.c_[lb, ub], method='highs')
        if res.status != 0:
            return np.nan, None, res.status
        return sgn * res.fun, res.x, 0

    def fva(self, lista, lb=None, ub=None, fijas=None):
        """Rango [min, max] de cada reaccion de `lista`."""
        out = {}
        for r in lista:
            mn = self.lp({r: 1}, lb, ub, 'min', fijas)[0]
            mx = self.lp({r: 1}, lb, ub, 'max', fijas)[0]
            out[r] = (mn, mx)
        return out

    # ------------------------------------------------------------- balance
    @staticmethod
    def parse_formula(f):
        if not f or any(ch in f for ch in 'R*X') and not re.fullmatch(r'([A-Z][a-z]?\d*)+', f):
            return None
        d = {}
        for el, k in re.findall(r'([A-Z][a-z]?)(\d*)', f):
            d[el] = d.get(el, 0) + (int(k) if k else 1)
        return d

    def balance_elemental(self, idx):
        """Desbalance {elemento: valor} de la reaccion idx; None si falta formula."""
        col = self.S[:, idx]
        tot = {}
        carga = 0.0
        for mi, coef in zip(col.indices, col.data):
            f = self.parse_formula(self.metFormulas[mi])
            if f is None:
                return None, None
            for el, k in f.items():
                tot[el] = tot.get(el, 0) + coef * k
            carga += coef * (self.metCharges[mi] if np.isfinite(self.metCharges[mi]) else 0)
        return {k: v for k, v in tot.items() if abs(v) > 1e-6}, carga

    def formula(self, r):
        col = self.S[:, self.ri[r]]
        izq = [f"{-c:g} {self.mets[i]}" for i, c in zip(col.indices, col.data) if c < 0]
        der = [f"{c:g} {self.mets[i]}" for i, c in zip(col.indices, col.data) if c > 0]
        return ' + '.join(izq) + ' -> ' + ' + '.join(der)


RUTA_DEFAULT = '/mnt/user-data/uploads/MCBCI_DiaMED/resultados/modeloConsenso/islote_consenso.mat'
INORG = {'EX_h2o[e]': 1000, 'EX_h[e]': 1000, 'EX_pi[e]': 1000}


def cargar(ruta=RUTA_DEFAULT):
    mo = Modelo(ruta)
    mo.agregar_reaccion('DM_ATP_val', {'atp[c]': -1, 'h2o[c]': -1, 'adp[c]': 1, 'pi[c]': 1, 'h[c]': 1})
    return mo


def atp_max(mo, captaciones, fijar=None, insulina_lb=0.0):
    lb, ub = mo.bounds_medio(captaciones, insulina_lb=insulina_lb)
    for r, (a, b) in (fijar or {}).items():
        lb[mo.ri[r]] = a
        ub[mo.ri[r]] = b
    return mo.lp({'DM_ATP_val': 1}, lb, ub)


def ruta_minima(mo, lb, ub, fijar):
    """Solucion de flujo total minimo (L1) con reacciones fijadas: muestra el ciclo/ruta."""
    from scipy.optimize import linprog
    n = len(mo.rxns)
    A = sp.hstack([mo.S, -mo.S]).tocsc()
    lb = lb.copy(); ub = ub.copy()
    for r, val in fijar.items():
        lb[mo.ri[r]] = ub[mo.ri[r]] = val
    bp = np.c_[np.maximum(lb, 0), np.maximum(ub, 0)]
    bn = np.c_[np.maximum(-ub, 0), np.maximum(-lb, 0)]
    r = linprog(np.ones(2 * n), A_eq=A, b_eq=np.zeros(mo.S.shape[0]), bounds=np.r_[bp, bn], method='highs')
    if r.status != 0:
        return None
    return r.x[:n] - r.x[n:]


def romper_ciclos_atp(mo, max_iter=50, tol=1e-6, verbose=True):
    """Busca ciclos que producen ATP sin nutrientes y los rompe uno por uno.

    En cada iteracion obtiene el ciclo de flujo minimo que genera ATP con todas las
    captaciones cerradas. Entre sus reacciones elige una reversible que se usa en la
    direccion que la termodinamica de Recon3D (lb/ub_reconThermo) marca como imposible,
    y le cierra esa direccion. Si ninguna cumple, se detiene y devuelve el ciclo para
    revision manual. Devuelve (restricciones, ciclo_pendiente).
    """
    R = mo.raw
    n0 = mo.n_orig
    lbt = np.array(R.lb_reconThermo, float)
    ubt = np.array(R.ub_reconThermo, float)
    restricciones = []
    for it in range(max_iter):
        val = atp_max(mo, {})[0]
        if not np.isfinite(val) or val <= tol:
            return restricciones, None
        lb, ub = mo.bounds_medio({}, insulina_lb=0)
        w = ruta_minima(mo, lb, ub, {'DM_ATP_val': 1})
        cand = []
        for j in np.where(np.abs(w) > tol)[0]:
            if j >= n0 or mo.exch[j]:
                continue
            if w[j] < 0 and mo.lb[j] < 0 and lbt[j] >= 0:
                cand.append((j, 'lb'))
            elif w[j] > 0 and mo.ub[j] > 0 and ubt[j] <= 0 and mo.lb[j] < 0:
                # solo cerramos la direccion de adelante si la reaccion era reversible
                cand.append((j, 'ub'))
        if not cand:
            ciclo = [(mo.rxns[j], round(w[j], 4), mo.formula(mo.rxns[j])) for j in np.where(np.abs(w) > tol)[0]]
            return restricciones, ciclo
        # preferimos transportes y reacciones con mayor flujo en el ciclo
        j, lado = sorted(cand, key=lambda t: -abs(w[t[0]]))[0]
        antes = (mo.lb[j], mo.ub[j])
        if lado == 'lb':
            mo.lb[j] = 0.0
        else:
            mo.ub[j] = 0.0
        restricciones.append(dict(rxns=mo.rxns[j], lb=mo.lb[j], ub=mo.ub[j], lb_antes=antes[0], ub_antes=antes[1],
                                  razon='ciclo que genera ATP sin nutrientes; direccion termodinamicamente imposible (Recon3D)',
                                  ATP_libre_antes=round(val, 3), formula=mo.formula(mo.rxns[j])))
        if verbose:
            print(f'iter {it + 1}: ATP libre={val:.2f} -> cierro {lado} de {mo.rxns[j]}: {mo.formula(mo.rxns[j])[:90]}')
    return restricciones, 'max_iter'


def evaluar_regla(regla, genes_off):
    """True si la reaccion sigue activa con los genes `genes_off` apagados (reglas de Entrez)."""
    if not regla.strip():
        return True
    expr = re.sub(r'(\d+)(\.\d+)?', lambda m: 'False' if m.group(1) in genes_off else 'True', regla)
    try:
        return bool(eval(expr))
    except Exception:
        return True


def reacciones_dependientes(mo, genes_off):
    """Reacciones que quedan sin enzima si se apagan `genes_off` (str de Entrez)."""
    genes_off = {str(g) for g in genes_off}
    out = []
    for j, regla in enumerate(mo.grRules[:mo.n_orig]):
        if regla and any(g in re.findall(r'\d+', regla) for g in genes_off):
            if not evaluar_regla(regla, genes_off):
                out.append(mo.rxns[j])
    return out


# ----------------------------------------------------------------- expresion por reaccion
def _tokens(regla):
    return re.findall(r'\(|\)|and|or|[^\s()]+', regla)


def _eval_gpr(tokens, val):
    """Evalua una regla GPR: AND = min, OR = max (como mapExpressionToReactions)."""
    pos = [0]

    def expr():
        vals = [term()]
        while pos[0] < len(tokens) and tokens[pos[0]] == 'or':
            pos[0] += 1
            vals.append(term())
        vals = [x for x in vals if x is not None]
        return max(vals) if vals else None

    def term():
        vals = [factor()]
        while pos[0] < len(tokens) and tokens[pos[0]] == 'and':
            pos[0] += 1
            vals.append(factor())
        vals = [x for x in vals if x is not None]
        return min(vals) if vals else None

    def factor():
        t = tokens[pos[0]]
        pos[0] += 1
        if t == '(':
            x = expr()
            pos[0] += 1  # ')'
            return x
        return val.get(t.split('.')[0])

    return expr()


def mapear_expresion(mo, gen_valor):
    """Expresion por reaccion a partir de {Entrez: valor}; NaN si la reaccion no tiene dato."""
    out = np.full(len(mo.rxns), np.nan)
    for j, regla in enumerate(mo.grRules):
        if regla:
            try:
                x = _eval_gpr(_tokens(regla), gen_valor)
            except Exception:
                x = None
            if x is not None:
                out[j] = x
    return out


def pesos_german(expr, sconsistente):
    """Penalizacion de german.m: -(log e - max log e); sin dato -> media; intercambios -> 0."""
    e = np.array(expr, float).copy()
    e[e <= 0] = np.nan
    pen = -(np.log(e) - np.nanmax(np.log(e)))
    pen[np.isnan(pen)] = np.nanmean(pen)
    pen[~sconsistente] = 0
    return pen + 1e-6
