"""
prototipo_flujos.py
Reproduce en Python (sin MATLAB) los objetivos de modelMultipleObjectives que usa
flujos_consenso.m, para probar la validacion antes de tener los flujos oficiales:
    unWeighted1norm / Weighted1normGE   min sum w|v|      (LP, HiGHS)
    unWeighted2norm / Weighted2normGE   min 1/2 v' W v    (QP, OSQP)
con S v = 0, medio M199 y restricciones de simulacion. Pesos de german.m.
NO sustituye a modelMultipleObjectives: es un control independiente.
"""
import os
import sys
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.optimize import linprog

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import valmod_lib as V  # noqa: E402


SECRECION_PERMITIDA = ['EX_co2[e]', 'EX_hco3[e]', 'EX_h2o[e]', 'EX_h[e]', 'EX_nh4[e]', 'EX_urea[e]',
                       'EX_lac_L[e]', 'EX_inshex[e]', 'EX_cpeptide[e]', 'EX_pi[e]', 'EX_so4[e]', 'EX_o2[e]']


def preparar(mo, carpeta_val, fraccion_atp=None):
    """Medio M199 + restricciones de simulacion + secrecion cerrada (+ demanda de ATP)."""
    med = pd.read_csv(os.path.join(carpeta_val, 'medio_M199.csv'))
    rst = pd.read_csv(os.path.join(carpeta_val, 'restricciones_simulacion.csv'))
    sec_path = os.path.join(carpeta_val, 'secrecion_permitida.csv')
    permitida = pd.read_csv(sec_path).rxns.tolist() if os.path.exists(sec_path) else SECRECION_PERMITIDA
    if 'DM_atp_c_' not in mo.ri:
        mo.agregar_reaccion('DM_atp_c_', {'atp[c]': -1, 'h2o[c]': -1, 'adp[c]': 1, 'pi[c]': 1, 'h[c]': 1})
    lb, ub = mo.bounds_medio(dict(zip(med.rxns, med.maxUptake)), insulina_lb=None)
    for r in rst.itertuples():
        if r.rxns in mo.ri:
            lb[mo.ri[r.rxns]], ub[mo.ri[r.rxns]] = r.lb, r.ub
    for j in np.where(mo.exch)[0]:
        if mo.rxns[j] not in permitida:
            ub[j] = min(ub[j], 0.0)
    if fraccion_atp:
        atpmax = mo.lp({'DM_atp_c_': 1}, lb, ub)[0]
        lb[mo.ri['DM_atp_c_']] = fraccion_atp * atpmax
    return lb, ub


def norma1(mo, lb, ub, w):
    n = len(mo.rxns)
    A = sp.hstack([mo.S, -mo.S]).tocsc()
    bp = np.c_[np.maximum(lb, 0), np.maximum(ub, 0)]
    bn = np.c_[np.maximum(-ub, 0), np.maximum(-lb, 0)]
    r = linprog(np.r_[w, w], A_eq=A, b_eq=np.zeros(mo.S.shape[0]), bounds=np.r_[bp, bn], method='highs')
    return (r.x[:n] - r.x[n:], 1) if r.status == 0 else (np.full(n, np.nan), r.status)


def norma2(mo, lb, ub, w):
    """min 1/2 v' diag(w) v  s.a.  S v = 0, lb <= v <= ub   (QP convexo con Clarabel)."""
    import clarabel
    n = len(mo.rxns)
    m = mo.S.shape[0]
    P = sp.diags(np.asarray(w, float)).tocsc()
    fin_u = np.isfinite(ub)
    fin_l = np.isfinite(lb)
    A = sp.vstack([mo.S, sp.eye(n, format='csc')[fin_u], -sp.eye(n, format='csc')[fin_l]]).tocsc()
    b = np.r_[np.zeros(m), ub[fin_u], -lb[fin_l]]
    cones = [clarabel.ZeroConeT(m), clarabel.NonnegativeConeT(int(fin_u.sum() + fin_l.sum()))]
    st = clarabel.DefaultSettings()
    st.verbose = False
    st.tol_gap_abs = st.tol_gap_rel = st.tol_feas = 1e-10
    sol = clarabel.DefaultSolver(P, np.zeros(n), A, b, cones, st).solve()
    if str(sol.status) not in ('Solved', 'AlmostSolved'):
        return np.full(n, np.nan), str(sol.status)
    return np.array(sol.x), 1


def main(ruta_mat, carpeta_val, ruta_etq, ruta_E, salida, fraccion_atp=0.5, norma2_tambien=False):
    os.makedirs(salida, exist_ok=True)
    mo = V.Modelo(ruta_mat)
    lb, ub = preparar(mo, carpeta_val, float(fraccion_atp))
    etq = pd.read_csv(ruta_etq)
    etq = etq[etq.modelo != 'SIN MODELO']
    E = np.load(ruta_E)
    scons = np.r_[np.array(mo.raw.SConsistentRxnBool, bool), np.zeros(len(mo.rxns) - mo.n_orig, bool)]
    n = len(mo.rxns)
    info = pd.DataFrame({'Reaccion': mo.rxns, 'Nombre': mo.rxnNames, 'Subsistema': mo.subSystems})
    uno = np.ones(n)
    v1u, _ = norma1(mo, lb, ub, uno)
    v2u = norma2(mo, lb, ub, uno)[0] if norma2_tambien else None
    objs = ['unWeighted1norm', 'Weighted1normGE'] + (['unWeighted2norm', 'Weighted2normGE'] if norma2_tambien else [])
    out = {k: np.full((n, len(etq)), np.nan) for k in objs}
    for k, gsm in enumerate(etq.GSM):
        w = V.pesos_german(np.r_[E[:, k], np.full(len(mo.rxns) - mo.n_orig, np.nan)], scons)
        out['unWeighted1norm'][:, k] = v1u
        out['Weighted1normGE'][:, k] = norma1(mo, lb, ub, w)[0]
        if norma2_tambien:   # QP con Clarabel
            out['unWeighted2norm'][:, k] = v2u
            out['Weighted2normGE'][:, k] = norma2(mo, lb, ub, w)[0]
        if k % 20 == 0:
            print(k, gsm, flush=True)
    for ob, X in out.items():
        pd.concat([info, pd.DataFrame(X, columns=etq.GSM.values)], axis=1).to_csv(os.path.join(salida, f'flujos_{ob}.csv'), index=False)
    pd.concat([info.iloc[:mo.n_orig], pd.DataFrame(E, columns=etq.GSM.values)], axis=1).to_csv(os.path.join(salida, 'expresionRxns.csv'), index=False)


if __name__ == '__main__':
    main(*sys.argv[1:7])
