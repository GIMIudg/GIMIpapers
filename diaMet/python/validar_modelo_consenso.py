"""
validar_modelo_consenso.py
==========================
Bateria de pruebas para validar el modelo consenso de islote pancreatico humano
(resultados/modeloConsenso/islote_consenso.mat, generado con diaMet/matlab/modeloConsenso.m).

Solo usa numpy, scipy (linprog/HiGHS), pandas y openpyxl: no necesita COBRApy ni MATLAB.

Uso:
    python validar_modelo_consenso.py <ruta/islote_consenso.mat> <ruta/bibliomicData_pancreas.xlsx> <carpeta_salida>

Pruebas (cada una devuelve PASA / FALLA / AVISO con el valor medido):
  A. Integridad
     A1  reacciones criticas de celula beta presentes
     A2  balance elemental y de carga de reacciones internas
     A3  reacciones que dependen solo de genes curados como inactivos
  B. Termodinamica / "nada gratis"
     B1  ATP sin nutrientes (debe ser 0)
     B2  cofactores reducidos y GTP sin nutrientes (deben ser 0)
     B3  metabolitos de carbono secretables sin nutrientes (debe ser 0)
  C. Bioenergetica
     C1  ATP por glucosa con O2 (esperado ~ 26-32)
     C2  ATP por glucosa sin O2 (esperado ~ 2)
     C3  ATP por palmitato con O2 (esperado > 0; teorico ~ 100-106)
     C4  ATP crece linealmente con la glucosa
  D. Fisiologia de celula beta (medio tipo M199)
     D1  secrecion de insulina factible en el medio
     D2  sin un aminoacido esencial que la insulina contiene -> secrecion imposible;
         sin Met o Trp (la insulina humana no los tiene) -> sigue siendo posible
     D3  lactato liberado por glucosa (celula beta: < 10 % del carbono)
     D4  anaplerosis por piruvato carboxilasa posible con glucosa
     D5  ciclo piruvato-malato (enzima malica citosolica) posible
     D6  lanzadera de glicerol-fosfato posible
     D7  dependencia de la glucocinasa (sin HEX4 la fosforilacion de glucosa deberia caer)
     D8  knockouts de genes clave (INS, GCK, PC, MPC1, PDHA1)
  E. Funcionalidad global
     E1  reacciones bloqueadas en el medio (FVA de todas las reacciones)

Ademas, `romper_ciclos_atp` busca automaticamente los ciclos que generan ATP gratis y
propone las restricciones minimas (se guardan en restricciones_propuestas.csv).
"""
import os
import sys
import time
import json
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import valmod_lib as V  # noqa: E402

# ----------------------------------------------------------------------------- medio
# Componentes del medio M199 (medio de cultivo de islotes del grupo de Pisa; verificar
# en Metodos de Marselli et al. 2020) que tienen intercambio en el modelo. Las cotas son
# RELATIVAS a la glucosa (= 1) y son una eleccion de modelado, no mediciones.
MEDIO_INORG = {'EX_h2o[e]': 1000, 'EX_h[e]': 1000, 'EX_pi[e]': 1000, 'EX_o2[e]': 1000,
               'EX_co2[e]': 1000, 'EX_hco3[e]': 1000, 'EX_nh4[e]': 1000, 'EX_so4[e]': 1000,
               'EX_fe2[e]': 1, 'EX_fe3[e]': 1, 'EX_zn2[e]': 1}
AMINOACIDOS = ['ala_L', 'arg_L', 'asn_L', 'cys_L', 'gln_L', 'gly', 'his_L', 'ile_L', 'leu_L', 'lys_L',
               'met_L', 'phe_L', 'pro_L', 'ser_L', 'thr_L', 'trp_L', 'tyr_L', 'val_L']
VITAMINAS_OTROS = ['ribflv', 'ncam', 'nac', 'pydxn', 'pydx', 'pydam', 'fol', 'pnto_R', 'btn',
                   'chol', 'inost', 'ascb_L', 'retinol', 'vitd3', 'ade', 'gua', 'thym', 'ura',
                   'xan', 'chsterol', 'gthrd', 'rib_D', 'drib', 'ac']
COTA_AA = 0.05      # captacion maxima de cada aminoacido (relativa a glucosa = 1)
COTA_VIT = 0.01     # captacion maxima de vitaminas, bases, colesterol...
ESENCIALES_EN_INSULINA = ['his_L', 'ile_L', 'leu_L', 'lys_L', 'phe_L', 'thr_L', 'val_L']
ESENCIALES_NO_EN_INSULINA = ['met_L', 'trp_L']


def medio(mo, glucosa=1.0, palmitato=0.0, sin=()):
    capt = dict(MEDIO_INORG)
    capt['EX_glc_D[e]'] = glucosa
    for a in AMINOACIDOS:
        capt[f'EX_{a}[e]'] = COTA_AA
    for x in VITAMINAS_OTROS:
        capt[f'EX_{x}[e]'] = COTA_VIT
    if palmitato:
        capt['EX_hdca[e]'] = palmitato
    for s in sin:
        capt.pop(s, None)
    return {k: v for k, v in capt.items() if k in mo.ri}


def resultado(prueba, descripcion, valor, esperado, estado, nota=''):
    return dict(prueba=prueba, descripcion=descripcion, valor=valor, esperado=esperado,
                estado=estado, nota=nota)


# ----------------------------------------------------------------------------- pruebas
def pruebas_A(mo, bibliomica):
    out = []
    criticas = ['EX_glc_D[e]', 'GLCt1r', 'HEX4', 'PGI', 'PFK', 'GAPD', 'PGK', 'PYK', 'PYRt2mMPC',
                'PDHm', 'PCm', 'CSm', 'AKGDm', 'G3PD2m', 'EX_o2[e]', 'ATPS4minew', 'r1492',
                'INSsyn', 'INSHEXg', 'EX_inshex[e]', 'EX_hdca[e]', 'EX_arg_L[e]']
    faltan = [r for r in criticas if r not in mo.ri]
    out.append(resultado('A1', 'Reacciones criticas de celula beta presentes',
                         f'{len(criticas) - len(faltan)}/{len(criticas)}', 'todas',
                         'PASA' if not faltan else 'FALLA', ', '.join(faltan)))
    desb, sinf = [], 0
    for j in range(mo.n_orig):
        if mo.exch[j]:
            continue
        d, carga = mo.balance_elemental(j)
        if d is None:
            sinf += 1
            continue
        if d or abs(carga) > 1e-6:
            desb.append(mo.rxns[j])
    nint = int((~mo.exch[:mo.n_orig]).sum())
    out.append(resultado('A2', 'Reacciones internas con desbalance elemental o de carga',
                         f'{len(desb)} de {nint} ({100 * len(desb) / nint:.1f} %)', '< 5 %',
                         'PASA' if len(desb) / nint < 0.05 else 'AVISO',
                         'heredadas de Recon3D (sulfatacion/PAPS, lipidos genericos)'))
    ig = pd.read_excel(bibliomica, 'inactiveGenes')
    dep = [r for r in V.reacciones_dependientes(mo, set(ig.genes.astype(str)))
           if not (mo.lb[mo.ri[r]] == 0 and mo.ub[mo.ri[r]] == 0)]   # ignora las ya cerradas
    out.append(resultado('A3', 'Reacciones catalizadas solo por genes curados como inactivos',
                         len(dep), 0, 'PASA' if not dep else 'FALLA', ', '.join(dep)))
    return out, desb


def pruebas_B(mo):
    out = []
    v = V.atp_max(mo, {})[0]
    out.append(resultado('B1', 'ATP sin nutrientes (todas las captaciones cerradas)', round(v, 4), 0,
                         'PASA' if v <= 1e-6 else 'FALLA'))
    demandas = {
        'NADH mitocondrial': {'nadh[m]': -1, 'nad[m]': 1, 'h[m]': 1},
        'NADPH citosolico': {'nadph[c]': -1, 'nadp[c]': 1, 'h[c]': 1},
        'FADH2 mitocondrial': {'fadh2[m]': -1, 'fad[m]': 1, 'h[m]': 2},
        'GTP citosolico': {'gtp[c]': -1, 'h2o[c]': -1, 'gdp[c]': 1, 'pi[c]': 1, 'h[c]': 1},
        'acetil-CoA mitocondrial': {'accoa[m]': -1, 'h2o[m]': -1, 'coa[m]': 1, 'ac[m]': 1, 'h[m]': 1},
    }
    libres = []
    for nombre, est in demandas.items():
        if not all(m in mo.mi for m in est):
            continue
        rid = 'DM_val_' + nombre.split()[0]
        if rid not in mo.ri:
            mo.agregar_reaccion(rid, est)
        lb, ub = mo.bounds_medio({}, insulina_lb=0)
        val = mo.lp({rid: 1}, lb, ub)[0]
        if val > 1e-6:
            libres.append(f'{nombre}={val:.2f}')
    out.append(resultado('B2', 'Cofactores (NADH, NADPH, FADH2, GTP, acetil-CoA) sin nutrientes',
                         'ninguno' if not libres else '; '.join(libres), 'ninguno',
                         'PASA' if not libres else 'FALLA'))
    lb, ub = mo.bounds_medio({'EX_h2o[e]': 1000, 'EX_h[e]': 1000, 'EX_pi[e]': 1000}, insulina_lb=0)
    secret = []
    for j in np.where(mo.exch[:mo.n_orig])[0]:
        r = mo.rxns[j]
        if r in ('EX_h2o[e]', 'EX_h[e]', 'EX_pi[e]', 'EX_o2[e]', 'EX_h2o2[e]', 'EX_o2s[e]'):
            continue
        val = mo.lp({r: 1}, lb, ub)[0]
        if val > 1e-6:
            secret.append(r)
    out.append(resultado('B3', 'Metabolitos que se pueden secretar sin ningun nutriente',
                         len(secret), 0, 'PASA' if not secret else 'FALLA', ', '.join(secret[:15])))
    return out


def pruebas_C(mo):
    out = []
    inorg = {'EX_h2o[e]': 1000, 'EX_h[e]': 1000, 'EX_pi[e]': 1000, 'EX_co2[e]': 1000, 'EX_hco3[e]': 1000}
    a1 = V.atp_max(mo, {**inorg, 'EX_glc_D[e]': 1, 'EX_o2[e]': 1000})[0]
    out.append(resultado('C1', 'ATP maximo por glucosa con O2', round(a1, 2), '26-32',
                         'PASA' if 24 <= a1 <= 33 else 'FALLA',
                         'ATP sintasa con 4 H+/ATP; lanzadera de glicerol-P baja el rendimiento'))
    a2 = V.atp_max(mo, {**inorg, 'EX_glc_D[e]': 1})[0]
    out.append(resultado('C2', 'ATP maximo por glucosa sin O2', round(a2, 2), '~2',
                         'PASA' if 1.5 <= a2 <= 3 else 'FALLA'))
    a3 = V.atp_max(mo, {**inorg, 'EX_hdca[e]': 1, 'EX_o2[e]': 1000})[0]
    out.append(resultado('C3', 'ATP maximo por palmitato con O2', round(a3, 2), '80-106',
                         'PASA' if 70 <= a3 <= 110 else 'FALLA'))
    xs = np.linspace(0, 1, 6)
    ys = [V.atp_max(mo, {**inorg, 'EX_glc_D[e]': x, 'EX_o2[e]': 1000})[0] for x in xs]
    pend = np.polyfit(xs, ys, 1)
    r2 = np.corrcoef(xs, ys)[0, 1] ** 2
    out.append(resultado('C4', 'ATP maximo crece con la glucosa (pendiente, R2)',
                         f'{pend[0]:.2f} ATP/glc, R2={r2:.4f}', 'pendiente = C1, R2 ~ 1',
                         'PASA' if r2 > 0.999 and abs(pend[0] - a1) < 0.5 else 'FALLA'))
    return out, dict(glucosa=xs.tolist(), atp=ys, atp_glc_O2=a1, atp_glc_sinO2=a2, atp_palm=a3)


def _factible(mo, capt, insulina_lb=0.0005, fijar=None):
    lb, ub = mo.bounds_medio(capt, insulina_lb=insulina_lb)
    for r, (a, b) in (fijar or {}).items():
        lb[mo.ri[r]] = a
        ub[mo.ri[r]] = b
    return mo.lp({'EX_inshex[e]': 1}, lb, ub)


def pruebas_D(mo):
    out = []
    capt = medio(mo)
    ins, _, st = _factible(mo, capt)
    out.append(resultado('D1', 'Secrecion de insulina factible en medio tipo M199 (max)',
                         round(ins, 4) if st == 0 else 'NO factible', '>= 0.0005',
                         'PASA' if st == 0 else 'FALLA'))
    sin_ok, con_ok = [], []
    for aa in ESENCIALES_EN_INSULINA:
        st = _factible(mo, medio(mo, sin=[f'EX_{aa}[e]']))[2]
        sin_ok.append(f'{aa}:{"imposible" if st != 0 else "posible"}')
    for aa in ESENCIALES_NO_EN_INSULINA:
        st = _factible(mo, medio(mo, sin=[f'EX_{aa}[e]']))[2]
        con_ok.append(f'{aa}:{"imposible" if st != 0 else "posible"}')
    ok = all('imposible' in s for s in sin_ok) and all('posible' == s.split(':')[1] for s in con_ok)
    out.append(resultado('D2', 'Quitar un esencial de la insulina impide secretarla; Met/Trp no',
                         '; '.join(sin_ok + con_ok), 'esenciales de insulina: imposible; Met/Trp: posible',
                         'PASA' if ok else 'FALLA'))

    lb, ub = mo.bounds_medio(capt, insulina_lb=0.0005)
    lb[mo.ri['EX_glc_D[e]']] = ub[mo.ri['EX_glc_D[e]']] = -1.0
    atpmax = mo.lp({'DM_ATP_val': 1}, lb, ub)[0]
    lb90 = lb.copy()
    lb90[mo.ri['DM_ATP_val']] = 0.9 * atpmax
    lac_max = mo.lp({'EX_lac_L[e]': 1}, lb, ub)[0]
    lac_90 = mo.lp({'EX_lac_L[e]': 1}, lb90, ub)[0]
    frac = lac_max / 2.0
    out.append(resultado('D3', 'Lactato maximo liberado por glucosa (fraccion del carbono)',
                         f'{lac_max:.2f} lac/glc ({100 * frac:.0f} %); con ATP>=90%: {lac_90:.2f}',
                         '< 0.2 lac/glc (< 10 %)', 'PASA' if lac_max < 0.2 else 'FALLA',
                         'beta-celula: LDHA y MCT1 son genes prohibidos'))
    pc = mo.fva(['PCm', 'PDHm'], lb, ub)
    pc90 = mo.fva(['PCm'], lb90, ub)
    out.append(resultado('D4', 'Piruvato carboxilasa con glucosa = 1 [min, max]; con ATP>=90%',
                         f'PC {pc["PCm"][0]:.2f}-{pc["PCm"][1]:.2f}; PC(ATP>=90%) {pc90["PCm"][0]:.2f}-{pc90["PCm"][1]:.2f}',
                         'max > 0.3 (PC ~ 40-50 % del piruvato en beta)',
                         'PASA' if pc['PCm'][1] > 0.3 else 'FALLA'))
    me = [r for r in ('ME2', 'ME1') if r in mo.ri]
    mev = mo.fva(me, lb, ub) if me else {}
    out.append(resultado('D5', 'Enzima malica citosolica (ciclo piruvato-malato) [min, max]',
                         '; '.join(f'{k} {a:.2f}-{b:.2f}' for k, (a, b) in mev.items()) or 'ausente',
                         'max > 0', 'PASA' if mev and max(b for a, b in mev.values()) > 1e-6 else 'FALLA'))
    g3 = mo.fva(['G3PD2m'], lb, ub)['G3PD2m'] if 'G3PD2m' in mo.ri else (np.nan, np.nan)
    out.append(resultado('D6', 'Lanzadera de glicerol-fosfato (G3PD2m) [min, max]',
                         f'{g3[0]:.2f}-{g3[1]:.2f}', 'max > 0', 'PASA' if g3[1] > 1e-6 else 'FALLA'))
    lbk, ubk = lb.copy(), ub.copy()
    lbk[mo.ri['HEX4']] = ubk[mo.ri['HEX4']] = 0
    atp_sin_gck = mo.lp({'DM_ATP_val': 1}, lbk, ubk)[0]
    out.append(resultado('D7', 'ATP con glucosa=1 sin glucocinasa (HEX4=0) / con HEX4',
                         f'{atp_sin_gck:.2f} / {atpmax:.2f}', 'debe caer mucho (GCK es el sensor)',
                         'AVISO',
                         'limitacion de FBA: GCK y las hexocinasas I-III catalizan las mismas reacciones '
                         '(HEX1, HEX4, r0354, r0355); la seleccion por afinidad (Km) no es estequiometrica'))
    genes = {'INS': '3630', 'GCK': '2645', 'PC': '5091', 'MPC1': '51660', 'PDHA1': '5160'}
    filas = []
    for sym, g in genes.items():
        off = V.reacciones_dependientes(mo, {g})
        lbg, ubg = lb.copy(), ub.copy()
        for r in off:
            lbg[mo.ri[r]] = ubg[mo.ri[r]] = 0
        a = mo.lp({'DM_ATP_val': 1}, lbg, ubg)
        filas.append(f'{sym}: {len(off)} rxns, ATP={a[0]:.2f}' if a[2] == 0 else f'{sym}: {len(off)} rxns, infactible')
    out.append(resultado('D8', 'Knockout de genes clave (glucosa=1, insulina >= 0.0005)', '; '.join(filas),
                         'INS: infactible; resto: ATP menor o igual', 'AVISO', 'interpretar a mano'))
    return out


def prueba_E(mo):
    capt = medio(mo)
    lb, ub = mo.bounds_medio(capt, insulina_lb=0.0005)
    t = time.time()
    bloq = []
    for j in range(mo.n_orig):
        r = mo.rxns[j]
        mx = mo.lp({r: 1}, lb, ub, 'max')[0]
        mn = mo.lp({r: 1}, lb, ub, 'min')[0]
        if abs(mx) < 1e-7 and abs(mn) < 1e-7:
            bloq.append(r)
    n = mo.n_orig
    return [resultado('E1', 'Reacciones bloqueadas en medio tipo M199',
                      f'{len(bloq)} de {n} ({100 * len(bloq) / n:.1f} %)', '< 20 %',
                      'PASA' if len(bloq) / n < 0.2 else 'AVISO', f'{time.time() - t:.0f} s')], bloq


# ------------------------------------------------------- restricciones de simulacion
# Restricciones que NO van en la bibliomica (dependen de la escala de la simulacion) sino en
# el script de flujos: se aplican a cada muestra antes de la norma 2 ponderada.
RESTRICCIONES_SIMULACION = [
    dict(rxns='EX_glc_D[e]', lb=-1.0, ub=-1.0,
         razon='captacion de glucosa fija = 1 (unidad de referencia; todo flujo queda por glucosa)'),
    dict(rxns='EX_lac_L[e]', lb=0.0, ub=0.1,
         razon='celula beta libera poco lactato (LDHA y MCT1 prohibidos): <= 10 % del carbono de la glucosa'),
    dict(rxns='EX_inshex[e]', lb=0.0005, ub=0.05, razon='secrecion de insulina (ya en la bibliomica)'),
]


def aplicar_restricciones_simulacion(mo, lb, ub):
    for r in RESTRICCIONES_SIMULACION:
        if r['rxns'] in mo.ri:
            lb[mo.ri[r['rxns']]] = r['lb']
            ub[mo.ri[r['rxns']]] = r['ub']
    return lb, ub


def prueba_F(mo):
    """Escenario final: medio M199 cerrado + restricciones de simulacion."""
    lb, ub = mo.bounds_medio(medio(mo), insulina_lb=0.0005)
    lb, ub = aplicar_restricciones_simulacion(mo, lb, ub)
    atp, _, st = mo.lp({'DM_ATP_val': 1}, lb, ub)
    rng = mo.fva(['EX_lac_L[e]', 'PCm', 'PDHm', 'G3PD2m', 'EX_inshex[e]'], lb, ub)
    txt = f'ATP max={atp:.2f}; ' + '; '.join(f'{k} {a:.3f}-{b:.3f}' for k, (a, b) in rng.items())
    ok = st == 0 and rng['EX_lac_L[e]'][1] <= 0.1 + 1e-9 and rng['PCm'][1] > 0
    return [resultado('F1', 'Escenario final (M199 + glucosa=1 + lactato<=0.1 + insulina): factible y rangos',
                      txt, 'factible; lactato <= 0.1; PC y PDH con flujo posible', 'PASA' if ok else 'FALLA')]


# ----------------------------------------------------------------------------- parches
def aplicar_parches(mo):
    """Simula en Python los cambios propuestos a la bibliomica, para ver su efecto ANTES de
    regenerar el modelo en MATLAB. Devuelve la lista de cambios aplicados."""
    hechos = []
    # 1) Arginina: la insulina la necesita y el modelo no tiene intercambio de arginina
    if 'EX_arg_L[e]' not in mo.ri and 'arg_L[e]' in mo.mi:
        mo.agregar_reaccion('EX_arg_L[e]', {'arg_L[e]': -1}, lb=-1000, ub=1000)
        mo.exch[-1] = True
        hechos.append('agregar EX_arg_L[e] (intercambio de arginina; M199 contiene arginina)')
    # 1b) Cualquier componente del medio cuyo metabolito exista pero haya perdido su intercambio
    for r in list(medio(mo, palmitato=1.0)) + [f'EX_{a}[e]' for a in AMINOACIDOS] + [f'EX_{x}[e]' for x in VITAMINAS_OTROS] + ['EX_hdca[e]']:
        met = r[3:]
        if r not in mo.ri and met in mo.mi:
            mo.agregar_reaccion(r, {met: -1}, lb=-1000, ub=1000)
            mo.exch[-1] = True
            hechos.append(f'agregar {r} (componente del medio sin intercambio)')
    # 2) PEPCK citosolica: solo la cataliza PCK1, gen curado como inactivo en celula beta
    if 'PEPCK' in mo.ri and mo.ub[mo.ri['PEPCK']] > 0:
        mo.lb[mo.ri['PEPCK']] = mo.ub[mo.ri['PEPCK']] = 0
        hechos.append('cerrar PEPCK (solo PCK1, gen prohibido en celula beta)')
    return hechos


# ----------------------------------------------------------------------------- main
def main(ruta_mat, ruta_bib, salida, hacer_fva_completo=True):
    os.makedirs(salida, exist_ok=True)
    mo = V.cargar(ruta_mat)
    res = []

    # 1) Modelo tal como sale de XomicsToModel
    b0 = pruebas_B(mo)
    for r in b0:
        r['prueba'] += ' (original)'
    res += b0

    # 2) Romper ciclos de ATP gratis y documentar las restricciones
    restr, pendiente = V.romper_ciclos_atp(mo, verbose=False)
    pd.DataFrame(restr).to_csv(os.path.join(salida, 'restricciones_propuestas.csv'), index=False)
    if pendiente:
        pd.DataFrame(pendiente if isinstance(pendiente, list) else [],
                     columns=['rxn', 'flujo', 'formula']).to_csv(os.path.join(salida, 'ciclo_pendiente.csv'), index=False)

    # 3) Pruebas sobre el modelo corregido
    a, desb = pruebas_A(mo, ruta_bib)
    res += a
    res += pruebas_B(mo)
    c, curva = pruebas_C(mo)
    res += c
    d0 = pruebas_D(mo)
    for r in d0:
        r['prueba'] += ' (sin parches)'
    res += d0

    # 4) Simular los cambios propuestos a la bibliomica y repetir A3 y D
    parches = aplicar_parches(mo)
    a3 = [r for r in pruebas_A(mo, ruta_bib)[0] if r['prueba'] == 'A3']
    for r in a3 + (d1 := pruebas_D(mo)):
        r['prueba'] += ' (con parches)'
    res += a3 + d1
    res += prueba_F(mo)
    pd.DataFrame(RESTRICCIONES_SIMULACION).to_csv(os.path.join(salida, 'restricciones_simulacion.csv'), index=False)
    bloq = []
    if hacer_fva_completo:
        e, bloq = prueba_E(mo)
        res += e

    tabla = pd.DataFrame(res)
    tabla.to_csv(os.path.join(salida, 'validacion_resultados.csv'), index=False)
    pd.Series(desb, name='rxns').to_csv(os.path.join(salida, 'reacciones_desbalanceadas.csv'), index=False)
    pd.Series(bloq, name='rxns').to_csv(os.path.join(salida, 'reacciones_bloqueadas_M199.csv'), index=False)
    with open(os.path.join(salida, 'curva_atp_glucosa.json'), 'w') as f:
        json.dump(curva, f, indent=1)
    with open(os.path.join(salida, 'parches_simulados.txt'), 'w') as f:
        f.write('\n'.join(parches))
    return tabla, restr, curva


if __name__ == '__main__':
    if len(sys.argv) < 4:
        print(__doc__)
        sys.exit(1)
    tabla, restr, _ = main(sys.argv[1], sys.argv[2], sys.argv[3])
    pd.set_option('display.width', 200, 'display.max_colwidth', 80)
    print(tabla[['prueba', 'estado', 'valor', 'esperado']].to_string(index=False))
    print(f'\nRestricciones propuestas: {len(restr)} (ver restricciones_propuestas.csv)')
