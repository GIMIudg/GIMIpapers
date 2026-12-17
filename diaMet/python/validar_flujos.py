"""
validar_flujos.py
=================
Valida los flujos por muestra calculados con diaMet/matlab/flujos_consenso.m
(modelMultipleObjectives sobre el modelo consenso).

Uso:
    python validar_flujos.py <carpeta_flujos> <islote_consenso.mat> <modelos_x_condicion.csv> \
                             <carpeta resultados_final (medio_M199.csv, restricciones_simulacion.csv)> [salida]

Pruebas
  F1  Factibilidad: estado de cada muestra, balance de masa |S v| y respeto de limites.
  F2  Control nulo: los objetivos sin pesos (unWeighted*) dan el MISMO flujo en todas las
      muestras. Si no, las diferencias no vendrian de la expresion.
  F3  Senal: los objetivos con pesos (Weighted*GE) SI varian entre muestras.
  F4  Coherencia expresion-flujo: en cada reaccion, a mayor expresion mayor |flujo|
      (Spearman entre muestras; mediana > 0).
  F5  Concordancia entre normas: norma 1 y norma 2 ponderadas ordenan igual las reacciones
      dentro de cada muestra y separan igual a las muestras.
  F6  Senal biologica contra nulo: reacciones distintas entre T2D y ND (Mann-Whitney, FDR)
      comparadas con 200 permutaciones de las etiquetas.
  F7  Estres pareado: log2(tratado/control) del mismo donador y dia, por ruta metabolica
      (descriptivo: son 3-5 donadores por tratamiento).
  F8  Informacion contra la expresion: AUC de un clasificador T2D vs ND (logistica L2,
      validacion cruzada estratificada 5x10) con flujos y con la expresion por reaccion.
      Los flujos deben conservar buena parte de la informacion de la expresion.
"""
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import valmod_lib as V  # noqa: E402

TOL = 1e-6
RUTAS = {
    'Glucolisis': ['Glycolysis/gluconeogenesis'],
    'Ciclo de Krebs': ['Citric acid cycle'],
    'Fosforilacion oxidativa': ['Oxidative phosphorylation'],
    'Oxidacion de acidos grasos': ['Fatty acid oxidation'],
    'Sintesis de acidos grasos': ['Fatty acid synthesis'],
    'Via de las pentosas': ['Pentose phosphate pathway'],
    'Transporte mitocondrial': ['Transport, mitochondrial'],
}


def leer_flujos(carpeta):
    out = {}
    for f in sorted(os.listdir(carpeta)):
        if f.startswith('flujos_') and f.endswith('.csv'):
            out[f[len('flujos_'):-4]] = pd.read_csv(os.path.join(carpeta, f))
    return out


def fila(prueba, descripcion, valor, esperado, estado, nota=''):
    return dict(prueba=prueba, descripcion=descripcion, valor=valor, esperado=esperado, estado=estado, nota=nota)


def bh(p):
    p = np.asarray(p, float)
    n = np.sum(~np.isnan(p))
    orden = np.argsort(p)
    q = np.full_like(p, np.nan)
    acum = 1.0
    for rank, i in reversed(list(enumerate(orden, 1))):
        if np.isnan(p[i]):
            continue
        acum = min(acum, p[i] * n / rank)
        q[i] = acum
    return q


def main(carpeta, ruta_mat, ruta_etq, carpeta_val, salida=None):
    salida = salida or os.path.join(carpeta, 'validacion')
    os.makedirs(salida, exist_ok=True)
    F = leer_flujos(carpeta)
    etq = pd.read_csv(ruta_etq)
    etq = etq[etq.modelo != 'SIN MODELO'].set_index('GSM')
    res = []

    # --------------------------------------------------------------- F1 factibilidad
    mo = V.Modelo(ruta_mat)
    from prototipo_flujos import preparar          # mismo medio, secrecion y DM_atp_c_ que la simulacion
    lb, ub = preparar(mo, carpeta_val, None)
    if 'EX_hdca[e]' in mo.ri:                       # escenario 'condicion' abre palmitato
        lb[mo.ri['EX_hdca[e]']] = min(lb[mo.ri['EX_hdca[e]']], -0.1)
    for ob, df in F.items():
        df = df.set_index('Reaccion').reindex(mo.rxns)
        X = df[[c for c in df.columns if c.startswith('GSM')]].to_numpy(float)
        ok = ~np.isnan(X).any(axis=0)
        resid = np.abs(mo.S @ np.nan_to_num(X[:, ok])).max() if ok.any() else np.nan
        viol = (np.maximum(lb[:, None] - X[:, ok], 0).max() if ok.any() else np.nan,
                np.maximum(X[:, ok] - ub[:, None], 0).max() if ok.any() else np.nan)
        estado = 'PASA' if ok.all() and resid < 1e-5 and max(viol) < 1e-5 else 'FALLA'
        res.append(fila('F1', f'{ob}: muestras resueltas, max|Sv|, violacion de limites',
                        f'{ok.sum()}/{ok.size}; {resid:.1e}; {max(viol):.1e}', 'todas; <1e-5; <1e-5', estado))

    pesados = [o for o in F if o.startswith('Weighted')]
    nulos = [o for o in F if o.startswith('unWeighted')]

    def matriz(ob):
        df = F[ob].set_index('Reaccion')
        gsm = [c for c in df.columns if c.startswith('GSM')]
        return df[gsm].astype(float), df

    # --------------------------------------------------------------- F2 / F3
    for ob in nulos:
        X, _ = matriz(ob)
        sd = X.std(axis=1).max()
        res.append(fila('F2', f'{ob}: variacion maxima entre muestras (control nulo)', f'{sd:.2e}', '~0',
                        'PASA' if sd < 1e-6 else 'FALLA', 'sin pesos la expresion no entra: todas iguales'))
    for ob in pesados:
        X, _ = matriz(ob)
        var = (X.std(axis=1) > 1e-6)
        res.append(fila('F3', f'{ob}: reacciones cuyo flujo cambia entre muestras', f'{var.sum()} de {len(X)}',
                        '> 0 (cientos)', 'PASA' if var.sum() > 50 else 'FALLA'))

    # --------------------------------------------------------------- F4 coherencia
    ex_path = os.path.join(carpeta, 'expresionRxns.csv')
    coh = []
    if os.path.exists(ex_path):
        E = pd.read_csv(ex_path).set_index('Reaccion')
        for ob in pesados:
            X, _ = matriz(ob)
            Ee = E.reindex(X.index)[X.columns].astype(float)
            rhos = []
            for r in X.index:
                v = np.abs(X.loc[r].to_numpy())
                e = Ee.loc[r].to_numpy()
                m = ~np.isnan(e) & ~np.isnan(v)
                if m.sum() >= 20 and np.std(v[m]) > 1e-9 and np.std(e[m]) > 0:
                    rhos.append(stats.spearmanr(e[m], v[m])[0])
            rhos = np.array(rhos)
            coh.append(pd.DataFrame({'objetivo': ob, 'rho': rhos}))
            med_rho = np.nanmedian(rhos) if rhos.size else np.nan
            res.append(fila('F4', f'{ob}: Spearman expresion vs |flujo| por reaccion (mediana; % > 0)',
                            f'{med_rho:.2f}; {100 * np.mean(rhos > 0):.0f} % de {rhos.size}', 'mediana > 0',
                            'PASA' if med_rho > 0 else 'FALLA'))
    if coh:
        pd.concat(coh).to_csv(os.path.join(salida, 'coherencia_expresion_flujo.csv'), index=False)

    # --------------------------------------------------------------- F5 normas
    if len(pesados) >= 2:
        A, _ = matriz(pesados[0])
        B, _ = matriz(pesados[1])
        comun = A.columns.intersection(B.columns)
        dentro = [stats.spearmanr(np.abs(A[c]), np.abs(B[c]))[0] for c in comun]
        from scipy.spatial.distance import pdist
        da, db = pdist(A[comun].T.values), pdist(B[comun].T.values)
        mant = stats.spearmanr(da, db)[0]
        res.append(fila('F5', f'Concordancia {pesados[0]} vs {pesados[1]}: dentro de muestra (mediana); '
                              'entre muestras (distancias)', f'{np.nanmedian(dentro):.2f}; {mant:.2f}', '> 0.5',
                        'PASA' if np.nanmedian(dentro) > 0.5 and mant > 0.5 else 'AVISO'))

    # --------------------------------------------------------------- F6 T2D vs ND
    don = etq[etq.estudio == 'donadores_T2D_vs_ND']
    rng = np.random.default_rng(0)
    for ob in pesados:
        X, df = matriz(ob)
        cols = [c for c in X.columns if c in don.index]
        y = don.loc[cols, 'diagnostico'].to_numpy()
        Xs = X[cols]
        Xs = Xs[Xs.std(axis=1) > 1e-9]

        def n_signif(etiq):
            a, b = Xs.loc[:, etiq == 'T2D'].to_numpy(), Xs.loc[:, etiq == 'ND'].to_numpy()
            p = np.array([stats.mannwhitneyu(a[i], b[i]).pvalue for i in range(len(Xs))])
            return p, int((bh(p) < 0.05).sum())

        p, n_real = n_signif(y)
        nulos_n = [n_signif(rng.permutation(y))[1] for _ in range(200)]
        p_emp = (1 + sum(n >= n_real for n in nulos_n)) / 201
        tabla = pd.DataFrame({'Reaccion': Xs.index, 'Nombre': df.loc[Xs.index, 'Nombre'],
                              'Subsistema': df.loc[Xs.index, 'Subsistema'],
                              'mediana_T2D': Xs.loc[:, y == 'T2D'].median(axis=1).values,
                              'mediana_ND': Xs.loc[:, y == 'ND'].median(axis=1).values,
                              'p': p, 'q': bh(p)}).sort_values('p')
        tabla.to_csv(os.path.join(salida, f'T2D_vs_ND_{ob}.csv'), index=False)
        res.append(fila('F6', f'{ob}: reacciones distintas T2D vs ND (FDR<0.05) vs 200 permutaciones',
                        f'{n_real} (nulo: mediana {np.median(nulos_n):.0f}, p={p_emp:.3f})', 'mas que el nulo',
                        'PASA' if p_emp < 0.05 else 'AVISO', f'{len(cols)} muestras; {len(Xs)} reacciones variables'))

    # --------------------------------------------------------------- F7 estres pareado
    est = etq[etq.estudio == 'estres_in_vitro']
    filas = []
    for ob in pesados:
        X, df = matriz(ob)
        ss = df['Subsistema'].fillna('')
        for (donador, dia), g in est.groupby(['donador', 'dia']):
            ctl = g[g.condicion == 'control'].index.intersection(X.columns)
            trt = g[g.condicion != 'control']
            if len(ctl) == 0 or len(trt) == 0:
                continue
            for gsm, cond in zip(trt.index, trt.condicion):
                if gsm not in X.columns:
                    continue
                for ruta, subs in RUTAS.items():
                    m = ss.isin(subs).values
                    t = np.abs(X.loc[m, gsm]).sum()
                    c = np.abs(X.loc[m, ctl[0]]).sum()
                    if c > 1e-12 and t > 1e-12:
                        filas.append(dict(objetivo=ob, donador=donador, dia=dia, tratamiento=cond, ruta=ruta,
                                          log2_trat_vs_ctl=np.log2(t / c)))
    if filas:
        P = pd.DataFrame(filas)
        P.to_csv(os.path.join(salida, 'estres_pareado_por_ruta.csv'), index=False)
        R = P.groupby(['objetivo', 'tratamiento', 'dia', 'ruta']).log2_trat_vs_ctl.agg(['median', 'count']).reset_index()
        R.to_csv(os.path.join(salida, 'estres_pareado_resumen.csv'), index=False)
        res.append(fila('F7', 'Estres pareado por ruta (log2 tratado/control del mismo donador y dia)',
                        f'{len(P)} comparaciones', 'descriptivo', 'INFO', 'ver estres_pareado_resumen.csv'))

    # --------------------------------------------------------------- F8 flujo vs expresion
    try:
        from sklearn.linear_model import LogisticRegression
        from sklearn.pipeline import make_pipeline
        from sklearn.preprocessing import StandardScaler
        from sklearn.model_selection import StratifiedKFold, cross_val_score
        ydon = (don.diagnostico == 'T2D').astype(int)

        def auc(X):
            X = X.loc[:, X.notna().all(axis=0)]
            X = X[X.std(axis=1) > 1e-9]
            yy = ydon[X.columns].values
            clf = make_pipeline(StandardScaler(), LogisticRegression(C=0.05, max_iter=5000, class_weight='balanced'))
            s = [cross_val_score(clf, X.T.values, yy, cv=StratifiedKFold(5, shuffle=True, random_state=r),
                                 scoring='roc_auc').mean() for r in range(10)]
            return np.mean(s), np.std(s), X.shape

        aucs = []
        if os.path.exists(ex_path):
            Ex = pd.read_csv(ex_path).set_index('Reaccion')
            Ex = np.log2(Ex[[c for c in ydon.index if c in Ex.columns]].astype(float).dropna(how='any') + 1)
            m, sd, sh = auc(Ex)
            aucs.append(dict(datos='expresion por reaccion', auc=m, sd=sd, muestras=sh[1], variables=sh[0]))
        for ob in pesados:
            X, _ = matriz(ob)
            m, sd, sh = auc(X[[c for c in ydon.index if c in X.columns]])
            aucs.append(dict(datos=ob, auc=m, sd=sd, muestras=sh[1], variables=sh[0]))
        A = pd.DataFrame(aucs)
        A.to_csv(os.path.join(salida, 'auc_T2D_vs_ND.csv'), index=False)
        ref = A.loc[A.datos == 'expresion por reaccion', 'auc']
        for r in A[A.datos != 'expresion por reaccion'].itertuples():
            frac = r.auc / ref.iloc[0] if len(ref) else np.nan
            res.append(fila('F8', f'{r.datos}: AUC T2D vs ND (expresion: {ref.iloc[0]:.2f})' if len(ref) else f'{r.datos}: AUC',
                            f'{r.auc:.2f} +/- {r.sd:.2f}', '>= 0.7 y cerca de la expresion',
                            'PASA' if r.auc >= 0.7 else 'AVISO', f'{r.variables} reacciones variables'))
    except ImportError:
        res.append(fila('F8', 'AUC flujo vs expresion', 'sin scikit-learn', '', 'OMITIDA'))

    tabla = pd.DataFrame(res)
    tabla.to_csv(os.path.join(salida, 'validacion_flujos.csv'), index=False)
    return tabla


if __name__ == '__main__':
    if len(sys.argv) < 5:
        print(__doc__)
        sys.exit(1)
    t = main(*sys.argv[1:6])
    pd.set_option('display.width', 220, 'display.max_colwidth', 90)
    print(t[['prueba', 'estado', 'valor', 'descripcion']].to_string(index=False))
