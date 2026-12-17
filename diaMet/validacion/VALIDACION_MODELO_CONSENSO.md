# Validación del modelo consenso de islote pancreático

Modelo: `resultados/modeloConsenso/islote_consenso.mat` (generado el 9-dic-2026 con `diaMet/matlab/modeloConsenso.m`).
Tiene 4574 reacciones, 2808 metabolitos y 1776 genes.
Código de la validación: `diaMet/python/validar_modelo_consenso.py` + `diaMet/python/valmod_lib.py`. Solo usa numpy, scipy (HiGHS), pandas y openpyxl, sin COBRApy ni MATLAB.

```bash
python validar_modelo_consenso.py islote_consenso.mat bibliomicData_pancreas.xlsx salida/
```

## Veredicto

**El modelo tal como salió de XomicsToModel no se puede usar.** Genera 200 unidades de ATP sin ningún nutriente, y en un medio de cultivo definido no puede secretar insulina.

**Con tres correcciones el modelo pasa todas las pruebas de integridad, termodinámica, bioenergética y fisiología de célula β**, salvo dos limitaciones conocidas de FBA que quedan documentadas. Las correcciones:
- una restricción de direccionalidad: `DCMPtm`;
- un intercambio que faltaba: `EX_arg_L[e]`;
- una reacción prohibida que quedó: `PEPCK`.

Las tres ya están en `datos/bibliomicData_pancreas_v2.xlsx`, así que el siguiente paso es **regenerar el modelo con la bibliómica v2 y volver a correr este script**. Además, el script de flujos debe cerrar el medio y aplicar dos restricciones de simulación; lo hace `aplicarRestriccionesSimulacion.m`.

## Resultados

"Parches" = las correcciones de la bibliómica v2 simuladas en Python sobre el modelo actual, antes de regenerarlo.

| Prueba | Qué mide | Resultado | Esperado | Estado |
|---|---|---|---|---|
| B1 (original) | ATP sin nutrientes | **200** | 0 | FALLA |
| B2 (original) | Cofactores sin nutrientes | GTP 200; acetil-CoA 142.9 | ninguno | FALLA |
| B3 (original) | Metabolitos secretables sin nutrientes | 1 (`EX_ppi[e]`) | 0 | FALLA |
| A1 | Reacciones críticas de célula β | 20/20 | todas | PASA |
| A2 | Reacciones internas desbalanceadas | 102 de 3870 (2.6 %) | < 5 % | PASA |
| A3 | Reacciones catalizadas solo por genes prohibidos | 1 (`PEPCK`) → 0 con parches | 0 | PASA con parches |
| B1 | ATP sin nutrientes, con `DCMPtm` irreversible | 0 | 0 | PASA |
| B2 | Cofactores sin nutrientes | ninguno | ninguno | PASA |
| B3 | Metabolitos secretables sin nutrientes | 0 | 0 | PASA |
| C1 | ATP máximo por glucosa con O₂ | 26.0 | 26–32 | PASA |
| C2 | ATP máximo por glucosa sin O₂ | 2.29 | ~2 | PASA |
| C3 | ATP máximo por palmitato con O₂ | 89.0 | 80–106 | PASA |
| C4 | ATP vs glucosa (0–1) | pendiente 26.0, R² = 1.0000 | lineal | PASA |
| D1 | Secreción de insulina en medio tipo M199 | no factible → 0.0007 con parches | ≥ 0.0005 | PASA con parches |
| D2 | Quitar un aminoácido esencial | His, Ile, Leu, Lys, Phe, Thr, Val: imposible; Met, Trp: posible | igual | PASA con parches |
| D3 | Lactato máximo por glucosa | 2.54 lac/glc (con ATP ≥ 90 %: 0.29) | < 0.2 | FALLA → se corrige con restricción de simulación (F1) |
| D4 | Piruvato carboxilasa con glucosa = 1 | 0–43.6 (con ATP ≥ 90 %: 0–4.39) | > 0.3 | PASA |
| D5 | Enzima málica citosólica (ME2) | 0–35.0 | > 0 | PASA |
| D6 | Lanzadera de glicerol-fosfato (G3PD2m) | 0–16.8 | > 0 | PASA |
| D7 | ATP sin glucocinasa (HEX4 = 0) | 35.12 vs 35.12 | debe caer | AVISO (limitación de FBA) |
| D8 | Knockouts | INS: infactible; MPC1: ATP 32.89; GCK, PC, PDHA1: sin cambio (35.12) | — | AVISO (ver discusión) |
| F1 | Escenario final: M199 + glucosa = 1 + lactato ≤ 0.1 + insulina | factible; ATP máx 35.12; lactato 0–0.1; PC 0–43.6; PDH 0–2.67; G3PD2m 0–16.8 | factible | PASA |
| E1 | Reacciones bloqueadas en M199 (FVA de las 4574) | 932 (20.4 %) | < 20 % | AVISO |

Archivos generados en `diaMet/validacion/resultados/`:
- `validacion_resultados.csv`
- `restricciones_propuestas.csv`
- `restricciones_simulacion.csv`
- `medio_M199.csv`
- `reacciones_bloqueadas_M199.csv`
- `reacciones_desbalanceadas.csv`
- `curva_atp_glucosa.json`
- `parches_simulados.txt`

## Discusión del panel

Cuatro revisores leen los resultados: **Bioquímica** (termodinámica y balance), **Fisiología β** (biología de la célula β), **Modelado** (restricciones y COBRA) y **Estadística** (uso posterior en la IA).

**Sobre el ATP gratis (B1).**
- **Modelado.** Es el hallazgo más grave. El modelo produce 200 ATP con todas las captaciones cerradas, y además GTP y acetil-CoA. Cualquier flujo calculado con él está contaminado, porque la norma 2 puede "pagar" demandas con ese ciclo.
- **Bioquímica.** El script encontró el ciclo mínimo: la dCMP-cinasa mitocondrial corriendo al revés (`DCK1m`, dCMP + ADP → dCyt + ATP), la desoxicitidina-cinasa citosólica hacia adelante (`r0377`) y el transporte de dCMP de mitocondria a citosol (`DCMPtm`) corriendo al revés. Juntos mueven protones del citosol a la matriz sin pasar por la cadena respiratoria, y la ATP sintasa los convierte en ATP. `DCMPtm` tiene en el propio modelo una estimación termodinámica de Recon3D (`lb_reconThermo = 0`) que lo marca irreversible, pero XomicsToModel lo dejó reversible. Basta con cerrarlo: con esa sola restricción, B1, B2 y B3 pasan.
- **Modelado.** Ojo: no se puede aplicar la termodinámica de Recon3D completa. Lo probamos: 882 reacciones tienen dirección distinta, y al aplicarlas todas el ATP por glucosa cae a 1.2 e incluso marca la glucocinasa como solo reversa. Por eso el script rompe los ciclos **uno por uno** y solo cuando la estimación termodinámica confirma la dirección. Hoy fue una restricción; si al regenerar aparecen más ciclos, el script las propone solo.

**Sobre la bioenergética (C1–C4).**
- **Bioquímica.** 26 ATP por glucosa es razonable con una ATP sintasa de 4 H⁺/ATP. El valor de libro (~30–32) supone que el NADH glucolítico entra por la lanzadera malato-aspartato. La célula β usa mucho la de glicerol-fosfato (GPD2), que rinde menos. Sin O₂ da 2.29 (glucólisis), y el palmitato da 89, debajo del teórico (~106) pero dentro de lo esperable.
- **Fisiología β.** Que el ATP crezca linealmente con la glucosa es lo mínimo que necesitamos: la secreción de insulina depende del cociente ATP/ADP que genera la oxidación de la glucosa.

**Sobre la insulina (D1, D2).**
- **Fisiología β.** En medio definido el modelo no podía secretar insulina. Con el script encontramos por qué: la reacción `INSsyn` consume arginina y el modelo no tiene intercambio de arginina; los transportadores sí están. El M199 contiene arginina, así que se agrega `EX_arg_L[e]`. Con eso la secreción es factible.
- **Fisiología β.** La prueba D2 me parece la más convincente para la tesis. Si se quita His, Ile, Leu, Lys, Phe, Thr o Val, la insulina se vuelve imposible. Si se quita Met o Trp, sigue siendo posible, porque la proinsulina humana no contiene Met ni Trp en su forma madura. Es una predicción que el modelo no "sabía" y la acierta.

**Sobre el lactato (D3).**
- **Fisiología β.** La célula β tiene LDHA y MCT1 prohibidos y libera muy poco lactato. El modelo, en cambio, puede sacar hasta 2.54 lactatos por glucosa (más de 2 porque también hay aminoácidos en el medio). El lactato sale por transportadores inespecíficos (`HMR_9622`, intercambio urato/lactato, y antiportadores de prostaglandinas) y la LDH la sigue catalizando LDHB.
- **Modelado.** No conviene quitar esos transportadores en la bibliómica, porque son genes de otros procesos. Lo correcto es una restricción de simulación: lactato ≤ 10 % del carbono de la glucosa (≤ 0.1 con glucosa = 1). Con eso F1 pasa. Va en `restricciones_simulacion.csv`, no en la bibliómica, porque depende de la escala.
- **Estadística.** El 10 % es una cota de literatura, no una medición de estas muestras. Que se reporte como supuesto y que se pruebe la sensibilidad (5 % y 20 %) en la tesis.

**Sobre la glucocinasa (D7, D8).**
- **Fisiología β.** Esperaba que sin glucocinasa cayera la utilización de glucosa. No cae.
- **Modelado.** No es un error de la curación, es una limitación de FBA. En Recon3D la glucocinasa y las hexocinasas I–III catalizan exactamente las mismas reacciones (`HEX1`, `HEX4`, `r0354`, `r0355`); lo que hace especial a GCK es su Km (~8 mM) y que no la inhibe la G6P, y eso no es estequiometría. Quitar `HEX1` no ayuda, porque la glucosa entra igual por `r0355` (con dATP). La forma correcta de que la expresión de GCK importe es la que ya usamos: los pesos de expresión de la norma 2. Se documenta como limitación.
- **Bioquímica.** Lo mismo pasa con PC y PDHA1 en D8. Con el objetivo "máximo ATP" el óptimo no necesita PC. Que el knockout de MPC1 sí baje el ATP (35.12 → 32.89) es buena señal: la entrada de piruvato a la mitocondria está bien modelada.

**Sobre las reacciones bloqueadas (E1).**
- **Modelado.** 20.4 % bloqueadas en M199 está en el límite. Casi todas son esteroides, xenobióticos y glicolípidos heredados de Recon3D que no reciben sustrato del medio. No afectan el metabolismo central.
- **Estadística.** Para la IA es irrelevante: esas reacciones tendrán flujo cero en todas las muestras, y las quitamos por varianza cero.

**Lo que el panel deja abierto.**
1. **Medio cuantitativo.** Las cotas del M199 son relativas (aminoácidos 0.05 y vitaminas 0.01 por glucosa = 1); son una elección de modelado. Si en Marselli 2020 está la composición y la tasa de captación de glucosa, se pueden pasar a µmol/gDW/h.
2. **Islote ≠ célula β.** El RNA-seq es de islote completo (α, δ, ductal, acinar). La curación β prevalece (`curationOverOmics = true`), pero hay que decirlo en limitaciones.
3. **Medio en la generación del modelo.** Se podría cerrar ya en XomicsToModel (`closeUptakes = true` con hoja `mediaData`). No lo hicimos todavía porque cambia mucho la extracción. Primero hay que regenerar con la v2 tal cual.

## Restricciones y cambios documentados

**En la bibliómica** (`datos/bibliomicData_pancreas_v2.xlsx`, `curationStatus = v2 (validacion dic-2026)`):

| Hoja | Reacción | Cambio | Por qué |
|---|---|---|---|
| rxns2constrain | `DCMPtm` | lb = 0, ub = 1000 | rompe el ciclo de ATP gratis (B1) |
| activeReactions + essentialAA | `EX_arg_L[e]` | agregar | la insulina necesita arginina (D1) |
| rxns2remove | `PEPCK` | quitar | solo la cataliza PCK1, gen prohibido (A3) |
| activeReactions | `EX_hdca[e]` | agregar (10-dic) | se perdió al regenerar; sin él no se pueden simular P y P+G (C3) |
| activeReactions | `EX_glc_D[e]`, `HEX4`, `EX_o2[e]`, `O2t`, `O2tm`, `EX_co2[e]`, `CO2t`, `CO2tm`, `HCO3Em` | agregar | antes las agregaba `modeloConsenso.m`; ahora la bibliómica es autosuficiente |

**En la simulación de flujos** (`restricciones_simulacion.csv`, `medio_M199.csv`, aplicadas con `aplicarRestriccionesSimulacion.m`):
- se cierran todas las captaciones excepto los 53 componentes del medio M199;
- `EX_glc_D[e]` = −1, la unidad de referencia;
- `EX_lac_L[e]` entre 0 y 0.1;
- `EX_inshex[e]` entre 0.0005 y 0.05.

## Siguiente paso

1. Correr `modeloConsenso.m`, que ya apunta a `bibliomicData_pancreas_v2.xlsx`.
2. Correr `python validar_modelo_consenso.py` sobre el modelo nuevo. **Criterio de aceptación:** B1, B2, B3, C1–C4, D1, D2 y F1 en PASA **sin parches**.
3. Calcular los flujos por muestra con `aplicarRestriccionesSimulacion.m` antes de la norma 2 ponderada.

Referencias citadas en la bibliómica v2:
- Matschinsky FM, *Diabetes* 1996;45:223–241.
- Rorsman P & Ashcroft FM, *Physiol Rev* 2018;98:117–214.
- MacDonald MJ, *J Biol Chem* 1995;270:20051–20058.
- Pullen TJ et al., *Islets* 2010;2:89–95.

## Validación del modelo regenerado con la bibliómica v2 (10-dic-2026)

El modelo regenerado tiene 4692 reacciones, 2869 metabolitos y 1784 genes. Resultados en `validacion/resultados_v2/`.

**Ya pasan sin ningún parche:**
- B1–B3: ATP, cofactores y metabolitos sin nutrientes = 0.
- A3: no queda ninguna reacción catalizada solo por genes prohibidos.
- C1: 26.4 ATP por glucosa con O₂.
- C2: 2.86 ATP por glucosa sin O₂.
- D1: secreción de insulina en M199 (0.0007).
- D2: aminoácidos esenciales, con Met y Trp dispensables.
- F1: escenario final (ATP 37.38; lactato 0–0.1).
- `romper_ciclos_atp` no encontró ningún ciclo nuevo.

**Falla nueva: C3, ATP por palmitato = 0.** El intercambio `EX_hdca[e]` se perdió al regenerar. La β-oxidación sí está: `C160CPT1`, `C160CPT2`, `FAOXC16080m`. Simulando el intercambio en Python:
- el palmitato da 89.6 ATP;
- no aparece ATP gratis;
- el escenario M199 + palmitato 0.1 es factible (ATP 46.34).

Se agregó `EX_hdca[e]` a `activeReactions` de la v2 y a las reacciones críticas de A1. **Hay que regenerar una vez más.**

**Sigue igual:**
- D3: el lactato se controla con la restricción de simulación.
- D7: limitación de FBA, documentada.
- D8: el knockout de MPC1 ya no baja el ATP (37.38 en todos). Con aminoácidos en el medio hay rutas alternas de carbono a la mitocondria. No cambia el uso del modelo.
- `HCO3Em` no quedó en el modelo aunque está en el núcleo, pero PC sigue teniendo flujo posible (D4: 0–46.4).

## Validación del modelo regenerado con palmitato (11-dic-2026)

El modelo tiene 4487 reacciones, 2763 metabolitos y 1777 genes. Resultados en `validacion/resultados_v3/`.

**Pasan sin parches:**
- A1–A3, incluido `EX_hdca[e]`.
- B1–B3.
- C1: 26.0 ATP por glucosa con O₂.
- C2: 2.29 ATP por glucosa sin O₂.
- C3: **88.0 ATP por palmitato** (corregido).
- C4, D1, D4–D6 y F1.
- No hay ciclos nuevos de ATP gratis.

**Falla D2:** al quitar la metionina, la insulina se vuelve imposible. El modelo perdió los intercambios de **cisteína** (`EX_cys_L[e]`) y **glicina** (`EX_gly[e]`). Sin cisteína externa, las 6 cisteínas de la insulina salen de la metionina por transulfuración (`METAT` → `CYSTS` → `CYSTGL`). La bioquímica es correcta; el problema es el medio.

Con los dos intercambios simulados, D2 pasa: sin Met o Trp la insulina sigue siendo posible, y F1 da ATP 35.24.

**Corrección definitiva.** Es la tercera vez que XomicsToModel elimina un intercambio del medio: arginina, palmitato, y ahora cisteína y glicina. Por eso se agregaron a `activeReactions` los **50 intercambios del medio M199** de una vez (tipo `Culture medium (M199)`). El script ahora simula cualquier intercambio del medio faltante y lo reporta en `parches_simulados.txt`.

**Criterio para cerrar:** regenerar una vez más y verificar que `parches_simulados.txt` salga vacío y que D2 pase sin parches.

## Modelo consenso FINAL (17-dic-2026): APROBADO

Generado con la bibliómica v2, que incluye los 50 intercambios del medio M199. Tiene 4420 reacciones, 2711 metabolitos y 1778 genes. Resultados en `validacion/resultados_final/`.

**Sin ningún parche y sin restricciones nuevas** (`parches_simulados.txt` y `restricciones_propuestas.csv` vacíos), pasa todo el criterio de aceptación:
- B1–B3: nada gratis.
- A1–A3: incluye las 22 reacciones críticas.
- C1: 26.4 ATP por glucosa con O₂.
- C2: 2.86 ATP por glucosa sin O₂.
- C3: 88.8 ATP por palmitato.
- C4: lineal.
- D1: insulina factible.
- D2: los 7 esenciales de la insulina son necesarios; Met y Trp son dispensables.
- D4–D6: PC, enzima málica y lanzadera de glicerol-P con flujo posible.
- F1: escenario final (M199 + glucosa = 1 + lactato ≤ 0.1 + insulina) factible, con ATP 35.13.

**Pendientes documentados, sin acción:**
- **D3, lactato:** se controla con la restricción de simulación.
- **D7, glucocinasa:** limitación de FBA.
- **D8, knockouts:** con aminoácidos en el medio no cambian el ATP máximo.
- **E1, reacciones bloqueadas:** 919 de 4420 (20.8 %); son esteroides, xenobióticos y glicolípidos sin sustrato en el medio.

Este es el modelo para calcular los flujos por muestra.
