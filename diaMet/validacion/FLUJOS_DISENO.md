# Flujos por muestra sobre el modelo consenso: diseño y validación

Fecha: 17-dic-2026. Modelo: `resultados/modeloConsenso/islote_consenso.mat` (validado el 17-dic).

## Cómo se calculan

Script: `diaMet/matlab/flujos_consenso.m`, que usa `modelMultipleObjectives`. Todas las muestras comparten:
- la misma red (el modelo consenso);
- el mismo medio M199;
- las mismas restricciones (`aplicarRestriccionesSimulacion.m`).

Lo único que cambia de una muestra a otra es `model.expressionRxns`, calculado con `mapExpressionToReactions` desde su RNA-seq. De ahí salen los pesos de las normas 1 y 2 con la fórmula de `german.m`: penalización = −(log e − max log e); las reacciones sin dato reciben la media y los intercambios, 0.

Restricciones comunes:

| Restricción | Valor | Por qué |
|---|---|---|
| Captación | solo los 53 componentes de M199 | medio de cultivo de los islotes |
| Glucosa | `EX_glc_D[e]` = −1 | unidad de referencia: todo flujo queda "por glucosa" |
| Lactato | 0 ≤ `EX_lac_L[e]` ≤ 0.1 | célula β: LDHA y MCT1 prohibidos |
| Insulina | 0.0005 ≤ `EX_inshex[e]` ≤ 0.05 | de la bibliómica |
| **Secreción** | solo CO₂, HCO₃⁻, H₂O, H⁺, NH₄⁺, urea, Pi, SO₄²⁻, O₂, lactato, insulina y péptido C (`secrecion_permitida.csv`) | **nueva**; ver abajo |
| **Demanda de ATP** | `DM_atp_c_` ≥ fracción × ATP máximo (principal 0.5) | **nueva**; ver abajo |

**Por qué cerrar la secreción.** En el prototipo, sin esta restricción, la norma mínima **no oxida la glucosa**:
- la convierte en D-lactato (vía metilglioxal) y otros productos que salen sin tope;
- PDH, el ciclo de Krebs y la ATP sintasa quedan en 0.

Con la secreción cerrada, la glucosa sale como CO₂, PDH y el ciclo de Krebs se activan, y sin demanda de ATP la piruvato carboxilasa lleva ~45 % del piruvato mitocondrial (0.53 PC contra 0.65 PDH). Eso coincide con lo descrito en célula β.

**Por qué una demanda de ATP.** Sin ella, el flujo mínimo solo "se deshace" de la glucosa. La demanda obliga a acoplar la oxidación a la síntesis de ATP, como en la secreción de insulina estimulada por glucosa. La fracción no se conoce, así que se usan 0.5 como principal y 0 y 0.8 como sensibilidad.

## Formas de generar flujos (escenarios)

| Escenario | Qué cambia | Para qué |
|---|---|---|
| **A. Principal** | Weighted2normGE, ATP 50 % | flujos para la IA y la tesis |
| B. Sensibilidad energética | ATP 0 % y 80 % | que las conclusiones no dependan de la demanda de ATP |
| C. Norma 1 | Weighted1normGE | contraste: soluciones de vértice, menos información |
| D. Control nulo | unWeighted1norm / unWeighted2norm | demuestra que las diferencias vienen de la expresión |
| E. Condición | `escenario = 'condicion'`: palmitato disponible (0.1) solo en muestras P y P+G | sensibilidad para el estudio de estrés |

Otras opciones posibles, no implementadas:
- **Límites desde la expresión (tipo E-Flux):** el ub de cada reacción proporcional a su expresión. Aumenta las diferencias entre muestras, pero ya no usa `modelMultipleObjectives`.
- **Pesos más fuertes:** penalización elevada a una potencia k > 1. Sirve para ver cómo crece la señal con la fuerza de los pesos.
- **Muestreo uniforme (CHRR) del espacio de soluciones de cada muestra:** da distribuciones en vez de un punto, pero es muy costoso para 129 muestras.

## Validación

Script: `diaMet/python/validar_flujos.py`.
```bash
python validar_flujos.py <carpeta_flujos> <islote_consenso.mat> <modelos_x_condicion.csv> <validacion/resultados_final>
```

| Prueba | Qué demuestra |
|---|---|
| F1 | cada solución cumple S v = 0 y los límites |
| F2 | sin pesos, todas las muestras dan el mismo flujo (control nulo) |
| F3 | con pesos, los flujos cambian entre muestras |
| F4 | a mayor expresión de una reacción, mayor flujo (Spearman > 0) |
| F5 | concordancia entre norma 1 y norma 2 |
| F6 | reacciones distintas T2D vs ND contra 200 permutaciones de etiquetas |
| F7 | estrés pareado: tratado vs control del mismo donador y día, por ruta |
| F8 | AUC T2D vs ND con flujos contra la AUC con la expresión |

## Resultados del prototipo en Python

Prototipo: `diaMet/python/prototipo_flujos.py`. Usa normas 1 y 2 ponderadas con HiGHS y Clarabel, con las mismas restricciones. No sustituye a `modelMultipleObjectives`: es un control independiente para comprobar la validación.

Las pruebas F1–F4 pasan en los 3 escenarios. Única excepción: con ATP 0 %, 2 de 129 muestras no resolvieron en norma 2 con Clarabel, lo que se espera resolver con Gurobi.

Con la norma 2, unas 1100 reacciones varían entre muestras; con la norma 1, solo 150–300.

**T2D vs ND** (84 muestras: 26 T2D, 58 ND):

| Datos | Variables | Reacciones o genes FDR < 0.05 | AUC (CV 5×10) |
|---|---|---|---|
| Expresión, todos los genes (TPM > 1) | 12 535 | 0 | 0.87 ± 0.02 |
| Expresión por reacción (modelo) | 2551 | 7 | 0.86 ± 0.02 |
| Flujo Weighted2normGE, ATP 0 % | 1167 | 0 | 0.80 ± 0.03 |
| **Flujo Weighted2normGE, ATP 50 %** | 1086 | 0 | **0.78 ± 0.04** |
| Flujo Weighted2normGE, ATP 80 % | 1159 | 0 | 0.71 ± 0.03 |
| Flujo Weighted1normGE, ATP 0 / 50 / 80 % | 146–272 | 0 | 0.70 / 0.56 / 0.66 |

**Lectura:**
1. **Ni siquiera la expresión** tiene genes individuales significativos T2D vs ND. Es esperable con 26 T2D en islote completo. La diferencia es multivariada y débil. Por eso F6 (reacción por reacción) sale vacía también con los flujos, y **no es un fallo de los flujos**.
2. **La norma 2 conserva casi toda la información de la expresión** (AUC 0.78–0.80 contra 0.86) con la mitad de variables, y en un espacio interpretable: reacciones y rutas. **La norma 1 pierde mucha** (0.56–0.70). Por eso la principal es Weighted2normGE.
3. **A más demanda de ATP, menos información** (0.80 → 0.78 → 0.71): la red se vuelve más rígida.

**Cuidado con la AUC de la expresión (0.87):** puede incluir efectos de lote. Antes de interpretarla, hay que revisar si las muestras T2D y ND se secuenciaron en tandas distintas.

## Siguiente paso

1. Correr `flujos_consenso.m` con `fraccionATP = 0.5`, y después con 0 y 0.8.
2. Correr `validar_flujos.py` sobre cada carpeta.
3. Usar `flujos_Weighted2normGE.csv` (ATP 50 %) como matriz de entrada para la IA.
