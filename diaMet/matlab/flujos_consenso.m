% flujos_consenso.m
% Flujos por muestra sobre el MODELO CONSENSO con modelMultipleObjectives.
% Todas las muestras usan la misma red y las mismas restricciones; lo unico que cambia
% es la expresion de los genes (model.expressionRxns -> pesos de las normas 1 y 2).
%
% Entradas (MCBCI_DiaMED):
%   resultados/modeloConsenso/islote_consenso.mat         modelo validado (17-dic-2026)
%   resultados/transcriptomicData/GSM*.txt                expresion por muestra (genes,expVal; Entrez, TPM)
%   resultados/modelosFluxMed/modelos_x_condicion.csv     etiqueta de cada muestra
% Entradas (repo diaMet):
%   validacion/resultados_final/medio_M199.csv, restricciones_simulacion.csv, secrecion_permitida.csv
%
% Salidas (resultados/flujosConsenso/<escenario>_atpXX/):
%   flujos_<objetivo>.csv   reacciones x muestras (Reaccion, Nombre, Subsistema, GSM...)
%   expresionRxns.csv       expresion por reaccion y muestra (para validar coherencia)
%   resumen.csv             estado de cada muestra y objetivo
%   flujos.mat              todo lo anterior en MATLAB
% Despues correr: python diaMet/python/validar_flujos.py (ver instrucciones al final)
%
% Requiere COBRA Toolbox con modelMultipleObjectives y un solver LP/QP (Gurobi).

%% 0. Configuracion
clear
initCobraToolbox(false)
changeCobraSolver('gurobi', 'all');

projectDir = uigetdir(pwd, 'Selecciona la carpeta MCBCI_DiaMED');
repoDir    = uigetdir(pwd, 'Selecciona la carpeta diaMet del repo GIMIpapers');
if isequal(projectDir, 0) || isequal(repoDir, 0), error('No se selecciono carpeta.'), end

% Objetivos de modelMultipleObjectives. PRINCIPAL: Weighted2normGE (la norma 2 reparte el
% flujo de forma gradual segun la expresion; en el prototipo conserva casi toda la informacion
% de la expresion). Weighted1normGE da soluciones de vertice (pocas reacciones cambian).
% Los "unWeighted" son el CONTROL NULO:
% dan el mismo flujo en todas las muestras (la expresion no entra), y sirven para
% demostrar que las diferencias entre muestras vienen de la expresion.
objetivos = {'unWeighted1norm', 'Weighted1normGE', 'unWeighted2norm', 'Weighted2normGE'};

% Escenario:
%   'expresion' -> mismas restricciones para todas las muestras (lo principal de la tesis)
%   'condicion' -> ademas abre la captacion de palmitato en las muestras tratadas con
%                  palmitato (P y P+G). Sirve como analisis de sensibilidad.
escenario = 'expresion';
captacionPalmitato = 0.1;   % relativa a glucosa = 1 (eleccion de modelado: 0.5 mM palm vs 5.5 mM glc)

% Demanda de ATP (DM_atp_c_) como fraccion del ATP maximo con glucosa = 1.
% Principal: 0.5. Sensibilidad: correr tambien con 0 y 0.8 (cambia la carpeta de salida).
fraccionATP = 0.5;

% true: calcula expressionRxns1norm/2norm aqui con la formula de german.m
% (penalizacion = -(log(expr) - max(log(expr))); sin dato -> media; intercambios -> 0).
% false: deja que modelMultipleObjectives los derive de model.expressionRxns.
pesosExplicitos = true;

modeloFile  = fullfile(projectDir, 'resultados', 'modeloConsenso', 'islote_consenso.mat');
exprDir     = fullfile(projectDir, 'resultados', 'transcriptomicData');
etiquetas   = readtable(fullfile(projectDir, 'resultados', 'modelosFluxMed', 'modelos_x_condicion.csv'), ...
    'Delimiter', ',', 'ReadVariableNames', true, 'VariableNamingRule', 'preserve', 'TextType', 'string');
carpetaVal  = fullfile(repoDir, 'validacion', 'resultados_final');
outDir      = fullfile(projectDir, 'resultados', 'flujosConsenso', sprintf('%s_atp%02d', escenario, round(100 * fraccionATP)));
if ~exist(outDir, 'dir'), mkdir(outDir); end

%% 1. Modelo consenso + medio M199 + secrecion cerrada + restricciones + demanda de ATP
S = load(modeloFile, 'model');
[modelBase, atpMax] = aplicarRestriccionesSimulacion(S.model, carpetaVal, fraccionATP);
fprintf('ATP maximo con glucosa = 1: %.2f; demanda fijada: %.2f\n', atpMax, fraccionATP * atpMax);
modelBase.c(:) = 0;
n = numel(modelBase.rxns);

%% 2. Muestras con modelo (129): las que tienen archivo de expresion y etiqueta
etiquetas = etiquetas(etiquetas.modelo ~= "SIN MODELO", :);
muestras  = etiquetas.GSM;
nS = numel(muestras);
fprintf('%d muestras, %d reacciones, escenario "%s"\n', nS, n, escenario);

V    = struct();                       % V.(objetivo) = n x nS
for o = 1:numel(objetivos), V.(objetivos{o}) = nan(n, nS); end
E    = nan(n, nS);                     % expresion por reaccion
stat = nan(nS, numel(objetivos));

%% 3. Bucle sobre muestras
for i = 1:nS
    gsm = muestras(i);
    T = readtable(fullfile(exprDir, gsm + ".txt"), 'Delimiter', ',', 'FileType', 'text');
    expressionData.gene  = cellstr(string(T.genes));
    expressionData.value = T.expVal;

    model = modelBase;
    expr = mapExpressionToReactions(model, expressionData);
    expr(expr < 0) = NaN;                       % -1 = sin dato en algunas versiones de COBRA
    model.expressionRxns = expr(:);
    E(:, i) = model.expressionRxns;

    if pesosExplicitos
        e = model.expressionRxns;
        e(e <= 0) = NaN;                        % evita log(0)
        pen = -(log(e) - max(log(e)));
        pen(isnan(pen)) = mean(pen, 'omitnan');
        pen(~model.SConsistentRxnBool(:)) = 0;  % intercambios sin penalizacion
        model.expressionRxns1norm = pen + 1e-6;
        model.expressionRxns2norm = pen + 1e-6;
    end

    % Escenario por condicion: palmitato disponible solo en muestras tratadas con palmitato
    if strcmp(escenario, 'condicion')
        cond = etiquetas.condicion(i);
        if any(cond == ["P", "P+G"])
            model = changeRxnBounds(model, 'EX_hdca[e]', -captacionPalmitato, 'l');
        end
    end

    param = struct('printLevel', 0, 'objectives', {objetivos});
    try
        sols = modelMultipleObjectives(model, param);
    catch ME
        warning('%s: modelMultipleObjectives fallo (%s)', gsm, ME.message);
        continue
    end
    for o = 1:numel(objetivos)
        ob = objetivos{o};
        if ~isfield(sols, ob), continue, end
        [v, st] = extraerFlujo(sols.(ob), n);
        V.(ob)(:, i) = v;
        stat(i, o) = st;
    end
    fprintf('%3d/%d %s  estados: %s\n', i, nS, gsm, mat2str(stat(i, :)));
end

%% 4. Exportar
info = table(modelBase.rxns, modelBase.rxnNames, primerSubsistema(modelBase.subSystems), ...
    'VariableNames', {'Reaccion', 'Nombre', 'Subsistema'});
cols = matlab.lang.makeValidName(cellstr(muestras));
for o = 1:numel(objetivos)
    ob = objetivos{o};
    writetable([info, array2table(V.(ob), 'VariableNames', cols)], fullfile(outDir, ['flujos_' ob '.csv']));
end
writetable([info, array2table(E, 'VariableNames', cols)], fullfile(outDir, 'expresionRxns.csv'));
resumen = [table(muestras, 'VariableNames', {'GSM'}), array2table(stat, 'VariableNames', objetivos)];
writetable(resumen, fullfile(outDir, 'resumen.csv'));
save(fullfile(outDir, 'flujos.mat'), 'V', 'E', 'stat', 'muestras', 'objetivos', 'escenario', 'fraccionATP', 'atpMax', 'info');
fprintf('\nListo: %s\n', outDir);
fprintf(['Validar con:\n  python validar_flujos.py "%s" "%s" "%s" "%s"\n'], ...
    outDir, modeloFile, fullfile(projectDir, 'resultados', 'modelosFluxMed', 'modelos_x_condicion.csv'), carpetaVal);

%% ------------------------------------------------------------------ funciones
function [v, st] = extraerFlujo(sol, n)
% modelMultipleObjectives devuelve una estructura por objetivo; el vector de flujos
% suele estar en .v (o .x en algunas versiones). Se toman las primeras n entradas.
v = nan(n, 1); st = NaN;
if isfield(sol, 'stat'), st = sol.stat; end
if isfield(sol, 'v') && numel(sol.v) >= n
    v = sol.v(1:n);
elseif isfield(sol, 'x') && numel(sol.x) >= n
    v = sol.x(1:n);
end
if ~isnan(st) && st ~= 1, v(:) = NaN; end
end

function ss = primerSubsistema(subSystems)
ss = cell(numel(subSystems), 1);
for k = 1:numel(subSystems)
    s = subSystems{k};
    while iscell(s) && ~isempty(s), s = s{1}; end
    if iscell(s) || isempty(s), s = ''; end
    ss{k} = char(s);
end
end
