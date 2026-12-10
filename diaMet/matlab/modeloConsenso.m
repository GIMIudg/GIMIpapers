% modeloConsenso.m
% Genera UN modelo de islote pancreatico humano (modelo consenso) a partir de
% Recon3D + bibliomica curada + la expresion MEDIANA de todas las muestras de
% GSE159984. Este modelo es el mismo para todas las muestras; despues, en
% flujos_consenso.m, cada muestra solo cambia los pesos de la norma 2.
%
% Entradas (dentro de MCBCI_DiaMED):
%   datos/bibliomicData_pancreas.xlsx       nucleo curado (islote/celula beta)
%   resultados/transcriptomicData/GSM*.txt  expresion por muestra (genes,expVal; Entrez, TPM)
%
% Salidas (resultados/modeloConsenso/):
%   ISLOTE_MEDIANA.txt          expresion mediana usada (genes,expVal)
%   islote_consenso.mat         variable "model" (el modelo consenso)
%   reporte_modeloConsenso.txt  tamano del modelo y verificaciones
%
% Requiere COBRA Toolbox (XomicsToModel) y Gurobi.
% Tiempo aproximado: igual que generar UNO de los modelos por muestra.

%% 0. Configuracion
clear
initCobraToolbox(false)
global CBTDIR

% >>> AJUSTA ESTA RUTA a donde tengas la carpeta MCBCI_DiaMED <<<
projectDir = uigetdir(pwd, 'Selecciona la carpeta MCBCI_DiaMED');
if isequal(projectDir, 0), error('No se selecciono la carpeta del proyecto.'), end

bibliomicFile     = fullfile(projectDir, 'datos', 'bibliomicData_pancreas_v2.xlsx');
transcriptomicDir = fullfile(projectDir, 'resultados', 'transcriptomicData');
outputDir         = fullfile(projectDir, 'resultados', 'modeloConsenso');
if ~exist(outputDir, 'dir'), mkdir(outputDir); end

% Modelo generico (el mismo que en modelGen_FluxMed.m)
inputFolder      = fullfile(CBTDIR, 'papers', '2023_iDopaNeuro');
genericModelName = 'Recon3DModel_301_xomics_input.mat';

% Reacciones que el modelo de islote TIENE que conservar. Se agregan al nucleo
% curado (activeReactions) ademas de las 52 que ya trae la bibliomica.
%   EX_glc_D[e]  captacion de glucosa (faltaba en 85/129 modelos)
%   HEX4         glucocinasa, el sensor de glucosa de la celula beta (faltaba en 128/129)
%   EX_o2[e], O2t, O2tm  oxigeno para la fosforilacion oxidativa (faltaba en 50/129)
%   EX_co2[e], CO2t, CO2tm, HCO3Em  salida de CO2 y bicarbonato mitocondrial (sustrato de PCm)
coreExtra = {'EX_glc_D[e]'; 'HEX4'; 'EX_o2[e]'; 'O2t'; 'O2tm'; ...
             'EX_co2[e]'; 'CO2t'; 'CO2tm'; 'HCO3Em'};

% Reacciones que se verifican al final (si alguna falta, el modelo NO sirve)
rxnsCriticas = {'EX_glc_D[e]', 'GLCt1r', 'HEX4', 'PYRt2mMPC', 'PDHm', 'PCm', ...
                'CSm', 'EX_o2[e]', 'INSsyn', 'EX_inshex[e]'};

%% 1. Expresion mediana de todas las muestras -> ISLOTE_MEDIANA.txt
files = dir(fullfile(transcriptomicDir, 'GSM*.txt'));
if isempty(files), error('No hay GSM*.txt en %s', transcriptomicDir), end
fprintf('Leyendo %d archivos de expresion...\n', numel(files));

T1 = readtable(fullfile(transcriptomicDir, files(1).name), 'Delimiter', ',', 'FileType', 'text');
genes = T1.genes;
E = nan(numel(genes), numel(files));
for i = 1:numel(files)
    T = readtable(fullfile(transcriptomicDir, files(i).name), 'Delimiter', ',', 'FileType', 'text');
    [ok, loc] = ismember(genes, T.genes);
    E(ok, i) = T.expVal(loc(ok));
end
expMediana = median(E, 2, 'omitnan');
expMediana(isnan(expMediana)) = 0;

transcriptomicData = table(string(genes), expMediana, 'VariableNames', {'genes', 'expVal'});
writetable(transcriptomicData, fullfile(outputDir, 'ISLOTE_MEDIANA.txt'));
fprintf('Genes con TPM mediano >= 1: %d de %d\n', sum(expMediana >= 1), numel(expMediana));

%% 2. Modelo generico (Recon3D)
load(fullfile(inputFolder, genericModelName), 'model')
if isfield(model, 'expressionRxns'), model = rmfield(model, 'expressionRxns'); end
genericModel = model;

faltan = setdiff(coreExtra, genericModel.rxns);
if ~isempty(faltan)
    warning('Estas reacciones de coreExtra no existen en Recon3D y se omiten:');
    disp(faltan)
    coreExtra = intersect(coreExtra, genericModel.rxns, 'stable');
end

%% 3. Bibliomica curada + reacciones extra + expresion mediana
specificData = preprocessingOmicsModel(bibliomicFile, 1, 1);
specificData.activeReactions = unique([specificData.activeReactions(:); coreExtra], 'stable');
specificData.transcriptomicData = transcriptomicData;
fprintf('Reacciones en el nucleo (activeReactions): %d\n', numel(specificData.activeReactions));

%% 4. Parametros (los mismos de modelGen_FluxMed.m)
param = struct();
param.workingDirectory = outputDir;
param.printLevel = 1;
param.setObjective = '';                       % sin funcion objetivo
feasTol = getCobraSolverParams('LP', 'feasTol');
param.boundPrecisionLimit = feasTol * 10;
param.fluxEpsilon = feasTol * 10;
param.fluxCCmethod = 'fastcc';
param.weightsFromOmics = 1;
param.metabolomicWeights = 'mean';
param.sinkDMinactive = 1;
param.addCoupledRxns = 1;
param.nonCoreSinksDemands = 'closeAll';
param.closeUptakes = false;                    % no hay medio de cultivo definido
param.findThermoConsistentFluxSubset = 1;
param.modelExtractionAlgorithm = 'thermoKernel';
param.activeGenesApproach = 'oneRxnPerActiveGene';
param.transcriptomicThreshold = 0;             % log(TPM) >= 0  ->  TPM >= 1
param.inactiveGenesTranscriptomics = false;    % NO borrar genes por baja expresion
param.curationOverOmics = true;                % la curacion manda sobre el RNA-seq
param.activeOverInactive = true;
param.closeIons = false;

changeCobraSolver('gurobi', 'all');

%% 5. Generar el modelo consenso
[model, reporte] = XomicsToModel(genericModel, specificData, param);
save(fullfile(outputDir, 'islote_consenso.mat'), 'model', 'reporte', 'specificData', 'param');
fprintf('\nModelo consenso: %d reacciones, %d metabolitos, %d genes\n', ...
    numel(model.rxns), numel(model.mets), numel(model.genes));

%% 6. Verificaciones (lo que hay que mandarle a German)
fid = fopen(fullfile(outputDir, 'reporte_modeloConsenso.txt'), 'w');
salida = @(varargin) [fprintf(varargin{:}); fprintf(fid, varargin{:})];

salida('MODELO CONSENSO DE ISLOTE (%s)\n', datestr(now));
salida('Muestras usadas para la mediana: %d\n', numel(files));
salida('Reacciones: %d | Metabolitos: %d | Genes: %d\n\n', ...
    numel(model.rxns), numel(model.mets), numel(model.genes));

% 6a. Reacciones criticas presentes
presentes = ismember(rxnsCriticas, model.rxns);
salida('Reacciones criticas:\n');
for k = 1:numel(rxnsCriticas)
    salida('  %-14s %s\n', rxnsCriticas{k}, ternario(presentes(k), 'OK', 'FALTA'));
end

% 6b. Nucleo curado que se perdio
perdidas = setdiff(specificData.activeReactions, model.rxns);
salida('\nReacciones del nucleo que NO quedaron en el modelo (%d):\n', numel(perdidas));
salida('  %s\n', perdidas{:});

% 6c. Prueba funcional: con la captacion de glucosa fijada en 1, el modelo
% debe ser factible y poder pasar flujo por glucocinasa, PDH, PC y ATP sintasa.
if all(presentes)
    m = changeRxnBounds(model, 'EX_glc_D[e]', -1, 'b');
    m.c(:) = 0;
    sol = optimizeCbModel(m);
    salida('\nGlucosa fijada en -1: estado = %d (1 = factible)\n', sol.stat);
    rxnFVA = intersect({'HEX4', 'PDHm', 'PCm', 'CSm', 'ATPS4minew', 'ATPS4mi', 'EX_lac_L[e]', 'EX_co2[e]'}, m.rxns, 'stable');
    [minF, maxF] = fluxVariability(m, 0, 'max', rxnFVA);
    salida('Rango de flujo posible (FVA) con glucosa = 1:\n');
    for k = 1:numel(rxnFVA)
        salida('  %-12s [%9.4f , %9.4f]\n', rxnFVA{k}, minF(k), maxF(k));
    end
else
    salida('\nNO se hizo la prueba funcional porque faltan reacciones criticas.\n');
    salida('Manda este reporte y el *_diary.txt de %s a German.\n', outputDir);
end
fclose(fid);
disp('Listo. Revisa resultados/modeloConsenso/reporte_modeloConsenso.txt')

function out = ternario(c, a, b)
if c, out = a; else, out = b; end
end
