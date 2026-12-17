function [model, atpMax] = aplicarRestriccionesSimulacion(model, carpetaValidacion, fraccionATP)
% aplicarRestriccionesSimulacion  Medio M199, secrecion cerrada, restricciones de simulacion
% y (opcional) demanda de ATP, tal como se definieron en la validacion del modelo consenso.
%
%   [model, atpMax] = aplicarRestriccionesSimulacion(model, carpetaValidacion)
%   [model, atpMax] = aplicarRestriccionesSimulacion(model, carpetaValidacion, fraccionATP)
%
% carpetaValidacion (diaMet/validacion/resultados_final) debe contener:
%   medio_M199.csv               rxns, maxUptake   (captacion maxima, relativa a glucosa = 1)
%   restricciones_simulacion.csv rxns, lb, ub      (glucosa = -1, lactato <= 0.1, insulina)
%   secrecion_permitida.csv      rxns              (unicos intercambios que pueden secretar)
% fraccionATP (0-1, opcional): fija la demanda de ATP (DM_atp_c_) en esa fraccion del ATP
%   maximo posible con glucosa = 1. Sin ella (o 0) no hay demanda de ATP.
%
% Por que la secrecion cerrada: sin ella, la norma minima NO oxida la glucosa; la convierte
% en D-lactato (via metilglioxal) y otros productos que salen sin tope, y deja PDH, ciclo de
% Krebs y ATP sintasa en cero (prototipo en Python, 17-dic-2026).

if nargin < 3, fraccionATP = 0; end
% Lectura simple linea por linea (readtable adivina mal el formato de estos CSV)
medio  = leerCSV(fullfile(carpetaValidacion, 'medio_M199.csv'));               % rxns, maxUptake
restr  = leerCSV(fullfile(carpetaValidacion, 'restricciones_simulacion.csv')); % rxns, lb, ub
secret = leerCSV(fullfile(carpetaValidacion, 'secrecion_permitida.csv'));      % rxns

% 0. Demanda de ATP citosolico (no existe en el modelo consenso)
if ~ismember('DM_atp_c_', model.rxns)
    model = addReaction(model, 'DM_atp_c_', 'reactionFormula', 'atp[c] + h2o[c] -> adp[c] + pi[c] + h[c]', ...
        'lowerBound', 0, 'upperBound', 1000, 'printLevel', 0);
    nR = numel(model.rxns);
    % addReaction no siempre extiende los campos propios de XomicsToModel
    if numel(model.SConsistentRxnBool) < nR, model.SConsistentRxnBool(nR, 1) = true; end
    model.SConsistentRxnBool(nR) = true;
    if isfield(model, 'expressionRxns') && numel(model.expressionRxns) < nR
        model.expressionRxns(nR, 1) = NaN;
    end
end

% 1. Intercambios: reacciones con un solo metabolito
esIntercambio = full(sum(model.S ~= 0, 1))' == 1;
esIntercambio(strcmp(model.rxns, 'DM_atp_c_')) = false;

% 2. Captacion: solo el medio M199
model.lb(esIntercambio & model.lb < 0) = 0;
[ok, loc] = ismember(medio.rxns, model.rxns);
model.lb(loc(ok)) = -abs(str2double(medio.maxUptake(ok)));

% 3. Secrecion: solo los productos permitidos
permitida = ismember(model.rxns, secret.rxns);
model.ub(esIntercambio & ~permitida & model.ub > 0) = 0;

% 4. Restricciones de simulacion (glucosa, lactato, insulina)
[ok, loc] = ismember(restr.rxns, model.rxns);
model.lb(loc(ok)) = str2double(restr.lb(ok));
model.ub(loc(ok)) = str2double(restr.ub(ok));
if any(~ok)
    warning('Restricciones sobre reacciones que no existen: %s', strjoin(restr.rxns(~ok), ', '));
end

% 5. Demanda de ATP como fraccion del maximo
m = changeObjective(model, 'DM_atp_c_');
sol = optimizeCbModel(m, 'max');
if sol.stat ~= 1
    error('El modelo NO es factible con el medio y las restricciones de simulacion.');
end
atpMax = sol.f;
model.lb(strcmp(model.rxns, 'DM_atp_c_')) = fraccionATP * atpMax;
model.c(:) = 0;
end

function T = leerCSV(archivo)
% Devuelve una estructura con un campo (string, columna) por encabezado.
% Solo usa las columnas antes de cualquier texto libre: corta cada linea en comas
% y toma tantos campos como encabezados haya (el texto extra se ignora).
if ~isfile(archivo), error('No existe %s', archivo); end
lineas = splitlines(strtrim(string(fileread(archivo))));
lineas = lineas(strlength(strtrim(lineas)) > 0);
enc = strtrim(split(lineas(1), ','))';
enc = erase(enc, [string(char(34)), string(char(65279))]);   % comillas y BOM de UTF-8
for k = 1:numel(enc), T.(matlab.lang.makeValidName(enc(k))) = strings(numel(lineas) - 1, 1); end
nombres = fieldnames(T);
if ~isfield(T, 'rxns')
    error('%s: no encontre la columna rxns. Encabezados leidos: %s', archivo, strjoin(enc, ' | '));
end
for i = 2:numel(lineas)
    campos = strtrim(split(lineas(i), ','));
    for k = 1:min(numel(nombres), numel(campos))
        T.(nombres{k})(i - 1) = erase(campos(k), char(34));
    end
end
end
