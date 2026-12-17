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
opts = {'Delimiter', ',', 'ReadVariableNames', true, 'VariableNamingRule', 'preserve', 'TextType', 'string'};
medio  = readtable(fullfile(carpetaValidacion, 'medio_M199.csv'), opts{:});
restr  = readtable(fullfile(carpetaValidacion, 'restricciones_simulacion.csv'), opts{:});
secret = readtable(fullfile(carpetaValidacion, 'secrecion_permitida.csv'), opts{:});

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
model.lb(loc(ok)) = -abs(medio.maxUptake(ok));

% 3. Secrecion: solo los productos permitidos
permitida = ismember(model.rxns, secret.rxns);
model.ub(esIntercambio & ~permitida & model.ub > 0) = 0;

% 4. Restricciones de simulacion (glucosa, lactato, insulina)
[ok, loc] = ismember(restr.rxns, model.rxns);
model.lb(loc(ok)) = restr.lb(ok);
model.ub(loc(ok)) = restr.ub(ok);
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
