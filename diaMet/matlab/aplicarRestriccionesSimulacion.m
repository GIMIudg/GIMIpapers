function model = aplicarRestriccionesSimulacion(model, carpetaValidacion)
% aplicarRestriccionesSimulacion  Aplica el medio M199 y las restricciones de simulacion
% definidas en la validacion del modelo consenso (diaMet/validacion/).
%
%   model = aplicarRestriccionesSimulacion(model, carpetaValidacion)
%
% carpetaValidacion debe contener:
%   medio_M199.csv               columnas rxns, maxUptake (captacion maxima, relativa a glucosa = 1)
%   restricciones_simulacion.csv columnas rxns, lb, ub, razon
%
% Que hace:
%   1. Cierra la captacion de TODOS los intercambios (lb = 0), dejando abierta la secrecion.
%   2. Abre solo los componentes del medio M199 (lb = -maxUptake).
%   3. Aplica las restricciones de simulacion: glucosa = 1, lactato <= 0.1, insulina.
% Usar en flujos_consenso.m justo despues de cargar el modelo consenso y ANTES de la
% norma 2 ponderada de cada muestra.

medio = readtable(fullfile(carpetaValidacion, 'medio_M199.csv'), 'TextType', 'string');
restr = readtable(fullfile(carpetaValidacion, 'restricciones_simulacion.csv'), 'TextType', 'string');

% 1. Intercambios: reacciones con un solo metabolito
esIntercambio = full(sum(model.S ~= 0, 1))' == 1;
model.lb(esIntercambio & model.lb < 0) = 0;

% 2. Medio
[ok, loc] = ismember(medio.rxns, model.rxns);
model.lb(loc(ok)) = -abs(medio.maxUptake(ok));
if any(~ok)
    fprintf('Componentes del medio sin intercambio en el modelo (se ignoran): %s\n', strjoin(medio.rxns(~ok), ', '));
end

% 3. Restricciones de simulacion
[ok, loc] = ismember(restr.rxns, model.rxns);
model.lb(loc(ok)) = restr.lb(ok);
model.ub(loc(ok)) = restr.ub(ok);
if any(~ok)
    warning('Restricciones sobre reacciones que no existen en el modelo: %s', strjoin(restr.rxns(~ok), ', '));
end

sol = optimizeCbModel(changeObjective(model, model.rxns{1}, 0));
if sol.stat ~= 1
    warning('El modelo NO es factible con el medio y las restricciones de simulacion.');
end
end
