f_1 = [100,280,770,2100,6000,16700,46400,130e3,360e3,1e6];
f = [1e3,1800,3200,5800,10500,19000,34000,62000,110000,2e5];
f_d = [1000, 2900, 8300, 24000, 70000, 200000]; % per ogni distanza 

d = [2,4,8,10,20];
num_per_f = 8;

R_osc = 1e6;
C_osc = 111e-12;
C_cavo = 100e-12;

R_C = 9.865e3;
R_E = 118;
R_1 = 9.83e3;
C_out = 78e-9;

i_0 = 0.75e-3;
r_e = 0.25e-3 / i_0;


%% Estrazione parametri "nativi" V_LIM (canale 1) e V_OUT (canale 2)
addpath('functions'); % Assicura che MATLAB trovi le funzioni nella sottocartella

f = [1e3, 1800, 3200, 5800, 10500, 19000, 34000, 62000, 110000, 2e5];
num_per_f = 8;
path = fullfile('attaccati_giusta', 'vicini_');

[params, dParams] = multiMultiFitSinePoly(f, path, num_per_f);

% Canale 1: V_LIM
A_lim    = params(:, 2, 1);
dA_lim   = dParams(:, 2, 1);
phi_lim  = unwrap(params(:, 3, 1)); % radianti
dphi_lim = dParams(:, 3, 1);

% Canale 2: V_OUT
A_out    = params(:, 2, 2);
dA_out   = dParams(:, 2, 2);
phi_out  = unwrap(params(:, 3, 2)); % radianti
dphi_out = dParams(:, 3, 2);

% Se preferisci la fase in gradi (più leggibile in un diagramma di Bode):
phi_lim_deg  = rad2deg(phi_lim);
dphi_lim_deg = rad2deg(dphi_lim);
phi_out_deg  = rad2deg(phi_out);
dphi_out_deg = rad2deg(dphi_out);

%% Diagramma di Bode dei dati nativi (modulo e fase)
figure('Name', 'Punto 1 - Bode V_LIM e V_OUT');

% Modulo (scala log-log)
subplot(2, 1, 1);
errorbar(f, A_lim, dA_lim, 'o-', 'LineWidth', 1.2, 'DisplayName', '|V_{LIM}|');
hold on;
errorbar(f, A_out, dA_out, 's-', 'LineWidth', 1.2, 'DisplayName', '|V_{OUT}|');
set(gca, 'XScale', 'log', 'YScale', 'log');
grid on;
ylabel('Ampiezza (V)');
title('Diagramma di Bode - Dati nativi alla distanza minima');
legend('Location', 'best');

% Fase (scala semilog-x)
subplot(2, 1, 2);
errorbar(f, phi_lim_deg, dphi_lim_deg, 'o-', 'LineWidth', 1.2, 'DisplayName', '\phi_{LIM}');
hold on;
errorbar(f, phi_out_deg, dphi_out_deg, 's-', 'LineWidth', 1.2, 'DisplayName', '\phi_{OUT}');
set(gca, 'XScale', 'log');
grid on;
xlabel('Frequenza f (Hz)');
ylabel('Fase (gradi)');
legend('Location', 'best');

%% Punto 2 - Diagramma di Bode di Z_eff(f) alla distanza minima
R_LIM = 50; % [Ohm] sostituire con il valore misurato di R_LIM

% Modello complesso G_diff(w) dell'amplificatore differenziale (da sostituire con il tuo fit)
% Esempio polo singolo: G_diff = @(w) G0 ./ (1 + 1i * w / w_p);
Z_out = R_C; % oppure 1/(1/RC + 1/ro) se includi l'effetto Early
Z_L = @(w) 1 ./ (1/R_osc + 1j*w*(C_cavo + C_osc));
G_diff = @(w) (R_C ./ (2*(r_e + R_E))) .* (Z_L(w) ./ (Z_out + 1./(1j*w*C_out) + Z_L(w)));

omega = 2 * pi * f(:);

% Fasori medi (usando le medie già calcolate da multiMultiFitSinePoly)
V_lim_fas = A_lim .* exp(1i * phi_lim);
V_out_fas = A_out .* exp(1i * phi_out);

G_w = G_diff(omega);
Z_eff = R_LIM * (V_out_fas ./ (G_w .* V_lim_fas));

mod_Z = abs(Z_eff);
phi_Z = unwrap(angle(Z_eff)); % radianti

% Propagazione statistica approssimata (assumendo canali e componenti indipendenti)
rel_err_A = sqrt((dA_out ./ A_out).^2 + (dA_lim ./ A_lim).^2);
dmod_Z = mod_Z .* rel_err_A;
dphi_Z = sqrt(dphi_out.^2 + dphi_lim.^2); % [rad]

% Se vuoi passare per bode_plot.m (verifica firma nella tua funzione):
% bode_plot(f, [mod_Z, phi_Z]);

figure('Name', 'Punto 2 - Bode Z_eff(f)');

subplot(2, 1, 1);
errorbar(f, mod_Z, dmod_Z, 'o-', 'LineWidth', 1.2);
set(gca, 'XScale', 'log', 'YScale', 'log');
grid on;
ylabel('|Z_{eff}| (\Omega)');
title('Diagramma di Bode di Z_{eff}(f) - Distanza minima');

subplot(2, 1, 2);
errorbar(f, rad2deg(phi_Z), rad2deg(dphi_Z), 'o-', 'LineWidth', 1.2);
hold on;
yline(90, '--', 'DisplayName', '+90^\circ');
yline(-90, '--', 'DisplayName', '-90^\circ');
set(gca, 'XScale', 'log');
grid on;
xlabel('Frequenza f (Hz)');
ylabel('\angle Z_{eff} (gradi)');
legend('Location', 'best');

%% Punto 3 - Regressioni lineari e residui di Re(Z_eff) e Im(Z_eff)
re_Z = real(Z_eff(:));
im_Z = imag(Z_eff(:));

% Incertezze approssimate sulle parti reale/immaginaria (se hai la matrice di covarianza
% del fasore o la propagazione completa di G_diff, sostituisci qui)
dre_Z = dmod_Z(:);
dim_Z = dmod_Z(:);

% Fit lineare Re(Z_eff) = A_re + B_re * omega (pesato con 1/sigma^2)
w_re = 1 ./ (dre_Z.^2);
[p_re, S_re] = polyfit(omega, re_Z, 1); % Se preferisci: usa regressione_retta.m / lsq_fit_gen.m
re_fit = polyval(p_re, omega);
res_re = re_Z - re_fit;

% Fit lineare Im(Z_eff) = A_im + B_im * omega
w_im = 1 ./ (dim_Z.^2);
[p_im, S_im] = polyfit(omega, im_Z, 1);
im_fit = polyval(p_im, omega);
res_im = im_Z - im_fit;

% Stima incertezze parametri da polyfit (non pesato: solo riferimento rapido)
cov_re = (S_re.normr / max(S_re.df, 1))^2 * inv(S_re.R' * S_re.R);
cov_im = (S_im.normr / max(S_im.df, 1))^2 * inv(S_im.R' * S_im.R);
dA_re = sqrt(cov_re(2,2)); dB_re = sqrt(cov_re(1,1));
dA_im = sqrt(cov_im(2,2)); dB_im = sqrt(cov_im(1,1));

fprintf('Re(Z): A = %.3e +/- %.2e Ohm, B = %.3e +/- %.2e Ohm*s/rad\n', p_re(2), dA_re, p_re(1), dB_re);
fprintf('Im(Z): A = %.3e +/- %.2e Ohm, B = %.3e +/- %.2e Ohm*s/rad\n', p_im(2), dA_im, p_im(1), dB_im);

%% Grafici fit + residui
figure('Name', 'Punto 3 - Fit lineari e residui Z_eff');

% Parte reale
subplot(2, 2, 1);
errorbar(omega, re_Z, dre_Z, 'o', 'DisplayName', 'Dati');
hold on;
plot(omega, re_fit, '-', 'LineWidth', 1.5, 'DisplayName', 'Fit A + B\omega');
grid on;
ylabel('Re(Z_{eff}) (\Omega)');
title('Parte reale vs \omega');
legend('Location', 'best');

subplot(2, 2, 3);
errorbar(omega, res_re, dre_Z, 'o');
yline(0, '--');
grid on;
xlabel('\omega (rad/s)');
ylabel('Residuo Re (\Omega)');

% Parte immaginaria
subplot(2, 2, 2);
errorbar(omega, im_Z, dim_Z, 'o', 'DisplayName', 'Dati');
hold on;
plot(omega, im_fit, '-', 'LineWidth', 1.5, 'DisplayName', 'Fit A + B\omega');
grid on;
ylabel('Im(Z_{eff}) (\Omega)');
title('Parte immaginaria vs \omega');
legend('Location', 'best');

subplot(2, 2, 4);
errorbar(omega, res_im, dim_Z, 'o');
yline(0, '--');
grid on;
xlabel('\omega (rad/s)');
ylabel('Residuo Im (\Omega)');

%% Punto 4 - Diagramma di Bode complessivo di Z_eff(f) per tutte le distanze
% Prerequisiti già calcolati dai punti 1-2:
%   f, omega, Z_eff, mod_Z, phi_Z, dmod_Z, dphi_Z  (distanza ravvicinata)
%   R_LIM, G_diff, num_per_f

d_dist = [2, 4, 8, 10, 20]; % [cm] verifica la corrispondenza con le cartelle 1..5
f_d    = [1000, 2900, 8300, 24000, 70000, 200000]; % [Hz]
num_per_f = 5;

% Adatta il prefisso dei file se dentro distanze/<k>/ non si chiamano 'dist_'
dist_prefixes = arrayfun(@(k) fullfile('distanze', sprintf('%d', k), 'distanza_'), ...
                         1:numel(d_dist), 'UniformOutput', false);

% Struttura per raccogliere tutte le serie (ravvicinata + distanze)
series = struct('label', {}, 'f', {}, 'Z_eff', {}, 'mod_Z', {}, 'dmod_Z', {}, 'phi_Z', {}, 'dphi_Z', {});

% 1) Inserisci la distanza ravvicinata (dai punti 1-2)
series(1) = struct( ...
    'label',  'Vicini (rif.)', ...
    'f',      f(:), ...
    'Z_eff',  Z_eff(:), ...
    'mod_Z',  mod_Z(:), ...
    'dmod_Z', dmod_Z(:), ...
    'phi_Z',  phi_Z(:), ...
    'dphi_Z', dphi_Z(:) ...
);

% 2) Elabora le cartelle distanze/1 .. distanze/5
for k = 1:numel(d_dist)
    [p_k, dp_k] = multiMultiFitSinePoly(f_d, dist_prefixes{k}, num_per_f);

    A1_k    = p_k(:, 2, 1);
    dA1_k   = dp_k(:, 2, 1);
    phi1_k  = unwrap(p_k(:, 3, 1));
    dphi1_k = dp_k(:, 3, 1);

    A2_k    = p_k(:, 2, 2);
    dA2_k   = dp_k(:, 2, 2);
    phi2_k  = unwrap(p_k(:, 3, 2));
    dphi2_k = dp_k(:, 3, 2);

    w_k     = 2 * pi * f_d(:);
    V1_fas  = A1_k .* exp(1i * phi1_k);
    V2_fas  = A2_k .* exp(1i * phi2_k);
    Z_k     = R_LIM * (V2_fas ./ (G_diff(w_k) .* V1_fas));

    mod_k   = abs(Z_k);
    phi_k   = unwrap(angle(Z_k));
    rel_k   = sqrt((dA2_k ./ A2_k).^2 + (dA1_k ./ A1_k).^2);
    dmod_k  = mod_k .* rel_k;
    dphi_k  = sqrt(dphi2_k.^2 + dphi1_k.^2);

    series(end + 1) = struct( ... %#ok<SAGROW>
        'label',  sprintf('d = %g cm', d_dist(k)), ...
        'f',      f_d(:), ...
        'Z_eff',  Z_k(:), ...
        'mod_Z',  mod_k(:), ...
        'dmod_Z', dmod_k(:), ...
        'phi_Z',  phi_k(:), ...
        'dphi_Z', dphi_k(:) ...
    );
end

%% Grande diagramma di Bode comparativo
figure('Name', 'Punto 4 - Bode complessivo Z_eff(f)', 'Units', 'normalized', 'Position', [0.1 0.1 0.75 0.8]);

% Modulo
subplot(2, 1, 1);
hold on;
for s = 1:numel(series)
    errorbar(series(s).f, series(s).mod_Z, series(s).dmod_Z, 'o-', ...
             'LineWidth', 1.2, 'DisplayName', series(s).label);
end
set(gca, 'XScale', 'log', 'YScale', 'log');
grid on;
ylabel('|Z_{eff}| (\Omega)');
title('Diagramma di Bode complessivo di Z_{eff}(f) al variare della distanza');
legend('Location', 'bestoutside');

% Fase
subplot(2, 1, 2);
hold on;
for s = 1:numel(series)
    errorbar(series(s).f, rad2deg(series(s).phi_Z), rad2deg(series(s).dphi_Z), 'o-', ...
             'LineWidth', 1.2, 'DisplayName', series(s).label);
end
yline(90, '--k', 'HandleVisibility', 'off');
yline(-90, '--k', 'HandleVisibility', 'off');
set(gca, 'XScale', 'log');
grid on;
xlabel('Frequenza f (Hz)');
ylabel('\angle Z_{eff} (gradi)');
legend('Location', 'bestoutside');


%% Punto 5 - M_RS(d) in scala log-log con barre d'errore e modello
% Prerequisiti dal Punto 4: cell/struct array `series` (indice 1 = vicini, 2..end = distanze)
% Verifica che d_all contenga le distanze centro-centro [m] corrispondenti a series

d_near_m = 0.02; % [m] sostituire con la distanza centro-centro effettiva per 'vicini'
d_all_m  = [d_near_m, d_dist(:)'.*1e-2]; % [m]

n_series = numel(series);
M_exp    = nan(n_series, 1);
dM_exp   = nan(n_series, 1);
A_im_all = nan(n_series, 1);
chi2_red = nan(n_series, 1);

for s = 1:n_series
    w_s   = 2 * pi * series(s).f(:);
    im_s  = imag(series(s).Z_eff(:));
    % Incertezza statistica su Im(Z_eff) (sostituire con propagazione completa se disponibile)
    sig_s = max(series(s).dmod_Z(:), eps);

    % Regressione lineare pesata: im_s = A + B * w_s (usando lsq_fit_gen o wmean/polyfit pesato)
    W = 1 ./ (sig_s.^2);
    X = [ones(size(w_s)), w_s];
    theta = (X' * (W .* X)) \ (X' * (W .* im_s));
    cov_theta = inv(X' * (W .* X));

    A_im_all(s) = theta(1);
    M_exp(s)    = abs(theta(2)); % [H] valore assoluto per il confronto con il modello geometrico
    dM_exp(s)   = sqrt(cov_theta(2, 2));

    res_s = im_s - X * theta;
    dof   = max(numel(w_s) - 2, 1);
    chi2_red(s) = sum((res_s ./ sig_s).^2) / dof;

    fprintf('%-14s | d = %5.1f mm | M_RS = %.3e +/- %.2e H | A = %+.3e Ohm | chi2_red = %.2f\n', ...
        series(s).label, d_all_m(s)*1e3, M_exp(s), dM_exp(s), A_im_all(s), chi2_red(s));
end

%% Modello teorico di dipolo magnetico (d >> r)
% Formula per due bobine coassiali: M_dip(d) = (mu0 / (2*pi)) * (N_S * N_R * A_S * A_R) / d^3
mu0 = 4 * pi * 1e-7;
r_S = 8.75e-3; % [m] ~ 17.5 mm / 2 (verifica dimensioni reali)
r_R = 8.75e-3; % [m]
N_S = 30;      % [spire] sostituire con il conteggio effettivo
N_R = 30;      % [spire] sostituire con il conteggio effettivo

M_dip_const = (mu0 / (2 * pi)) * N_S * N_R * (pi * r_S^2) * (pi * r_R^2);

d_grid_m = logspace(log10(min(d_all_m)*0.8), log10(max(d_all_m)*1.2), 200);
M_dip_grid = M_dip_const ./ (d_grid_m.^3);

% Fit a singola potenza M = C * d^(-3) sui dati sperimentali (opzionale, per confronto forma)
valid = (M_exp > 0) & (d_all_m(:) > 0);
d_v   = d_all_m(valid);
M_v   = M_exp(valid);
dM_v  = dM_exp(valid);
C_fit = sum((M_v ./ (d_v.^-3)) ./ (dM_v.^2)) / sum((d_v.^-3).^2 ./ (dM_v.^2));
M_fit_grid = C_fit ./ (d_grid_m.^3);

%% Grafico log-log M_RS vs d
figure('Name', 'Punto 5 - M_RS vs distanza (log-log)');
errorbar(d_all_m * 1e2, M_exp, dM_exp, 'o', 'LineWidth', 1.4, 'MarkerSize', 7, ...
         'DisplayName', 'Dati sperimentali (fit Im(Z_{eff}) vs \omega)');
hold on;
loglog(d_grid_m * 1e2, M_dip_grid, '--', 'LineWidth', 1.4, ...
       'DisplayName', 'Modello dipolo (parametri nominali, \propto d^{-3})');
loglog(d_grid_m * 1e2, M_fit_grid, ':', 'LineWidth', 1.4, ...
       'DisplayName', 'Scala d^{-3} (fattore C da fit)');

set(gca, 'XScale', 'log', 'YScale', 'log');
grid on;
xlabel('Distanza centro-centro d (cm)');
ylabel('M_{RS} (H)');
title('Induttanza mutua M_{RS} in funzione della distanza d');
legend('Location', 'best');


%% Punto 6 - Segnale V_OUT(t) a bassa ampiezza, fit e risoluzione statistica
% Prerequisiti dai punti precedenti:
%   series, f_d, num_per_f, R_LIM, G_diff

% 1) Seleziona la serie alla distanza maggiore e una frequenza con A_out <= 1 mV
s_low = numel(series); % es. distanza massima (adatta se serve)
f_low = series(s_low).f(:);
A_low = series(s_low).mod_Z(:) .* abs(G_diff(2*pi*f_low)) .* ...
        (series(s_low).f(:) * 0 + 1); % se hai salvato A2_k direttamente, usalo

% Fallback pratico: usa l'indice di frequenza con ampiezza minima nella serie s_low
% (se hai già A2_series{s_low}, sostituisci idx_f con find(A2 <= 1e-3, 1, 'last'))
[~, idx_f] = min(series(s_low).mod_Z);
freq_sel   = f_low(idx_f);
w_sel      = 2 * pi * freq_sel;

% Prefisso cartella corrispondente a s_low (s_low = 1 è 'vicini', s_low >= 2 è distanze/<k>)
if s_low == 1
    prefix_sel = path;
else
    prefix_sel = dist_prefixes{s_low - 1};
end

% 2) Estrai C e S su tutte le ripetizioni per calcolare la risoluzione statistica
C_rep = zeros(num_per_f, 1);
S_rep = zeros(num_per_f, 1);
A_rep = zeros(num_per_f, 1);
traces = cell(num_per_f, 1);

for kk = 1:num_per_f
    fname = [prefix_sel, sprintf('%d', (idx_f - 1) * num_per_f + kk)];
    [t_k, V1_k, V2_k] = get_rigol_csv(fname, 'no_talk');
    [wp, ~] = fit_sine_poly(t_k, V2_k, 0, freq_sel, 'nopl', 'nobs');

    a0_k = wp(1);
    C_k  = wp(2);
    S_k  = wp(3);

    C_rep(kk) = C_k;
    S_rep(kk) = S_k;
    A_rep(kk) = hypot(C_k, S_k);
    traces{kk} = struct('t', t_k, 'V1', V1_k, 'V2', V2_k, 'a0', a0_k, 'C', C_k, 'S', S_k);
end

std_C = std(C_rep, 0);
std_S = std(S_rep, 0);
sigma_quad = hypot(std_C, std_S); % scala combinata sulle componenti in quadratura
dA_out_sel = std(A_rep, 0);

% 3) Risoluzione statistica su M_RS a questa singola frequenza
% Da |V_OUT| ~ |G_diff(w)| * (V_LIM / R_LIM) * w * M_RS
% Usa il valore medio di V_LIM (canale 1) alla stessa frequenza (qui stimato dal primo file o da params)
I_S_est = mean(abs(traces{1}.V1)) / R_LIM; % sostituisci con A_lim_sel / R_LIM se salvato
G_abs_sel = abs(G_diff(w_sel));

% Risoluzione sulla singola acquisizione (e sulla media dividendo per sqrt(num_per_f))
dM_single = sigma_quad / (w_sel * G_abs_sel * max(I_S_est, eps));
dM_mean   = dM_single / sqrt(num_per_f);

fprintf('f = %.0f Hz | <A_OUT> = %.3e V\n', freq_sel, mean(A_rep));
fprintf('std(C) = %.3e V (%.2f uV), std(S) = %.3e V (%.2f uV)\n', ...
        std_C, std_C*1e6, std_S, std_S*1e6);
fprintf('dM_RS (singola misura) = %.3e H | dM_RS (media %d prove) = %.3e H\n', ...
        dM_single, num_per_f, dM_mean);

% 4) Grafico temporale di V_OUT(t) e fit sinusoidale (prima ripetizione)
tr = traces{1};
t_ms = (tr.t - tr.t(1)) * 1e3;
V_fit = tr.a0 + tr.C * cos(w_sel * tr.t) + tr.S * sin(w_sel * tr.t);

figure('Name', 'Punto 6 - V_OUT(t) bassa ampiezza e fit');
plot(t_ms, tr.V2 * 1e3, '.', 'MarkerSize', 5, 'DisplayName', 'V_{OUT}(t) dati');
hold on;
plot(t_ms, V_fit * 1e3, '-', 'LineWidth', 1.5, 'DisplayName', 'Fit sinusoidale');
grid on;
xlabel('Tempo relativo (ms)');
ylabel('V_{OUT} (mV)');
title(sprintf('V_{OUT}(t) a f = %.0f Hz (\\sigma_C = %.2f \\muV, \\sigma_S = %.2f \\muV)', ...
              freq_sel, std_C*1e6, std_S*1e6));
legend('Location', 'best');