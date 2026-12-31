clear; close all; clc;
addpath('functions');

%% Parametri sperimentali
f_near     = [1e3, 1800, 3200, 5800, 10500, 19000, 34000, 62000, 110000, 2e5];
f_d        = [1000, 2900, 8300, 24000, 70000, 200000];
d_dist_cm  = [2, 4, 8, 10, 20];
d_near_m   = 0.02; % [m] distanza centro-centro per 'vicini'
num_near   = 8;
num_dist   = 5;

path_near     = fullfile('attaccati_giusta', 'vicini_');
dist_prefixes = arrayfun(@(k) fullfile('distanze', sprintf('%d', k), 'distanza_'), ...
                         1:numel(d_dist_cm), 'UniformOutput', false);

R_LIM  = 50;        % [Ohm] sostituire con il valore misurato
R_osc  = 1e6;
C_osc  = 16e-12;
C_cavo = 100e-12;

R_C    = 9.865e3;
R_E    = 118;
C_out  = 78e-9;

i_0    = 0.75e-3;   % [A] corrente di emettitore del singolo BJT
V_T    = 25e-3;     % [V] tensione termica a ~300 K (era 0.25e-3!)
r_e    = V_T / i_0; % ~33.3 Ohm

% Modello complesso G_diff(omega)
Z_out  = R_C;
Z_L    = @(w) 1 ./ (1/R_osc + 1j*w*(C_cavo + C_osc));
G_diff = @(w) (R_C ./ (2*(r_e + R_E))) .* (Z_L(w) ./ (Z_out + 1./(1j*w*C_out) + Z_L(w)));

%% Punto 1 - Dati nativi V_LIM e V_OUT (distanza minima)
[params, dParams] = multiMultiFitSinePoly(f_near, path_near, num_near);

A_lim    = params(:, 2, 1);  dA_lim   = dParams(:, 2, 1);
phi_lim  = unwrap(params(:, 3, 1));  dphi_lim = dParams(:, 3, 1);

A_out    = params(:, 2, 2);  dA_out   = dParams(:, 2, 2);
phi_out  = unwrap(params(:, 3, 2));  dphi_out = dParams(:, 3, 2);

figure('Name', 'Punto 1 - Bode V_LIM e V_OUT');
subplot(2, 1, 1);
errorbar(f_near, A_lim, dA_lim, 'o-', 'LineWidth', 1.2, 'DisplayName', '|V_{LIM}|');
hold on;
errorbar(f_near, A_out, dA_out, 's-', 'LineWidth', 1.2, 'DisplayName', '|V_{OUT}|');
set(gca, 'XScale', 'log', 'YScale', 'log');
grid on; ylabel('Ampiezza (V)');
title('Diagramma di Bode - Dati nativi alla distanza minima');
legend('Location', 'best');

subplot(2, 1, 2);
errorbar(f_near, rad2deg(phi_lim), rad2deg(dphi_lim), 'o-', 'LineWidth', 1.2, 'DisplayName', '\phi_{LIM}');
hold on;
errorbar(f_near, rad2deg(phi_out), rad2deg(dphi_out), 's-', 'LineWidth', 1.2, 'DisplayName', '\phi_{OUT}');
set(gca, 'XScale', 'log');
grid on; xlabel('Frequenza f (Hz)'); ylabel('Fase (gradi)');
legend('Location', 'best');

%% Punto 2 - Diagramma di Bode di Z_eff(f) (distanza minima)
omega     = 2 * pi * f_near(:);
V_lim_fas = A_lim .* exp(1i * phi_lim);
V_out_fas = A_out .* exp(1i * phi_out);

Z_eff  = R_LIM * (V_out_fas ./ (G_diff(omega) .* V_lim_fas));
mod_Z  = abs(Z_eff);
phi_Z  = unwrap(angle(Z_eff));
dmod_Z = mod_Z .* hypot(dA_out ./ A_out, dA_lim ./ A_lim);
dphi_Z = hypot(dphi_out, dphi_lim);

figure('Name', 'Punto 2 - Bode Z_eff(f)');
subplot(2, 1, 1);
errorbar(f_near, mod_Z, dmod_Z, 'o-', 'LineWidth', 1.2);
set(gca, 'XScale', 'log', 'YScale', 'log');
grid on; ylabel('|Z_{eff}| (\Omega)');
title('Diagramma di Bode di Z_{eff}(f) - Distanza minima');

subplot(2, 1, 2);
errorbar(f_near, rad2deg(phi_Z), rad2deg(dphi_Z), 'o-', 'LineWidth', 1.2, 'DisplayName', '\angle Z_{eff}');
hold on;
yline(90,  '--k', 'DisplayName', '+90^\circ');
yline(-90, '--r', 'DisplayName', '-90^\circ');
set(gca, 'XScale', 'log');
grid on; xlabel('Frequenza f (Hz)'); ylabel('\angle Z_{eff} (gradi)');
legend('Location', 'best');

%% Punto 3 - Regressioni lineari pesate e residui di Re(Z_eff) e Im(Z_eff)
re_Z  = real(Z_eff(:));
im_Z  = imag(Z_eff(:));
sig_Z = max(dmod_Z(:), eps);

X = [ones(size(omega)), omega];
W = 1 ./ (sig_Z.^2);

% Re(Z_eff) = A_re + B_re * omega
th_re  = (X' * (W .* X)) \ (X' * (W .* re_Z));
cov_re = inv(X' * (W .* X));
re_fit = X * th_re;
res_re = re_Z - re_fit;

% Im(Z_eff) = A_im + B_im * omega
th_im  = (X' * (W .* X)) \ (X' * (W .* im_Z));
cov_im = inv(X' * (W .* X));
im_fit = X * th_im;
res_im = im_Z - im_fit;

fprintf('Re(Z): A = %.3e +/- %.2e Ohm, B = %.3e +/- %.2e Ohm*s/rad\n', ...
    th_re(1), sqrt(cov_re(1,1)), th_re(2), sqrt(cov_re(2,2)));
fprintf('Im(Z): A = %.3e +/- %.2e Ohm, B = %.3e +/- %.2e Ohm*s/rad\n', ...
    th_im(1), sqrt(cov_im(1,1)), th_im(2), sqrt(cov_im(2,2)));

figure('Name', 'Punto 3 - Fit lineari e residui Z_eff');
subplot(2, 2, 1);
errorbar(omega, re_Z, sig_Z, 'o', 'DisplayName', 'Dati'); hold on;
plot(omega, re_fit, '-', 'LineWidth', 1.5, 'DisplayName', 'Fit A + B\omega');
grid on; ylabel('Re(Z_{eff}) (\Omega)'); title('Parte reale vs \omega'); legend('Location', 'best');

subplot(2, 2, 3);
errorbar(omega, res_re, sig_Z, 'o'); yline(0, '--');
grid on; xlabel('\omega (rad/s)'); ylabel('Residuo Re (\Omega)');

subplot(2, 2, 2);
errorbar(omega, im_Z, sig_Z, 'o', 'DisplayName', 'Dati'); hold on;
plot(omega, im_fit, '-', 'LineWidth', 1.5, 'DisplayName', 'Fit A + B\omega');
grid on; ylabel('Im(Z_{eff}) (\Omega)'); title('Parte immaginaria vs \omega'); legend('Location', 'best');

subplot(2, 2, 4);
errorbar(omega, res_im, sig_Z, 'o'); yline(0, '--');
grid on; xlabel('\omega (rad/s)'); ylabel('Residuo Im (\Omega)');

%% Punto 4 - Diagramma di Bode complessivo Z_eff(f) per tutte le distanze
series = struct('label', {}, 'f', {}, 'Z_eff', {}, 'mod_Z', {}, 'dmod_Z', {}, ...
                'phi_Z', {}, 'dphi_Z', {}, 'A1', {}, 'A2', {});

series(1) = struct( ...
    'label', 'Vicini (rif.)', 'f', f_near(:), 'Z_eff', Z_eff(:), ...
    'mod_Z', mod_Z(:), 'dmod_Z', dmod_Z(:), 'phi_Z', phi_Z(:), 'dphi_Z', dphi_Z(:), ...
    'A1', A_lim(:), 'A2', A_out(:));

for k = 1:numel(d_dist_cm)
    [p_k, dp_k] = multiMultiFitSinePoly(f_d, dist_prefixes{k}, num_dist);

    A1_k = p_k(:,2,1); dA1_k = dp_k(:,2,1); phi1_k = unwrap(p_k(:,3,1)); dphi1_k = dp_k(:,3,1);
    A2_k = p_k(:,2,2); dA2_k = dp_k(:,2,2); phi2_k = unwrap(p_k(:,3,2)); dphi2_k = dp_k(:,3,2);

    w_k    = 2 * pi * f_d(:);
    Z_k    = R_LIM * ((A2_k .* exp(1i*phi2_k)) ./ (G_diff(w_k) .* (A1_k .* exp(1i*phi1_k))));
    mod_k  = abs(Z_k);
    phi_k  = unwrap(angle(Z_k));
    dmod_k = mod_k .* hypot(dA2_k ./ A2_k, dA1_k ./ A1_k);
    dphi_k = hypot(dphi2_k, dphi1_k);

    series(end + 1) = struct( ... %#ok<SAGROW>
        'label', sprintf('d = %g cm', d_dist_cm(k)), 'f', f_d(:), 'Z_eff', Z_k(:), ...
        'mod_Z', mod_k(:), 'dmod_Z', dmod_k(:), 'phi_Z', phi_k(:), 'dphi_Z', dphi_k(:), ...
        'A1', A1_k(:), 'A2', A2_k(:));
end

figure('Name', 'Punto 4 - Bode complessivo Z_eff(f)', 'Units', 'normalized', 'Position', [0.1 0.1 0.75 0.8]);
subplot(2, 1, 1); hold on;
for s = 1:numel(series)
    errorbar(series(s).f, series(s).mod_Z, series(s).dmod_Z, 'o-', 'LineWidth', 1.2, 'DisplayName', series(s).label);
end
set(gca, 'XScale', 'log', 'YScale', 'log'); grid on;
ylabel('|Z_{eff}| (\Omega)'); title('Diagramma di Bode complessivo di Z_{eff}(f)');
legend('Location', 'bestoutside');

subplot(2, 1, 2); hold on;
for s = 1:numel(series)
    errorbar(series(s).f, rad2deg(series(s).phi_Z), rad2deg(series(s).dphi_Z), 'o-', 'LineWidth', 1.2, 'DisplayName', series(s).label);
end
yline(90, '--k', 'HandleVisibility', 'off'); yline(-90, '--k', 'HandleVisibility', 'off');
set(gca, 'XScale', 'log'); grid on;
xlabel('Frequenza f (Hz)'); ylabel('\angle Z_{eff} (gradi)');
legend('Location', 'bestoutside');

%% Punto 5 - M_RS(d) in scala log-log e modello di dipolo
d_all_m  = [d_near_m, d_dist_cm .* 1e-2];
n_series = numel(series);
M_exp    = nan(n_series, 1);
dM_exp   = nan(n_series, 1);

for s = 1:n_series
    w_s   = 2 * pi * series(s).f(:);
    im_s  = imag(series(s).Z_eff(:));
    sig_s = max(series(s).dmod_Z(:), eps);

    X_s   = [ones(size(w_s)), w_s];
    W_s   = 1 ./ (sig_s.^2);
    th_s  = (X_s' * (W_s .* X_s)) \ (X_s' * (W_s .* im_s));
    cov_s = inv(X_s' * (W_s .* X_s));

    M_exp(s)  = abs(th_s(2));
    dM_exp(s) = sqrt(cov_s(2, 2));
    chi2_red  = sum(((im_s - X_s * th_s) ./ sig_s).^2) / max(numel(w_s) - 2, 1);

    fprintf('%-14s | d = %5.1f mm | M_RS = %.3e +/- %.2e H | chi2_red = %.2f\n', ...
        series(s).label, d_all_m(s)*1e3, M_exp(s), dM_exp(s), chi2_red);
end

mu0 = 4 * pi * 1e-7;
r_S = 8.75e-3; r_R = 8.75e-3; N_S = 30; N_R = 30; % sostituire con i valori misurati
M_dip_const = (mu0 / (2 * pi)) * N_S * N_R * (pi * r_S^2) * (pi * r_R^2);
d_grid_m    = logspace(log10(min(d_all_m)*0.8), log10(max(d_all_m)*1.2), 200);

figure('Name', 'Punto 5 - M_RS vs distanza (log-log)');
errorbar(d_all_m * 1e2, M_exp, dM_exp, 'o', 'LineWidth', 1.4, 'MarkerSize', 7, 'DisplayName', 'Dati sperimentali');
hold on;
loglog(d_grid_m * 1e2, M_dip_const ./ (d_grid_m.^3), '--', 'LineWidth', 1.4, 'DisplayName', 'Modello dipolo (\propto d^{-3})');
set(gca, 'XScale', 'log', 'YScale', 'log'); grid on;
xlabel('Distanza centro-centro d (cm)'); ylabel('M_{RS} (H)');
title('Induttanza mutua M_{RS} in funzione della distanza d');
legend('Location', 'best');

%% Punto 6 - Segnale V_OUT(t) a bassa ampiezza, fit e risoluzione statistica
s_low = numel(series); % distanza massima
[~, idx_f] = min(series(s_low).A2);
freq_sel   = series(s_low).f(idx_f);
w_sel      = 2 * pi * freq_sel;
prefix_sel = dist_prefixes{s_low - 1};

C_rep = zeros(num_dist, 1);
S_rep = zeros(num_dist, 1);
A_rep = zeros(num_dist, 1);

for kk = 1:num_dist
    fname = [prefix_sel, sprintf('%d', (idx_f - 1) * num_dist + kk)];
    [t_k, ~, V2_k] = get_rigol_csv(fname, 'no_talk');
    [wp, ~] = fit_sine_poly(t_k, V2_k, 0, freq_sel, 'nopl', 'nobs');
    C_rep(kk) = wp(2);
    S_rep(kk) = wp(3);
    A_rep(kk) = hypot(wp(2), wp(3));
    if kk == 1
        t_plot = t_k; V2_plot = V2_k; wp_plot = wp;
    end
end

std_C      = std(C_rep, 0);
std_S      = std(S_rep, 0);
sigma_quad = hypot(std_C, std_S);
I_S_sel    = series(s_low).A1(idx_f) / R_LIM;
dM_single  = sigma_quad / (w_sel * abs(G_diff(w_sel)) * I_S_sel);
dM_mean    = dM_single / sqrt(num_dist);

fprintf('f = %.0f Hz | <A_OUT> = %.3e V\n', freq_sel, mean(A_rep));
fprintf('std(C) = %.2f uV, std(S) = %.2f uV\n', std_C*1e6, std_S*1e6);
fprintf('dM_RS (singola misura) = %.3e H | dM_RS (media %d prove) = %.3e H\n', ...
    dM_single, num_dist, dM_mean);

t_ms  = (t_plot - t_plot(1)) * 1e3;
V_fit = wp_plot(1) + wp_plot(2) * cos(w_sel * t_plot) + wp_plot(3) * sin(w_sel * t_plot);

figure('Name', 'Punto 6 - V_OUT(t) bassa ampiezza e fit');
plot(t_ms, V2_plot * 1e3, '.', 'MarkerSize', 5, 'DisplayName', 'V_{OUT}(t) dati'); hold on;
plot(t_ms, V_fit * 1e3, '-', 'LineWidth', 1.5, 'DisplayName', 'Fit sinusoidale');
grid on; xlabel('Tempo relativo (ms)'); ylabel('V_{OUT} (mV)');
title(sprintf('V_{OUT}(t) a f = %.0f Hz (\\sigma_C = %.2f \\muV, \\sigma_S = %.2f \\muV)', ...
    freq_sel, std_C*1e6, std_S*1e6));
legend('Location', 'best');