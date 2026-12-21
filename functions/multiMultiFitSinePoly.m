% [params, dParams] = multiMultiFitSinePoly(freqs, path, numPerFreq)
%
% Iterates over N frequencies in freqs, loads paired oscilloscope traces
% (V1, V2) from path/<ii> via get_rigol_csv, and fits each channel to a
% single sinusoid at freqs(ii) (zero polynomial order) via fit_sine_poly.
% Converts quadrature coefficients (C, S) into amplitude A and phase phi,
% propagating uncorrelated uncertainties dC and dS into dA and dPhi.
%
% files have to be <name>1 - <name>(numPerFreq*N)
%
% inputs:   freqs   vector of frequencies in Hz (length N)
%           path    base path prefix or directory string for CSV files (ex:
%           "folder/file_" for files named "file_1", "file_2",...)
%           numPerFreq number of files per frequency
%
% output:   params  (N x 3 x 2) array: [freqs(ii), A, phi]
%                     dim 1: frequency index ii (1..N)
%                     dim 2: [freq, amplitude, phase (rad)]
%                     dim 3: channel index jj (1 for V1, 2 for V2)
%           dParams (N x 3 x 2) array: [0, dA, dPhi]
%                     propagated uncertainties for params (0 for freq)
%
% notes:    Assumes fit_sine_poly returns [a0; C; S] for polyord = 0 and
%           negligible covariance between C and S.


function [params, dParams] = multiMultiFitSinePoly(freqs, path_, numPerFreq)
N = length(freqs);

params = zeros(N, 3, 2);
dParams = zeros(N, 3, 2);
for ii = 1:N
    subParams = zeros(numPerFreq, 3, 2);
    for kk = 1:numPerFreq
        filename = strcat(path_, sprintf('%d', (ii-1)*numPerFreq + kk));
        [t, V1, V2] = get_rigol_csv(filename, 'no_talk');
        V = [V1 V2];
        for jj = 1:2
            [waveParams, ~] = fit_sine_poly(t, V(:, jj), 0, freqs(ii), 'nopl', 'nobs');
            C = waveParams(2);
            S = waveParams(3);
    
            A = sqrt(C^2 + S^2);
            phi = atan2(C, S);
    
            subParams(kk, :, jj) = [freqs(ii) A phi];
        end
    end

    params(ii, :, :) = mean(subParams, 1);
    dParams(ii, :, :) = std(subParams, 0, 1);
end