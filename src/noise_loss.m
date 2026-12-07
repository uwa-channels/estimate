function [f, g, R] = noise_loss(beta, Rbar)
% NOISE_LOSS Squared error between a lag covariance and that of a mixing model.
%
% [F, G] = NOISE_LOSS(BETA, RBAR) returns the loss F of the Gaussian noise
% fit and its gradient G with respect to BETA:
%   F = sum over i, j, d of (RBAR(i, j, d+1) - R(i, j, d+1))^2, with
%   R(i, j, d+1) = sum over k, l of BETA(i, k, l) * BETA(j, k, l+d).
% R is the lag covariance (see lag_covariance.m) of the noise that noisegen
% of uwa-channels/matlab makes from the mixing coefficients BETA.
%
% [F, G, R] = NOISE_LOSS(BETA, RBAR) also returns R.
%
% F is the loss of the Gaussian noise model of NoiseModels.jl.  The sums
% over the lags are correlations, computed here with FFTs, and the gradient
% is in closed form:
%   G(a, b, m) = -2 * sum over j, d of E(a, j, d) * BETA(j, b, m+d)
%                -2 * sum over i, d of E(i, a, d) * BETA(i, b, m-d),
% with E = RBAR - R.
%
% Inputs:
%    beta                - Mixing coefficients (M-by-M-by-L+1).
%    Rbar                - Lag covariance to fit (M-by-M-by-L+1).
%
% Outputs:
%    f                   - Loss.
%    g                   - Gradient of f with respect to beta, of its size.
%    R                   - Lag covariance of the model (M-by-M-by-L+1).
%
% Example:
%    beta = randn(2, 2, 5);
%    [~, ~, R] = noise_loss(beta, zeros(2, 2, 5));   % covariance of the model
%
% Other m-files required: None.
% Subfunctions: None.
% Toolbox required: None.
% MAT-files required: None.
%
% See also: fit_noise.m, lag_covariance.m
%
% Author: Zhengnan Li, Claude (Fable 5.2)
% Email : uwa-channels@ofdm.link
%
% License: MIT
%
% Revision history:
%   - Dec.  6, 2026: Initial release.
%

L = size(beta, 3) - 1;
nfft = 2^nextpow2(2*L + 1);    % No aliasing of the lags -L to L
B = fft(beta, nfft, 3);
R = real(ifft(pagemtimes(conj(B), 'none', B, 'transpose'), [], 3));
R = R(:, :, 1:L+1);
E = Rbar - R;
f = sum(E.^2, 'all');
if nargout > 1
  Eh = fft(E, nfft, 3);
  G = real(ifft(pagemtimes(conj(Eh), B) + pagemtimes(Eh, 'transpose', B, 'none'), [], 3));
  g = -2 * G(:, :, 1:L+1);
end

end
