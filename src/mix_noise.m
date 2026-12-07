function x = mix_noise(z, beta)
% MIX_NOISE Mix white noise with the coefficients of a noise model.
%
% X = MIX_NOISE(Z, BETA) returns
%   X(n, i) = sum over j, k of BETA(i, j, k) * Z(n+k-1, j),
% as noisegen of uwa-channels/matlab does.
%
% Inputs:
%    z                   - White noise (num_samples+K-by-M).
%    beta                - Mixing coefficients (M-by-M-by-K).
%
% Outputs:
%    x                   - Mixed noise (num_samples-by-M).
%
% Example:
%    x = mix_noise(randn(1008, 2), 0.3 * randn(2, 2, 8));
%
% Other m-files required: None.
% Subfunctions: None.
% Toolbox required: None.
% MAT-files required: None.
%
% See also: fit_impulsive_noise.m, impulsive_loss.m
%
% Author: Zhengnan Li, Claude (Fable 5.2)
% Email : uwa-channels@ofdm.link
%
% License: MIT
%
% Revision history:
%   - Dec.  6, 2026: Initial release.
%

n = size(z, 1) - size(beta, 3);
x = zeros(n, size(beta, 1));
for k = 1:size(beta, 3)
  x = x + z(k:k+n-1, :) * beta(:, :, k).';
end

end
