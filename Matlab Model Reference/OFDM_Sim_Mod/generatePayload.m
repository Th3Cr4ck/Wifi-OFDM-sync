function [payload, payloadScale] = generatePayload(Nfft,Mary,M,CP)
%GENERATEPAYLOAD Generate an OFDM data payload with cyclic prefix.
%
%   [payload, payloadScale] = GENERATEPAYLOAD(Nfft, Mary, M) builds M
%   OFDM data symbols using 52 active subcarriers (indices -26:-1 and
%   1:26, DC excluded) mapped onto an Nfft-point IFFT grid. Random bits
%   are modulated with Mary-QAM (unit average power), converted to the
%   time domain, normalized to unit average power, and prefixed with a
%   cyclic prefix of CP samples.
%
%   Inputs:
%       Nfft - IFFT/FFT size (e.g., 64 for IEEE 802.11a/g/n at 20 MHz).
%       Mary - QAM modulation order (e.g., 4, 16, 64).
%       M    - Number of OFDM data symbols to generate.
%
%   Outputs:
%       payload      - 1 x (M*(CP+Nfft)) row vector with the
%                      time-domain payload, symbols concatenated in
%                      order, each one preceded by its cyclic prefix.
%       payloadScale - Scalar normalization factor applied to the IFFT
%                      output so that its average power is 1. Multiply
%                      the received signal by 1/payloadScale (or reuse
%                      it at the receiver) to recover the oriCPnal
%                      amplitude reference.
%
%   Notes:
%       - The transmitted bits are random (uniform) and are not returned.
%       - Requires the Communications Toolbox (qammod).
%       - CP (cyclic prefix length in samples) is used but not defined
%         inside this function.
%

% 52 active subcarriers, excluding DC
activeSubcarriers = [-26:-1 1:26];
activeBins = mod(activeSubcarriers, Nfft) + 1;
nSubcarriers = length(activeSubcarriers);

transmittedBits = round(rand(nSubcarriers*log2(Mary)*M, 1));
payloadSymbols = qammod(transmittedBits, Mary, ...
    'InputType', 'bit', 'UnitAveragePower', true);
payloadSymbols = reshape(payloadSymbols, nSubcarriers, M); % 52 x M
   
X = zeros(Nfft, M);    
X(activeBins, :) = payloadSymbols;

payloadUseful = ifft(X, Nfft, 1);               
           
% Normalize power
payloadScale = 1 / sqrt(mean(abs(payloadUseful(:)).^2));
payloadUseful = payloadUseful * payloadScale;        

% Add CP
payloadCP = [payloadUseful(end-CP+1:end, :); payloadUseful]; % (CP+Nfft) x M
payload = payloadCP(:).'; % 1 x M*(CP+Nfft)