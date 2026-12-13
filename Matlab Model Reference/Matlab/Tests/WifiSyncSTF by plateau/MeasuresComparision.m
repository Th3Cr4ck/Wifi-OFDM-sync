clearvars;

%% Parameters
Fs = 10e6;
Fc = 2.4e9;
Mary = 64;   % QAM order
M = 1;     % OFDM Symbols by frame
Nfft = 64;
GI = 16;
initialDelay = 200;  % Initial zeros
delayFactor = 4;
SNR_dB = 5:5:40;

CFO_norm = 1.2; % CFO normzalized by subcarrier spacing
trueCFO_Hz = CFO_norm*Fs/Nfft;
trueCFO = 2*pi*trueCFO_Hz/Fs;  % rad/sample

ACTIVE_TDL_CHANNEL = false;
ACTIVE_TGN_CHANNEL = true;

%% Channel Model
if ACTIVE_TDL_CHANNEL              
    v_kmh = 100.0;                % UE velocity in km/h
    c = physconst('lightspeed');  % speed of light in m/s
    v_ms = v_kmh * 1000/3600;     % convert to m/s
    Fd_max = (v_ms/c) * Fc;       % maximum Doppler frequency in Hz
    
    channel = nrTDLChannel;
    channel.DelayProfile = 'TDL-D';
    channel.DelaySpread = 400e-9;
    channel.MaximumDopplerShift = Fd_max;
    channel.SampleRate = Fs;
    channel.NumReceiveAntennas = 1;

    pathFilters = getPathFilters(channel).';
    offsetChannel = info(channel).ChannelFilterDelay;
end

if ACTIVE_TGN_CHANNEL
    v_kmh = 100.0;                % UE velocity in km/h
    channel = wlanTGnChannel;
    channel.DelayProfile = "Model-F";
    %tgn.LargeScaleFadingEffect = "Pathloss and shadowing";
    channel.SampleRate = Fs;
    channel.CarrierFrequency = Fc;
    channel.NumReceiveAntennas = 1;
    channel.PathGainsOutputPort = true;
    %channel.EnvironmentalSpeed = v_kmh;

    % Reinitialize filters and the randon number stream to the value of the
    % Seed property. This reuslts in the same channel realization.
    channel.RandomStream = "mt19937ar with seed";

    chInfo = info(channel);
    pathFilters = chInfo.ChannelFilterCoefficients;
    offsetChannel = chInfo.ChannelFilterDelay;
end

%% Generate preamble
preamShort = generatePreambleSTF();
preamLong = generatePreambleLTF();

% Normalize power
preamPower = 1;
scaleFactorShort = sqrt(preamPower) / sqrt(mean(abs(preamShort).^2));
scaleFactorLong = sqrt(preamPower) / sqrt(mean(abs(preamLong).^2));

preamShort = preamShort * scaleFactorShort;
preamLong = preamLong * scaleFactorLong;

%% Detection statistics, algorithms as black boxes (no function changes)
detFun   = {@WifiSyncSTFCombined, @WifiSyncSTFPlateau, @WifiSyncSTF};
algNames = {'Combined','Plateau','Diff'};
nAlg = numel(detFun);  nSNR = numel(SNR_dB);
nH0 = 20000;  nH1 = 2000;

frameLen = initialDelay + length(preamShort) + length(preamLong) ...
         + M*(GI+Nfft) + initialDelay/2;

%% H0: only noise -> Pfa (one number per algorithm)
nFA = zeros(1, nAlg);
for i = 1:nH0
    noise = (randn(1,frameLen) + 1j*randn(1,frameLen))/sqrt(2);
    for a = 1:nAlg
        Est = detFun{a}(noise, delayFactor);
        nFA(a) = nFA(a) + Est.syncSucceeded;
    end
end
Pfa = nFA / nH0;
fprintf('Pfa: Combined=%.2e  Plateau=%.2e  Diff=%.2e\n', Pfa);

%% H1: frame + channel + CFO + noise
nHit = zeros(nAlg, nSNR);  nWrong = zeros(nAlg, nSNR);  nMiss = zeros(nAlg, nSNR);
tErr = cell(nAlg, nSNR);                         % timing error when detected

for i = 1:nH1
    release(channel);  channel.Seed = i;         % independent channel per trial

    [payload, ~] = generatePayload(Nfft, Mary, M, GI);
    txFrame = [zeros(1,initialDelay), preamShort, preamLong, payload, ...
               zeros(1,initialDelay/2)];
    [rx0, ~] = channel(transpose(txFrame));  rx0 = transpose(rx0);

    trueLTFStart = initialDelay + length(preamShort) + 1 + offsetChannel;
    isiSamples = 5;
    validRange   = trueLTFStart-GI+1 + isiSamples : trueLTFStart;

    n   = 0:length(rx0)-1;
    rx0 = rx0 .* exp(1j*trueCFO*n);
    sigPow = mean(abs(rx0(initialDelay+1:end-initialDelay/2)).^2);

    for s = 1:nSNR
        rx = rx0 + sqrt(sigPow/10^(SNR_dB(s)/10)/2) * ...
             (randn(size(rx0)) + 1j*randn(size(rx0)));
        for a = 1:nAlg
            Est = detFun{a}(rx, delayFactor);
            if ~Est.syncSucceeded
                nMiss(a,s) = nMiss(a,s) + 1;
            else
                e = (Est.index - 4) - trueLTFStart;   % same -4 as your script
                tErr{a,s}(end+1) = e;
                if ismember(Est.index-4, validRange)
                    nHit(a,s) = nHit(a,s) + 1;
                else
                    nWrong(a,s) = nWrong(a,s) + 1;
                end
            end
        end
    end
end
Pd = nHit/nH1;  Pwrong = nWrong/nH1;  Pmiss = nMiss/nH1;

%% Plots
figure; hold on; grid on;
for a = 1:nAlg, plot(SNR_dB, Pd(a,:), '-o', 'LineWidth', 2, 'DisplayName', algNames{a}); end
xlabel('SNR (dB)'); ylabel('P_d (correct index)'); legend; title('Correct detection');

figure; hold on; grid on;
for a = 1:nAlg, plot(SNR_dB, Pwrong(a,:), '-s', 'LineWidth', 2, 'DisplayName', algNames{a}); end
xlabel('SNR (dB)'); ylabel('P(wrong index)'); legend; title('Detected at wrong index');

sPlot = 1;   % SNR to inspect timing error
figure; hold on; grid on;
for a = 1:nAlg
    histogram(tErr{a,sPlot}, -GI-8:6, 'Normalization','probability', ...
              'DisplayName', algNames{a}, 'FaceAlpha', 0.4);
end
xlabel('Timing error (samples)'); ylabel('Probability'); legend;
title(sprintf('Timing error, SNR = %d dB', SNR_dB(sPlot)));