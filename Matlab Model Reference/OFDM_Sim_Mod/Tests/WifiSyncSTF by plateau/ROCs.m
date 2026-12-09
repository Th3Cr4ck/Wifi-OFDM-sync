clearvars;

%% Parameters
Fs = 10e6;
Fc = 2.4e9;
Mary = 64;   % QAM order
M = 3;     % OFDM Symbols by frame
Nfft = 64;
GI = 16;
initialDelay = 200;  % Initial zeros
delayFactor = 4;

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
    isiSamples = 4;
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
    isiSamples = 4;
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

%% ROC / detection statistics (STF detectors as black boxes)
detFun   = {@WifiSyncSTFCombined, @WifiSyncSTFPlateau, @WifiSyncSTF};
algNames = {'Combined','Plateau','Diff'};
thrList  = 0.25:0.02:0.50;
nAlg = numel(detFun);  G = numel(thrList);
nH0 = 5000;  nH1 = 2000;  SNR_roc = 5;

frameLen = initialDelay + length(preamShort) + length(preamLong) ...
         + M*(GI+Nfft) + initialDelay/2;

%% H0: only noise
nFA = zeros(nAlg, G);
for i = 1:nH0
    noise = (randn(1,frameLen) + 1j*randn(1,frameLen))/sqrt(2);
    for a = 1:nAlg
        for g = 1:G
            Est = detFun{a}(noise, delayFactor, thrList(g));
            nFA(a,g) = nFA(a,g) + Est.syncSucceeded;
        end
    end
end
Pfa = nFA / nH0;

%% H1: frame + channel + CFO + noise
nHit = zeros(nAlg,G);  nWrong = zeros(nAlg,G);
for i = 1:nH1
    release(channel);  channel.Seed = i;          % independent channel per trial

    [payload, ~] = generatePayload(Nfft, Mary, M, GI);
    txFrame = [zeros(1,initialDelay), preamShort, preamLong, payload, ...
               zeros(1,initialDelay/2)];
    [rx, ~] = channel(transpose(txFrame));  rx = transpose(rx);

    trueLTFStart = initialDelay + length(preamShort) + 1 + offsetChannel;
    validRange   = trueLTFStart-GI+1+isiSamples : trueLTFStart;

    n  = 0:length(rx)-1;
    rx = rx .* exp(1j*trueCFO*n);
    sigPow = mean(abs(rx(initialDelay+1:end-initialDelay/2)).^2);
    rx = rx + sqrt(sigPow/10^(SNR_roc/10)/2) * ...
         (randn(size(rx)) + 1j*randn(size(rx)));

    for a = 1:nAlg
        for g = 1:G
            Est = detFun{a}(rx, delayFactor, thrList(g));
            if Est.syncSucceeded
                if ismember(Est.index, validRange)
                    nHit(a,g)   = nHit(a,g) + 1;      % correct
                else
                    nWrong(a,g) = nWrong(a,g) + 1;    % detected, wrong index
                end
            end                                       % else: miss
        end
    end
end
Pd = nHit/nH1;   Pwrong = nWrong/nH1;

%% Plots
figure; hold on; grid on;
for a = 1:nAlg
    plot(Pfa(a,:), Pd(a,:), '-o', 'LineWidth', 2, 'DisplayName', algNames{a});
end
set(gca,'XScale','log'); xlabel('P_{fa} (noise only, per frame)'); ylabel('P_d');
title(sprintf('ROC, SNR = %d dB', SNR_roc)); legend;

figure; hold on; grid on;
for a = 1:nAlg
    plot(thrList, Pwrong(a,:), '-s', 'LineWidth', 2, 'DisplayName', algNames{a});
end
xlabel('Plateau threshold'); ylabel('P(detected at wrong index)'); legend;
title(sprintf('Wrong-index detections, SNR = %d dB', SNR_roc));