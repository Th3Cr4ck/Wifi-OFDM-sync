clc;
clear;
% close all;

%% Parameters
Fs = 10e6;
Fc = 2.4e9;
Nfft = 64;
GI = 16;
Mary = 16; % QAM Order
M = 1;
initialDelay = 200;  % Initial zeros
SNR_dB = 5;% 0:5:40;
it = 10000;
delayFactor = 4;

estIndexError = zeros(length(SNR_dB), it);
byDiff = zeros(length(SNR_dB), it);

ACTIVE_TDL_CHANNEL = false;
ACTIVE_TGN_CHANNEL = true;
RESET_CHANNEL = true;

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

    offsetChannel = info(channel).ChannelFilterDelay;
    isiSamples = 4;
elseif ACTIVE_TGN_CHANNEL
    channel = wlanTGnChannel;
    channel.DelayProfile = "Model-D";
    %tgn.LargeScaleFadingEffect = "Pathloss and shadowing";
    channel.SampleRate = Fs;
    channel.CarrierFrequency = Fc;
    channel.NumReceiveAntennas = 1;
    channel.PathGainsOutputPort = true;

    % Reinitialize filters and the randon number stream to the value of the
    % Seed property. This reuslts in the same channel realization.
    channel.RandomStream = "mt19937ar with seed";

    offsetChannel = info(channel).ChannelFilterDelay;
    isiSamples = 4; % Covers estimated 95% of energy at Model-F worst case
else
    offsetChannel = 0;
    isiSamples = 0;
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

for i = 1:it        
   [payload, payloadScale, transmittedBits] = generatePayload(Nfft, Mary, M, GI); 
                        
    %% Assemble transmitted frame
    txFrame = [zeros(1,initialDelay), ...
       preamShort, ...
       preamLong, ...
       payload, ...
       zeros(1, initialDelay/2)];

    %% TDL Channel
    if ACTIVE_TDL_CHANNEL || ACTIVE_TGN_CHANNEL  
        if RESET_CHANNEL
            release(channel);
            channel.Seed = i;   % same realizations for every SNR
        end            
        [rxFrame, pathGains] = channel(transpose(txFrame));
        trueSTFStart = initialDelay + 1 + offsetChannel;
        trueLTFStart = initialDelay + length(preamShort) + 1 + offsetChannel;
        rxFrame = transpose(rxFrame);
    else
        trueSTFStart = initialDelay + 1;
        trueLTFStart = initialDelay + length(preamShort) + 1;
        rxFrame = txFrame;
    end

    for SNR = SNR_dB                     
        %% Add noise
        activeSignal = rxFrame(initialDelay+1:end-initialDelay/2);
        signalPower = mean(abs(activeSignal).^2);
        noisePower = signalPower / 10^(SNR/10);
        
        noise = sqrt(noisePower/2) * ...
            (randn(1,length(rxFrame)) + 1j*randn(1, length(rxFrame)));
        
        rxNoisy = rxFrame + noise;
        
        %% Synchronization       
        [EstSTF, diffMethod] = WifiSyncSTFCombined(rxNoisy, delayFactor);
    
        if EstSTF.syncSucceeded            
            estIndexError(SNR == SNR_dB, i) = EstSTF.index - trueLTFStart;
            byDiff(SNR == SNR_dB, i) = diffMethod;
        else
            estIndexError(SNR == SNR_dB, i) = NaN;
            %byDiff(SNR == SNR_dB, i) = NaN;
            continue;
        end
       
    end
end

%% Results 
% Time estimation
figure;
plot(abs(rxNoisy));
hold on;

xline(trueSTFStart, '--g', 'STF start');
xline(trueLTFStart, '--r', 'LTF start');

if EstSTF.syncSucceeded
    xline(EstSTF.index, '--', 'LTF estimated index');
end

xlabel('Sample index');
ylabel('Magnitude');
title('802.11a frame: Synchronization');
grid on;
legend('Received signal', 'STF start', 'LTF Start', 'LTF Start Detected index');

% RMSE
rmseIndexError = sqrt(mean(estIndexError.^2, 2, 'omitnan'));
figure;
semilogy(SNR_dB, rmseIndexError, '-o');
xlabel('SNR (dB)');
ylabel('Timing RMSE (samples)');
grid on;
title('STF Timing Estimation Performance');

% Heatmap: error timing distribution
edges   = -14.5:1:6.5;                % centeder bins on -14 ... 6
centers = edges(1:end-1) + 0.5;

nSNR = length(SNR_dB);
P = zeros(nSNR, numel(centers));      % rows: SNR, cols: timing error

for k = 1:nSNR
    validErrors = estIndexError(k, ~isnan(estIndexError(k,:)));
    if isempty(validErrors), continue; end
    P(k,:) = histcounts(validErrors, edges, 'Normalization', 'probability');
end

figure;
imagesc(centers, SNR_dB, P);
set(gca, 'YDir', 'reverse');
colormap(turbo);
cb = colorbar;
cb.Label.String = 'Probability';

set(gca, 'XTick', centers);
if numel(SNR_dB) <= 20
    set(gca, 'YTick', SNR_dB);
end

xline(0.5, '--w', 'Error > 0', ...   % 0 mark
'LineWidth', 2, ...
'LabelVerticalAlignment', 'bottom', ...
'LabelHorizontalAlignment', 'right', ...
'FontWeight', 'bold');

xlabel('Timing error (samples)');
ylabel('SNR (dB)');
title('Timing error distribution vs SNR');


% 3D Histogram
% errorEdges = -10.5:1:10.5;
% errorCenters = errorEdges(1:end-1) + 0.5;
% 
% H = zeros(length(SNR_dB), length(errorCenters));
% 
% for k = 1:length(SNR_dB)
%     validErrors = estIndexError(k, ~isnan(estIndexError(k,:)));
% 
%     H(k,:) = histcounts(validErrors, errorEdges, ...
%         'Normalization', 'probability');
% end
% 
% 
% % Categorias: fallo, error negativo, error cero, error positivo
% outcomeProb = zeros(length(SNR_dB), 4);
% 
% for k = 1:length(SNR_dB)
%     e = estIndexError(k,:);
% 
%     failed = isnan(e);
%     valid = ~failed;
% 
%     outcomeProb(k,1) = sum(failed) / it;
%     outcomeProb(k,2) = sum(e(valid) > 0) / it;
%     outcomeProb(k,3) = sum(e(valid) == 0) / it;
%     outcomeProb(k,4) = sum(e(valid) < 0) / it;   
% 
% end
% 
% figure;
% bar3(outcomeProb);
% 
% xlabel('Results');
% ylabel('SNR (dB)');
% zlabel('Probability');
% title('Synchronization results distribution');
% grid on;
% 
% ax = gca;
% ax.XTick = 1:4;
% ax.XTickLabel = {'Detection failed','Positive error','Exact','Negative error'};
% ax.YTick = 1:length(SNR_dB);
% ax.YTickLabel = SNR_dB;

% Categorias: fallo + indice erroneo, exito
% outcomeProb = zeros(length(SNR_dB), 2);
% 
% for k = 1:length(SNR_dB)
%     e = estIndexError(k,:);
%     freeISIErrorRange = -GI+1:0;
% 
%     failed = isnan(e) | ~ismember(e, freeISIErrorRange);
%     valid = ~failed;
% 
%     outcomeProb(k,1) = sum(failed) / it;
%     outcomeProb(k,2) = sum(valid) / it;
% end
% 
% figure;
% bar3(outcomeProb);
% 
% xlabel('Results');
% ylabel('SNR (dB)');
% zlabel('Probability');
% title('Synchronization results distribution');
% grid on;
% 
% ax = gca;
% ax.XTick = 1:2;
% ax.XTickLabel = {'Fail', 'Succeed'};
% ax.YTick = 1:length(SNR_dB);
% ax.YTickLabel = SNR_dB;
% 
freeISIErrorRange = -GI+1+isiSamples:0;
outcomeProb = zeros(length(SNR_dB), 3);

for k = 1:length(SNR_dB)
    e = estIndexError(k,:);

    detectionFail = isnan(e);
    falsePositive = ~detectionFail & ~ismember(e, freeISIErrorRange);
    syncSuccess = ~detectionFail & ~falsePositive;

    outcomeProb(k,1) = sum(detectionFail) / it;
    outcomeProb(k,2) = sum(falsePositive) / it;
    outcomeProb(k,3) = sum(syncSuccess) / it;
end

% Stacked outcome probability
figure;
bar(SNR_dB, outcomeProb, 'stacked');
%bar(SNR_dB, outcomeProb);

xlabel('SNR (dB)');
ylabel('Probability');
title('Synchronization outcome distribution');
legend('Detection failure', 'False positive', ...
       'Successful synchronization', 'Location', 'northeast');
ylim([0 1]);
grid on;

% Sync error rate
figure;
idx5db = find(SNR_dB >= 5);
plot(SNR_dB(idx5db), outcomeProb(idx5db,1), '-o', ...
    'LineWidth', 1.5, 'DisplayName', 'Detection failure');
hold on;
plot(SNR_dB(idx5db), outcomeProb(idx5db,2), '-s', ...
    'LineWidth', 1.5, 'DisplayName', 'False positive');
plot(SNR_dB(idx5db), outcomeProb(idx5db,1) + outcomeProb(idx5db,2), '-^', ...
    'LineWidth', 1.5, 'DisplayName', 'Total synchronization failure');

xlabel('SNR (dB)');
ylabel('Probability');
title('Synchronization error rates');
legend('Location', 'northeast');
grid on;

% Error by diff and plateau
dbIdx = find(SNR_dB == 5);
byPlatIdxs = find(~byDiff(dbIdx, :));
byDiffIdxs = find(byDiff(dbIdx, :));
validErrors = estIndexError(dbIdx, ~isnan(estIndexError(2,:)));
minVal = floor(min(validErrors));
maxVal = ceil(max(validErrors));
binEdges = (minVal-0.5):1:(maxVal+0.5);

figure; histogram(estIndexError(dbIdx, byPlatIdxs), binEdges, 'Normalization', 'probability');
title('Error by Plateau 5 dB SNR');

figure; histogram(estIndexError(dbIdx, byDiffIdxs), binEdges, 'Normalization', 'probability');
title('Error by Diff 5 dB SNR');

% Histograma por SNR
n  = length(SNR_dB);
nc = ceil(sqrt(n));
nr = ceil(n/nc);

figure;
for i = 1:n
    subplot(nr, nc, i);

    % --- Mín/máx locales de esta fila ---
    lo = floor(min(estIndexError(i,:)));
    hi = ceil(max(estIndexError(i,:)));
    edges = (lo - 0.5) : 1 : (hi + 0.5);   % un bin por entero en [lo, hi]

    histogram(estIndexError(i,:), 'BinEdges', edges);
    title(sprintf('SNR = %g dB', SNR_dB(i)));
    xlabel('Error'); ylabel('Conteo');
    xlim([lo-0.5, hi+0.5]);
    xticks(lo:hi);
    grid on;
end
sgtitle('Histogramas Monte Carlo por SNR');

%% Functions
function preamLong = generatePreambleLTF()
    k = -26:26;
    L = [1 1 -1 -1 1 1 -1 1 -1 1 1 1 1 1 1 -1 -1 1 1 -1 1 -1 1 1 1 1 ...
         0 ...
         1 -1 -1 1 1 -1 1 -1 1 -1 -1 -1 -1 -1 1 1 -1 -1 1 -1 1 -1 1 1 1 1];
    
    Lfft = zeros(1,64);

    % Suportadoras negativas: k = -26:-1
    Lfft(39:64) = L(1:26);
    % Suportadoras positivas: k = 1:26
    Lfft(2:27) = L(28:53);
    % Subportadora en DC: k = 0
    Lfft(1) = L(27);
    
    l64  = ifft(Lfft);
    GI2 = 32;
    preamLong = [l64(GI2+1:64) l64 l64];    % GI2 + T1 + T2 = 160 muestras
end

function preamShort = generatePreambleSTF()
    k = [-24 -20 -16 -12 -8 -4 4 8 12 16 20 24];
    vals = (1+1j) * [1 -1 1 -1 -1 1 -1 -1 1 1 1 1];
    
    % The multiplication by a factor of √(13/6) is in order to normalize 
    % the average power of the resulting OFDM symbol, which utilizes 
    % 12 out of 52 subcarriers.
    vals = vals * sqrt(13/6);
   
    S = zeros(1,64);

    % Mapear subportadoras negativas y positivas
    S(64 + k(k < 0) + 1) = vals(k < 0);
    S(k(k > 0) + 1) = vals(k > 0);
    
    s64   = ifft(S);                       % 64 muestras, periodo de 16
    preamShort = repmat(s64(1:16), 1, 10); % 160 muestras
end


