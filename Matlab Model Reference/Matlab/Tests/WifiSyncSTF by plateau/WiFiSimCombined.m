addpath("../..");
clear;
close all;
clc;

%% Parameters
Fs = 10e6;
Fc = 2.4e9;
Mary = 64;   % QAM order
M = 2;     % OFDM Symbols by frame
Nfft = 64;
GI = 16;
GI2 = 32;
SNR_dB = 40;% 5:5:40;
initialDelay = 200;  % Initial zeros
iter = 10000;
delayFactor = 4;

CFO_norm = 1.2; % CFO normzalized by subcarrier spacing
trueCFO_Hz = CFO_norm*Fs/Nfft;
trueCFO = 2*pi*trueCFO_Hz/Fs;  % rad/sample

ACTIVE_TDL_CHANNEL = false;
ACTIVE_TGN_CHANNEL = false;
RESET_CHANNEL = false;

syncFailedSTF = false(4, length(SNR_dB), iter);
syncFailedLTF = false(4, length(SNR_dB), iter);
BER = nan(4, length(SNR_dB), iter);

%% Generate preamble
preamShort = generatePreambleSTF();
preamLong = generatePreambleLTF();

% Normalize power
preamPower = 1;
scaleFactorShort = sqrt(preamPower) / sqrt(mean(abs(preamShort).^2));
scaleFactorLong = sqrt(preamPower) / sqrt(mean(abs(preamLong).^2));

preamShort = preamShort * scaleFactorShort;
preamLong = preamLong * scaleFactorLong;

activeSubcarriers = [-26:-1 1:26];
activeBins = mod(activeSubcarriers, Nfft) + 1;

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
elseif ACTIVE_TGN_CHANNEL
    v_kmh = 100.0;                % UE velocity in km/h
    channel = wlanTGnChannel;
    channel.DelayProfile = "Model-D";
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
    isiSamples = 4; % Covers estimated 95% of energy at Model-F worst case
else
    offsetChannel = 0;
    isiSamples = 0;
end


for i = 1:iter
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
            release(channel);   % Uncontinuous channel stream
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
 
    %% Apply CFO
    n = 0:length(rxFrame)-1;
    rxFrame = rxFrame .* exp(1j*trueCFO*n);

    for l = 1:length(SNR_dB)
    lSNR = SNR_dB(l);        
        %% Add noise
        activeSignal = rxFrame(initialDelay+1:end-initialDelay/2);
        signalPower = mean(abs(activeSignal).^2);
        noisePower = signalPower / 10^(lSNR/10);
        
        noise = sqrt(noisePower/2) * ...
            (randn(1,length(rxFrame)) + 1j*randn(1, length(rxFrame)));
        
        rxNoisy = rxFrame + noise;
                      
        %% STF synchronization
        for k = 1:4
            if k == 1
                EstSTF = WifiSyncSTFCombined(rxNoisy, delayFactor);
            elseif k == 2
                EstSTF = WifiSyncSTFPlateau(rxNoisy, delayFactor);
            elseif k == 3
                EstSTF = WifiSyncSTF(rxNoisy, delayFactor);
            else
                EstSTF.syncSucceeded = true;
                EstSTF.index = trueLTFStart;
                EstSTF.cfo = trueCFO;
            end

            if ~EstSTF.syncSucceeded
                syncFailedSTF(k, l, i) = true;
                continue;
            end
    
            % Sync index must be a valid point for the fft
            validIndexRange = trueLTFStart-GI+1+isiSamples:trueLTFStart;
            if ~ismember(EstSTF.index, validIndexRange)
                EstSTF.syncSucceeded = false;
                syncFailedSTF(k, l, i) = true;         
                continue;
            end
        
            EstSTF.index=EstSTF.index-4; % Simulation only, see ChannelFilterDelay

            truePayloadStart = trueLTFStart + length(preamLong);
            payloadStart = EstSTF.index+160;

            symbolLen = GI + Nfft;
            if payloadStart + M*symbolLen > length(rxNoisy)
                syncFailedSTF(k, l, i) = true;
                continue;
            end

            % Correct coarse CFO
            % rxFrameCoarseCorrected = rxFrame .* exp(-1j*EstSTF.cfo*n);            
            
            %% LTF synchronization          
            EstLTF = WifiSyncLTF(transpose(rxNoisy(EstSTF.index:end)));
            
            if ~EstLTF.syncSucceeded
                syncFailedLTF(k, l, i) = true;                                         
            end

            % Correct coarse + fine CFO
            intCFO_norm = round((EstSTF.cfo - EstLTF.cfo)/(2*pi/Nfft));
            estCFO = EstLTF.cfo + intCFO_norm * (2*pi/Nfft);        
            rxCorrected = rxNoisy .* exp(-1j*estCFO*n);

            %% Channel estimation using LTF
            ltfStart = EstSTF.index;  % Start of LTF, including GI2
                   
            % Extract the two LTF symbols
            ltf1 = rxCorrected(ltfStart+GI2 : ltfStart+GI2+Nfft-1);
            ltf2 = rxCorrected(ltfStart+GI2+Nfft : ltfStart+GI2+2*Nfft-1);
            
            Yltf1 = fft(ltf1, Nfft);
            Yltf2 = fft(ltf2, Nfft);
            
            % Average obth LTF symbols
            Yltf = (Yltf1 + Yltf2) / 2;
    
            % Known transmitted LTF in frequency domain
            Xltf = fft(preamLong(GI2+1:GI2+Nfft), Nfft);
            
            % Estimate channel LMMSE
            H_hat = Yltf .* conj(Xltf) ./ (Xltf .* conj(Xltf)+1e-6);
    
            %% Equalization                       
            % Remove CP
            rxPayload = rxCorrected(payloadStart : payloadStart + M*symbolLen - 1);
            rxPayload = reshape(rxPayload, symbolLen, M);
            rxPayload = rxPayload(GI+1:end, :); % Nfft x M
            
            Y = fft(rxPayload, Nfft, 1);
            
            % Zero-forcing equalization  
            Hcol = H_hat(activeBins).';
            equalizedSymbols = Y(activeBins, :) ./ (Hcol + 1e-6);  % 52 x M
            equalizedSymbols = equalizedSymbols / payloadScale;

            % Constellation
            %scatter(real(equalizedSymbols), imag(equalizedSymbols));
        
            %% BER calculation
            detectedBits = qamdemod(equalizedSymbols(:), Mary, ...
            'OutputType', 'bit', 'UnitAveragePower', true);
 
            BER(k, l, i) = mean(detectedBits ~= transmittedBits);
        end
    end
end


%% Plot received signal and detection index
figure;
plot(abs(rxCorrected));
hold on;

xline(trueSTFStart, '--g', 'STF start');
xline(trueLTFStart, '--', 'LTF start')

if EstSTF.syncSucceeded
    xline(EstSTF.index, '--r', 'LTF start detected');
end

xlabel('Sample index');
ylabel('Magnitude');
title('802.11a frame: Synchronization');
grid on;
legend('Received signal', 'STF start', 'LTF start', 'LTF Detected index');

figure;
ok = ~(syncFailedSTF | syncFailedLTF);
BERok = BER .* ok;
BERcombined = mean(squeeze(BERok(1, :, :)), 2, 'omitnan');
BERplateau = mean(squeeze(BERok(2, :, :)), 2, 'omitnan');
BERdiff = mean(squeeze(BERok(3, :, :)), 2, 'omitnan');
BERtrue = mean(squeeze(BERok(4, :, :)), 2, 'omitnan');

semilogy(SNR_dB, BERcombined, 'LineWidth', 2, 'Marker', 'square','Color', 'r', 'DisplayName', 'Mix'); 
hold on;
semilogy(SNR_dB, BERplateau, 'LineWidth', 2, 'Marker', 'o', 'Color', [1 0.5 0], 'DisplayName', 'Plateau');
semilogy(SNR_dB, BERdiff, 'LineWidth', 2, 'Marker', '^', 'Color', [0 0.7 0],'DisplayName', 'Diff');
semilogy(SNR_dB, BERtrue, 'LineWidth', 2,'Marker', '+', 'Color', [0.59 0 0.83],'DisplayName', 'True');
xlabel('SNR (dB)');
ylabel('BER');
grid on;
legend;
