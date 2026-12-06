addpath("../../");
clc;
clear;
%close all;

%% Parameters
Fs = 10e6;
Fc = 2.4e9;
Mary = 16; % QAM order
M = 5;     % OFDM Symbols by frame
Nfft = 64;
GI = 16;
GI2 = 32;
initialDelay = 200;  % Initial zeros
SNR_dB = 5:5:40;
it = 10000;
delayFactor = 4;

syncFailedSTF = false(3, length(SNR_dB), it);
BER = nan(3, length(SNR_dB), it);

ACTIVE_TDL_CHANNEL = true;
ACTIVE_TGN_CHANNEL = false;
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

for i = 1:it        
   [payload, payloadScale] = generatePayload(Nfft, Mary, M, GI);
                        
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

        % Build Channel Response
            % payloadStartTx = initialDelay + length(preamShort) + length(preamLong) + 1;
            % idx  = payloadStartTx : payloadStartTx + length(payload) - 1;
            % g    = pathGains(idx(round(end/2)), :, 1, 1);        % ganancias a mitad del símbolo
            % 
            % m = 0:size(pathFilters,2)-1;  % indices de tap del filtro
            % k = (0:Nfft-1).';
            % E = exp(-1j*2*pi*k*(m - offsetChannel)/Nfft); % Nfft x Nh
            % H_true = ((E * pathFilters.') * g(:)).';      % 1 x Nfft;
            % 
            % mask = false(1, Nfft);
            % mask(activeBins) = 1;
            % H_true_same = H_true(:).';
            % H_true_same(~mask) = 0;
    else
        offsetChannel = 0;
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
        for k = 1:3
            if k == 1
                EstSTF = WifiSyncSTFCombined(rxNoisy, delayFactor);
            elseif k == 2
                EstSTF = WifiSyncSTFPlateau(rxNoisy, delayFactor);
            else
                EstSTF = WifiSyncSTF(rxNoisy, delayFactor);
            end

            if ~EstSTF.syncSucceeded
                syncFailedSTF(k, SNR == SNR_dB, i) = true;
                continue;
            end
    
            EstSTF.index=EstSTF.index-4; % Simulation only, see ChannelFilterDelay
    
            % Sync index must be a valid point for the fft
            validIndexRange = trueLTFStart-GI+1:trueLTFStart;
            if ~ismember(EstSTF.index, validIndexRange)
                EstSTF.syncSucceeded = false;
                syncFailedSTF(k, SNR == SNR_dB, i) = true;         
                %continue;
            end
    
            % Correct CFO
            % n = 0:length(rxFrame)-1;
            % rxNoisy = rxNoisy .* exp(-1j*EstSTF.cfo*n);
    
            truePayloadStart = trueLTFStart + length(preamLong);
            payloadStart = EstSTF.index+160;
    
            symbolLen = GI + Nfft;
            if payloadStart + M*symbolLen > length(rxNoisy)
                syncFailedSTF(k, SNR == SNR_dB, i) = true;   
                continue;
            end
       
            %% Channel estimation using LTF
            ltfStart = EstSTF.index;  % Start of LTF, including GI2
                   
            % Extract the two LTF symbols
            ltf1 = rxNoisy(ltfStart+GI2 : ltfStart+GI2+Nfft-1);
            ltf2 = rxNoisy(ltfStart+GI2+Nfft : ltfStart+GI2+2*Nfft-1);
            
            Yltf1 = fft(ltf1, Nfft);
            Yltf2 = fft(ltf2, Nfft);
            
            % Average obth LTF symbols
            Yltf = (Yltf1 + Yltf2) / 2;
    
            % Known transmitted LTF in frequency domain
            Xltf = fft(preamLong(GI2+1:GI2+Nfft), Nfft);
            
            % Estimate channel LMMSE-like
            H_hat = Yltf .* conj(Xltf) ./ (Xltf .* conj(Xltf)+1e-6);
            h_hat = ifft(H_hat);
            
            %% Equalization
            % Remove CP
            rxPayload = rxNoisy(payloadStart : payloadStart + M*symbolLen - 1);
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
     
            BER(k, SNR == SNR_dB, i) = mean(detectedBits ~= transmittedBits);

        end
    end
end

%% Results 
figure;
ok = ~syncFailedSTF;
BERok = BER .* ok;
BERcombined = mean(squeeze(BERok(1, :, :)), 2, 'omitnan');
BERplateau = mean(squeeze(BERok(2, :, :)), 2, 'omitnan');
BERdiff = mean(squeeze(BERok(3, :, :)), 2, 'omitnan');

semilogy(SNR_dB, BERcombined, 'LineWidth', 2, 'DisplayName', 'Combined'); 
hold on;
semilogy(SNR_dB, BERplateau, 'LineWidth', 2, 'DisplayName', 'Plateau');
semilogy(SNR_dB, BERdiff, 'LineWidth', 2, 'DisplayName', 'Diff');
xlabel('SNR (dB)');
ylabel('BER');
grid on;
legend;

% figure;
% failRatio = sum(syncFailedLTF | syncFailedSTF, 2) ./it;
% plot(SNR_dB, failRatio);
% xlabel('SNR (dB)');
% ylabel('Sync Failed Ratio');
% title('Synchronization Failure Ratio');
% grid on;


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