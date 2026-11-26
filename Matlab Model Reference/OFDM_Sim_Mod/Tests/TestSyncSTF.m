addpath('..');
clc;
clear;
close all;

%% Parameters
Fs = 10e6;
Fc = 2.4e9;
Mary = 16;   % QAM order
M = 20;     % OFDM Symbols by frame
Nfft = 64;
GI = 16;
GI2 = 32;
initialDelay = 200;  % Initial zeros
SNR_dB = 5:5:50;
it = 2000;
delayFactor = 4;

syncFailedSTF = false(length(SNR_dB), it);
syncFailedLTF = false(length(SNR_dB), it);
BER = zeros(length(SNR_dB), it);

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
    %% Generate payload
    % 52 active subcarriers, excluding DC
    activeSubcarriers = [-26:-1 1:26];
    
    transmittedBits = round(rand(52*log2(Mary), 1));
    payloadSymbols = qammod(transmittedBits, Mary, ...
        'InputType', 'bit', 'UnitAveragePower', true).';
       
    X = zeros(1,Nfft);
    activeBins = mod(activeSubcarriers, Nfft) + 1;
    X(activeBins) = payloadSymbols;
    
    payloadUseful = ifft(X);               
               
    % Normalize power
    payloadScale = 1 / sqrt(mean(abs(payloadUseful).^2));
    payloadUseful = payloadUseful * payloadScale;        

    % Add CP
    payload = [payloadUseful(end-GI+1:end), payloadUseful];  
                        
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
        EstSTF = WifiSyncSTF(rxNoisy, delayFactor);
    
        if ~EstSTF.syncSucceeded
            syncFailedSTF(SNR == SNR_dB, i) = true;
            continue;
        end

        EstSTF.index=EstSTF.index-4; % Simulation only, see ChannelFilterDelay

        % Sync index must be a valid point for the fft
        validIndexRange = trueLTFStart-GI+1:trueLTFStart;
        if ~ismember(EstSTF.index, validIndexRange)
            EstSTF.syncSucceeded = false;
            syncFailedSTF(SNR == SNR_dB, i) = true;
            continue;
        end

        truePayloadStart = trueLTFStart + length(preamLong);
        payloadStart = EstSTF.index+160;

   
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
        
        % Estimate channel LMMSE
        H_hat = Yltf .* conj(Xltf) ./ (Xltf .* conj(Xltf)+1e-6);
        h_hat = ifft(H_hat);
        
        %% Equalization
        % Remove CP
        rxPayload = rxNoisy(payloadStart+GI : payloadStart+GI+Nfft-1);
        
        Y = fft(rxPayload, Nfft);
        
        % Zero-forcing equalization
        equalizedSymbols = Y(activeBins) ./ H_hat(activeBins);     
        equalizedSymbols = equalizedSymbols / payloadScale;
                
        % Constellation
        %scatter(real(equalizedSymbols), imag(equalizedSymbols));


        %% BER calculation
        detectedBits = qamdemod(equalizedSymbols(:), Mary, ...
            'OutputType', 'bit', 'UnitAveragePower', true);
 
        BER(SNR == SNR_dB, i) = mean(detectedBits ~= transmittedBits);

    end
end

%% Results 
figure;
ok = ~(syncFailedSTF | syncFailedLTF);
BERmean = sum(BER .* ok, 2) ./ max(sum(ok, 2), 1);
nonzeroElements = length(find(BERmean));
semilogy(SNR_dB(1:nonzeroElements), BERmean(1:nonzeroElements));
xlabel('SNR (dB)');
ylabel('BER');
grid on;

figure;
failRatio = sum(syncFailedLTF | syncFailedSTF, 2) ./it;
plot(SNR_dB, failRatio);
xlabel('SNR (dB)');
ylabel('Sync Failed Ratio');
title('Synchronization Failure Ratio');
grid on;