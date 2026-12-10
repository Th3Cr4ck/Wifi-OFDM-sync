function [EstVals, syncMetric, diffSyncM] = WifiSyncSTFPlateau(rxSignal, delayFactor)
%% Parameters
L = 16;
PLATEAU_THRESHOLD = 0.35;
MIN_POWER_THRESHOLD = 0.001;
MIN_ENERGY_THRESHOLD = 0.1;

%% Return values
EstVals = struct;
EstVals.index = 0; % Index of LTF start
EstVals.syncSucceeded = false;
EstVals.cfo = 0; % rad/sample

%% Metrics
if length(rxSignal) < 2*L
    return;
end

% Non causal rxx
rxxNoncausal = zeros(length(rxSignal), 1);
for d = 0:(length(rxSignal) - 2*L - 1)
    if d == 0
        rxxNoncausal(d+1) = 0;
        % for m = 0:L-1
        %     rxx(d+1) = rxx(d+1) + rxSignal(d+m+1) * conj(rxSignal(d+m+L+1));
        % end
    else
        rxxNoncausal(d+1) = rxxNoncausal(d) + ...
            rxSignal(d+L) * conj(rxSignal(d+2*L)) - ...
            rxSignal(d) * conj(rxSignal(d+L));
    end
end

% Causal rxx
rxxCausal = zeros(length(rxSignal) + L, 1);
for d = 0:(length(rxSignal) - 1)
    if d < L
        rxxCausal(d+1) = 0;        
    elseif d < 2*L
        rxxCausal(d+1) = rxxCausal(d) + ...
            rxSignal(d+1) * conj(rxSignal(d-L+1));
    else
        rxxCausal(d+1) = rxxCausal(d) + ...
            rxSignal(d+1) * conj(rxSignal(d-L+1)) - ...
            rxSignal(d-L+1) * conj(rxSignal(d-2*L+1));
    end
end


% Non causal pxx
pxxNoncausal = zeros(length(rxSignal), 1);
for d = 0:(length(rxSignal) - 2*L - 1)
    if d == 0
        pxxNoncausal(d+1) = 0;
        % for m = 0:L-1
        %     rxx(d+1) = rxx(d+1) + rxSignal(d+m+1) * conj(rxSignal(d+m+L+1));
        % end
    else
        pxxNoncausal(d+1) = pxxNoncausal(d) + ...
            abs(rxSignal(d+2*L))^2 - ...
            abs(rxSignal(d+L))^2;
    end
end

% Causal pxx
pxxCausal = zeros(length(rxSignal) + 2*L, 1);
for d = 0:(length(rxSignal) - 1)
    if d == 0
        pxxCausal(d+1) = 0;        
    elseif d < L
        pxxCausal(d+1) = pxxCausal(d) + abs(rxSignal(d+1))^2;
    else
        pxxCausal(d+1) = pxxCausal(d) + abs(rxSignal(d+1))^2 - ...
            abs(rxSignal(d-L+1))^2;            
    end
end

delayedRxSignal = delayseq(rxSignal, L); % RxSignal_{m-16}
autocorrSignal = rxSignal .* conj(delayedRxSignal); 
powerSignal = abs(rxSignal).^2;

corrFilter = ones(L,1);
autocorrMetric = filter(corrFilter, 1, autocorrSignal);
powerMetric = filter(corrFilter, 1, powerSignal);
powerMetricDelayed = delayseq(powerMetric, L);

syncMetric = abs(autocorrMetric).^2 ./ ...
    max(powerMetric .* powerMetricDelayed, MIN_POWER_THRESHOLD);
syncMetric2 = syncMetric;
syncMetric2(powerMetric < MIN_ENERGY_THRESHOLD) = 0;


figure; plot(syncMetric)
syncPower = abs(autocorrMetric).^2 ./ ...
max(powerMetric.^2, MIN_POWER_THRESHOLD);
hold on; plot(syncPower)
syncDelayed = abs(autocorrMetric).^2 ./ ...
max(powerMetricDelayed.^2, MIN_POWER_THRESHOLD);
hold on; plot(syncDelayed)
legend("Both", "Power", "Delayed");
plot(syncMetric2, '--', 'LineWidth', 3, 'DisplayName', 'TRHD energy');

%% Detect STF
plateauMask = syncMetric > PLATEAU_THRESHOLD;
% Filtro. Al menos una ventana grande antes de superar el
% umbral.

minWindowLen = 2*L;
longPlateauWindowMask = zeros(1, length(syncMetric));
plateauCount = 0;
for d = 1:length(syncMetric)
    if plateauMask(d) && plateauCount<minWindowLen 
        plateauCount = plateauCount+1; 
    elseif ~plateauMask(d) && plateauCount>0
        plateauCount = plateauCount-1;
    end
    longPlateauWindowMask(d) = plateauCount >= minWindowLen-3;
end

plateauIdxs = find(longPlateauWindowMask);

% clf; plot(syncMetric)
% hold on; plot(diffSyncM);
% grid on;
% hold on; stem(plateauMask)
% xline(368, '--');
% yline(DIFF_THRESHOLD, '--');
% stem(longPlateauWindowMask, 'LineStyle', 'none', 'Marker', 'x', 'MarkerSize', 10);
% stem(-diffMask)
% stem(candidatesMask, 'LineStyle', 'none', 'Marker', 'square', 'MarkerSize', 20)


if ~any(plateauIdxs)
    return;
end
% disp(plateauIdxs(end));

% Best index for FFT
EstVals.index = plateauIdxs(end)-13;

% Ensure enough samples remain for CFO estimation
if EstVals.index - L + 1 < 1
    return;
end

%% Coarse CFO estimation
cfoWindow = EstVals.index - L + 1: EstVals.index;
meanAutocorr = mean(autocorrSignal(cfoWindow));

EstVals.cfo = angle(meanAutocorr) / L;
EstVals.syncSucceeded = true;

end