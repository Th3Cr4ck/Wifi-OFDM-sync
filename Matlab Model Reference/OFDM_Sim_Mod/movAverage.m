
clc; clear; close all;

%% Signal generation, constant 
N = 500;
n = 1:N;

rng(10);
signal = ones(1,N);
noise = 0.8*randn(1,N);
noisySignal = signal + noise;

%% Moving average filters
windowSizes = [4 16 64];

figure;

plot(n, noisySignal, 'Color', [0.7 0.7 0.7]);
hold on;
plot(n, signal, 'k--', 'LineWidth', 1.5);
grid on;
title('Original signal with noise');
xlabel('Sample');
ylabel('Amplitude');
legend('Noisy signal', 'Original signal');

figure;
hold on;

for i = 1:length(windowSizes)
    L = windowSizes(i);

    movingAverage = filter(ones(1,L)/L, 1, noisySignal);

    plot(n, movingAverage, 'LineWidth', 1.3);
end

yline(1, 'k--', 'LineWidth', 1.5);

grid on;
title('Moving average with different window sizes');
xlabel('Sample');
ylabel('Amplitude');

legend('N = 4', 'N = 16', 'N = 64', 'Original signal');


%% Signal generation, step
signal = zeros(1,N);
signal(200:end) = 1;

noise = 0.2*randn(1,N);
noisySignal = signal + noise;

%% Moving average filters
windowSizes = [4 16 64];

figure;

plot(n, noisySignal, 'Color', [0.7 0.7 0.7]);
hold on;
plot(n, signal, 'k--', 'LineWidth', 1.5);
grid on;
title('Original signal with noise');
xlabel('Sample');
ylabel('Amplitude');
legend('Noisy signal', 'Original signal');

figure;
hold on;

for i = 1:length(windowSizes)
    L = windowSizes(i);

    movingAverage = filter(ones(1,L)/L, 1, noisySignal);

    plot(n, movingAverage, 'LineWidth', 1.3);
end

plot(signal, 'k--', 'LineWidth', 1.5);

grid on;
title('Moving average with different window sizes');
xlabel('Sample');
ylabel('Amplitude');

legend('N = 4', 'N = 16', 'N = 64', 'Original signal');
