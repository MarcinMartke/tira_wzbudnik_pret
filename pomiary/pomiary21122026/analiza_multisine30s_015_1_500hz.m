close all;
h = importdata('multisine30s_015_1_500hz.mat');

fs = 1e+4;
y = h.Y(2).Data(:);
u = h.Y(1).Data(:);

windowLen = 3*fs;
noverlap = 0.5*windowLen;

roi = [5:0.1:500];
[txy,f] = tfestimate(u,y,windowLen,noverlap,roi,fs);
[cxy,f] = mscohere(u,y,windowLen,noverlap,roi,fs);


magTxy = abs(txy);invmagTxy = 1./magTxy;

subplot(3,1,[1]);
plot(f,abs(txy),'b')
title('frf ddy/u')

subplot(3,1,[2]);
plot(f,invmagTxy,'r')
title('frf u/ddy')

[xData, yData] = prepareCurveData( f, invmagTxy );
plot(y)
%%
% Set up fittype and options.
ft = fittype( 'rat55' );
opts = fitoptions( 'Method', 'NonlinearLeastSquares' );
opts.Display = 'Off';
opts.StartPoint = [0.450288280859484 0.301896469213506 0.209301382962166 0.647682157010967 0.945580748613785 0.960882920166098 0.37232014572107 0.264209291587494 0.62562856431849 0.363918169205369 0.806343328323503];

% Fit model to data.
[fitresult, gof] = fit( xData, yData, ft, opts );

% Plot fit with data.
h = plot( fitresult, xData, yData );
title('frf ddy/u + dopasowanie')
% korekcja
%%


data = [ 0.1 0.01/10; ...
    5 0.01848; ...
    6 0.0233; ...
    7 0.0500; ...
    8 0.0500; ...
    9 0.02016; ...
    12 0.02016;...
    14 0.0500;...
    16 0.0500;...
    19 0.01030;...
    23 0.01030;...
    25 0.00833;...
    66 0.00114;...
    84 0.00107;...
    90 0.00167;...
    165 0.00151;...
    221 0.00333;...
    455 0.00296;...
    500 0.00204];

data = [ 5 0.01848; ...
    6 0.0233; ...
    7 0.0500; ...
    8 0.0500; ...
    9 0.02016; ...
    12 0.02016;...
    14 0.0500;...
    16 0.0500;...
    19 0.01030;...
    23 0.01030;...
    25 0.00833;...
    66 0.00114;...
    84 0.00107;...
    90 0.00167;...
    165 0.00151;...
    221 0.00333;...
    455 0.00296;...
    500 0.00204];




hz_points  = data(:, 1);
asd_points = data(:, 2);

% 2. Zaktualizowane parametry dyskretyzacji sygnału
fs = 10000;              % Częstotliwość próbkowania [Hz]
T_sec = 30;              % Czas trwania jednego okresu [s]
N  = T_sec * fs;         % Liczba próbek w jednym okresie
df = fs / N;             % Rozdzielczość częstotliwościowa [Hz]
t  = (0:N-1)' / fs;      % Wektor czasu [s]

% Siatka częstotliwości dla jednostronnego widma (0 do fs/2)
freqs = (0:N/2)' * df;
yNew = fitresult(freqs);

% Interpolacja profilu ASD na siatkę częstotliwości
asd_grid = zeros(size(freqs));
active_mask = (freqs >= hz_points(1)) & (freqs <= hz_points(end));
asd_grid(active_mask) = interp1(hz_points, asd_points, freqs(active_mask), 'linear');
asd_grid(active_mask) = 10.^(interp1(log10(hz_points), log10(asd_points), log10(freqs(active_mask)), 'linear'));

% Amplitudy docelowe harmonicznych: A_k = sqrt(2 * ASD * df)
A_k = zeros(size(freqs));
A_k(active_mask) = sqrt(2 * asd_grid(active_mask) * df);
A_kNew = A_k;
A_kNew(active_mask) = A_k(active_mask).*yNew(active_mask);
% A_k = A_k.*yNew;
plot(freqs,A_k,freqs,A_kNew)
A_k = A_kNew;
%%
% 3. Inicjalizacja z losowymi fazami
rng(42); % Zapewnia powtarzalność wyników (opcjonalnie)
phases_init = rand(size(freqs)) * 2 * pi;
phases = phases_init;

% Pierwszy niezoptymalizowany sygnał (fazy losowe)
U_init_onesided = (N / 2) * A_k .* exp(1i * phases_init);
U_init_onesided(1) = 0; % DC = 0
if mod(N, 2) == 0
    U_init_onesided(end) = 0; % Nyquist = 0
end
U_init_full = [U_init_onesided; conj(flipud(U_init_onesided(2:end-1)))];
u_init = real(ifft(U_init_full));
cr_init = max(abs(u_init)) / std(u_init);

% 4. Pętla optymalizacyjna (Clipping Algorithm)
n_iter = 500; % 200-500 iteracji wystarczy dla dużej liczby próbek
cr_history = zeros(n_iter, 1);

fprintf('Rozpoczynanie optymalizacji dla N = %d próbek...\n', N);
tic;
for i = 1:n_iter
    U_onesided = (N / 2) * A_k .* exp(1i * phases);
    U_onesided(1) = 0;
    if mod(N, 2) == 0
        U_onesided(end) = 0;
    end
    U_full = [U_onesided; conj(flipud(U_onesided(2:end-1)))];

    u = real(ifft(U_full));
    cr_history(i) = max(abs(u)) / std(u);

    peak_val = max(abs(u));
    alpha = 0.75 + 0.249 * ((i - 1) / (n_iter - 1));
    % alpha = 1;
    u_clip_level = alpha * peak_val;
    u_clipped = min(max(u, -u_clip_level), u_clip_level);

    U_clipped_full = fft(u_clipped);
    U_clipped_onesided = U_clipped_full(1:N/2+1);
    phases = angle(U_clipped_onesided);
end
toc;

% 5. Ostateczny zoptymalizowany sygnał
U_opt_onesided = (N / 2) * A_k .* exp(1i * phases);
U_opt_onesided(1) = 0;
if mod(N, 2) == 0
    U_opt_onesided(end) = 0;
end
U_opt_full = [U_opt_onesided; conj(flipud(U_opt_onesided(2:end-1)))];
u_opt = real(ifft(U_opt_full));

cr_opt = max(abs(u_opt)) / std(u_opt);

% 6. Analiza RMS w blokach 10-sekundowych
win_10s_samples = 1 * fs; % 100 000 próbek na blok
n_blocks = floor(N / win_10s_samples); % 6 bloków po 10 s
rms_10s = zeros(n_blocks, 1);

fprintf('\n=== WYNIKI RMS W BLOKACH 10-SEKUNDOWYCH ===\n');
fprintf('Całkowity RMS sygnału (60 s): %.4f g\n', std(u_opt));
for k = 1:n_blocks
    idx = (k-1)*win_10s_samples + (1:win_10s_samples);
    rms_10s(k) = rms(u_opt(idx));
    fprintf('Blok %d (%2d s - %2d s): RMS = %.4f g\n', k, (k-1)*win_10s_samples/fs, k*win_10s_samples/fs, rms_10s(k));
end

winSec = 10;
rms_mov = oblicz_rms_ruchomy(u_opt, fs, winSec);

% 7. Wykresy

figure('Name', 'Optymalizacja Sygnału (fs=10kHz, T=60s)');
subplot(2,1,1);
plot(t, u_opt, 'b'); grid on;
xlabel('Czas [s]'); ylabel('Przyspieszenie [g]');
title(sprintf('Zoptymalizowany sygnał (Crest Factor = %.2f, T = 60s)', cr_opt));

subplot(2,1,2);
hold on;

xBar = (0:n_blocks-1);   % środki bloków 10 s
bar(xBar, rms_10s, 1, 'FaceColor', [0.2 0.6 0.8], 'EdgeColor', 'none');

plot(t, rms_mov, 'y', 'LineWidth', 1.2, 'DisplayName', 'Ruchomy RMS');
yline(std(u_opt), 'r--', 'LineWidth', 1.5, 'DisplayName', 'Usredniony RMS');

grid on;
xlabel('Czas [s]'); ylabel('RMS [g]');
title('RMS blokowy i ruchomy');
legend('Location', 'best');
hold off;
