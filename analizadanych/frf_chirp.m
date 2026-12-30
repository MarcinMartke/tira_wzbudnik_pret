%% exp 8 - test multisine bez korekcji wzmocnien, bazujac na multisine ifft
close all;
h = importdata('exp1_008.mat');
u = h.Y(1).Data(:);
ddx = h.Y(3).Data(:);
ddy = h.Y(4).Data(:);
t = h.X.Data(:);
fs = 1e+4;

ddy_movRMS= oblicz_rms_ruchomy(ddy,fs,5);
u_movRMS= oblicz_rms_ruchomy(u,fs,5);
plot(t,ddy_movRMS,t,u_movRMS);

%% docelowe ASD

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





hz_points  = data(:, 1);
asd_points = data(:, 2);

% 2. Zaktualizowane parametry dyskretyzacji sygnału
fs = 10000;              % Częstotliwość próbkowania [Hz]
T_sec = 60;              % Czas trwania jednego okresu [s]
N  = T_sec * fs;         % Liczba próbek w jednym okresie
df = fs / N;             % Rozdzielczość częstotliwościowa [Hz]
t  = (0:N-1)' / fs;      % Wektor czasu [s]

% Siatka częstotliwości dla jednostronnego widma (0 do fs/2)
freqs = (0:N/2)' * df;

% Interpolacja profilu ASD na siatkę częstotliwości
asd_grid = zeros(size(freqs));
active_mask = (freqs >= hz_points(1)) & (freqs <= hz_points(end));
asd_grid(active_mask) = interp1(hz_points, asd_points, freqs(active_mask), 'linear');
asd_grid(active_mask) = 10.^(interp1(log10(hz_points), log10(asd_points), log10(freqs(active_mask)), 'linear'));

% Amplitudy docelowe harmonicznych: A_k = sqrt(2 * ASD * df)
A_k = zeros(size(freqs));
A_k(active_mask) = sqrt(2 * asd_grid(active_mask) * df);
