%%exp 1 chirp 1 - 1000 w 60 sekund do gory pozniej 60 sekund w dol
h = importdata('exp1_001.mat');
u = h.Y(1).Data(:);
ddx = h.Y(3).Data(:)/10;
ddy = h.Y(4).Data(:)/10;
t = h.X.Data(:);
%% exp 2 chirp 1 - 50 w 60 sekund do gory pozniej 60 sekund w dol
h = importdata('exp1_002.mat');
u = h.Y(1).Data(:);
ddx = h.Y(3).Data(:)/10;
ddy = h.Y(4).Data(:)/10;
t = h.X.Data(:);

winSec = 10;
rms_mov = oblicz_rms_ruchomy(ddx, fs, winSec);

%% exp 2 chirp 1 - 50 w 60 sekund do gory pozniej 60 sekund w dol
h = importdata('exp1_003.mat');
u = h.Y(1).Data(:);
ddx = h.Y(3).Data(:);
ddy = h.Y(4).Data(:);
t = h.X.Data(:);

k = 4;
[Pxx, f_welch] = pwelch(ddy, hanning(fs), k*floor(fs/5), k*fs, fs);
loglog(f_welch, Pxx, 'b', 'LineWidth', 1, 'DisplayName', 'Widmo sygnalu wyjsciowego (pwelch)');
hold on; loglog(hz_nodes, ASD_nodes, 'r--o', 'LineWidth', 2, 'DisplayName', 'Punkty profilu ASD (MIL-STD-810)');
grid on; xlim([2, 500]); ylim([1e-6, max(ASD)*1.1]);
xlabel('Czestotliwosc [Hz]'); ylabel('ASD [g^2/Hz]'); title(sprintf('Generowanie drgan losowych FIR (GRMS = %.4f g)', grms_symulacja)); legend('Location', 'southwest');


%% exp 5 6 szum z odkurzacza / 5 - off wzmacniacz, 6 - on pokretlo na kreske ("najglosniej") ale nie dochodzilo do konca

h = importdata('exp1_006.mat');
u = h.Y(1).Data(:);
ddx = h.Y(3).Data(:);
ddy = h.Y(4).Data(:);
t = h.X.Data(:);

winSec = 5;
rms_mov = oblicz_rms_ruchomy(ddy, fs, winSec);

plot(rms_mov)

%% exp 7 - test multisine bez korekcji wzmocnien, bazujac na multisine ifft
close all;
h = importdata('exp1_007.mat');
u = h.Y(1).Data(:);
ddx = h.Y(3).Data(:);
ddy = h.Y(4).Data(:);
t = h.X.Data(:);

winSec = 5;
rms_mov = oblicz_rms_ruchomy(ddy, fs, winSec);

plot(rms_mov)

%% exp 8 - test chirp lin 2 - 500 w 60 sekund a nastepnie w dol kolejne 60 sekund

%% exp 7 - test multisine bez korekcji wzmocnien, bazujac na multisine ifft
close all;
h = importdata('exp1_008.mat');
u = h.Y(1).Data(:);
ddx = h.Y(3).Data(:);
ddy = h.Y(4).Data(:);
t = h.X.Data(:);

winSec = 5;
rms_mov = oblicz_rms_ruchomy(ddy, fs, winSec);

plot(t,ddy)



