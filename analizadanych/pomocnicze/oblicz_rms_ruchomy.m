function rmsMov = oblicz_rms_ruchomy(u_opt, fs, winSec)
%OBLICZ_RMS_RUCHOMY Ruchomy RMS sygnału.
%   rmsMov = oblicz_rms_ruchomy(u_opt, fs, winSec)

winSamples = max(1, round(winSec * fs));
rmsMov = sqrt(movmean(u_opt.^2, winSamples, 'Endpoints', 'shrink'));
end