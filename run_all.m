function run_all(play_audio)
%author : marc nabil
if nargin < 1
    play_audio = true;
end

folder = fileparts(mfilename('fullpath'));
resultsDir = fullfile(folder, 'results');
if ~exist(resultsDir, 'dir')
    mkdir(resultsDir);
end

S = prepare_audio(fullfile(folder, 'eric.wav'), resultsDir, play_audio);
dsb_envelope(S, resultsDir, play_audio);
dsb_coherent(S, resultsDir, play_audio);
[ssb_ideal, rx_ideal] = ssb_coherent(S, resultsDir, play_audio);
ssb_noise_and_envelope(S, ssb_ideal, rx_ideal, resultsDir, play_audio);
fm_experiment(S, resultsDir, play_audio);

fprintf('\nResults saved to:\n%s\n', resultsDir);
end

function S = prepare_audio(audioFile, outDir, play_audio)
%filter and resample the original voice then generate DSB
BW = 4000;
Fc = 100e3;
Fs_new = 5 * Fc;
Fs_required = 48e3;

%read the audio file
if ~isfile(audioFile)
    [fileName, folderName] = uigetfile('*.wav', 'Select the official 48 kHz audio file');
    if isequal(fileName, 0)
        error('Select the official WAV file to continue.');
    end
    audioFile = fullfile(folderName, fileName);
end
[m_original, Fs_original] = audioread(audioFile);

%sampling frequency = 48 kHz
if Fs_original ~= Fs_required
    error(['The selected file has a sampling frequency of %.0f Hz.' 'Please select the official audio file(48 khz)'], ...
           Fs_original);
end

%Convert stereo audio to mono
if size(m_original, 2) > 1
    m_original = mean(m_original, 2);
else
    m_original = m_original(:);
end

if isempty(m_original) || any(~isfinite(m_original))
    error('The selected audio is empty or contains invalid values.');
end

if max(abs(m_original)) == 0
    error('The selected audio is silent. Please select the correct audio file.');
end

N_original = length(m_original);
t_original = (0:N_original-1)' / Fs_original;

%plot the original audio spectrum
M_original = fftshift(fft(m_original));
f_original = (-floor(N_original/2):ceil(N_original/2)-1)' ...
              * (Fs_original/N_original);

original_spectrum_db = 20 * log10( ...
    abs(M_original) / max(abs(M_original)) + eps);

fig = figure('Name', 'Original Audio Spectrum');
plot(f_original/1000, original_spectrum_db, 'LineWidth', 1);
grid on;
xlabel('Frequency (kHz)');
ylabel('Normalized Magnitude (dB)');
title('Original Audio Spectrum');
saveas(fig, fullfile(outDir, 'Original_Audio_Spectrum.png'));

%%Ideal low-pass filtering at 4 kHz
% The ideal low-pass filter rejects frequencies outside the message band.
[m_filtered, f_filtered, ~, M_filtered] = ideal_lpf(m_original, Fs_original, BW);

filtered_spectrum_db = 20 * log10(abs(M_filtered) / max(max(abs(M_filtered)), eps) + eps);

fig = figure('Name', 'Filtered Audio', 'Position', [80 60 900 680]);
subplot(2,1,1);
plot(t_original, m_filtered, 'LineWidth', 1);
grid on;
xlabel('Time (s)');
ylabel('Amplitude');
title('Filtered Audio - Time Domain');

subplot(2,1,2);
plot(f_filtered/1000, filtered_spectrum_db, 'LineWidth', 1);
grid on;
xlabel('Frequency (kHz)');
ylabel('Normalized Magnitude (dB)');
title('Filtered Audio - Frequency Domain');
saveas(fig, fullfile(outDir, 'Filtered_Audio.png'));

%Play the filtered audio
if play_audio
    disp('Playing the filtered audio...');
    sound(m_filtered, Fs_original);
    pause(length(m_filtered)/Fs_original + 0.5);
end

%% Resample the message to 500 kHz
%the ratio 500000/48000 is exactly 125/12
[P, Q] = rat(Fs_new/Fs_original, 1e-12);

%check that the selected resampling ratio gives the required sampling rate
Fs_check = Fs_original * P / Q;
if abs(Fs_check - Fs_new) > 1e-8
    error('The resampling ratio did not produce the required 500 kHz sampling rate.');
end

m_resampled = resample(m_filtered, P, Q);

N_new = length(m_resampled);
t_new = (0:N_new-1)' / Fs_new;

%carrier signal
carrier = cos(2*pi*Fc*t_new);

%% generate DSB-SC
%DSB-SC contains the two sidebands but the carrier is suppressed
dsb_sc = m_resampled .* carrier;

%% Generate DSB-TC
%use twice the peak message amplitude as the DC bias.
%this guarantees a modulation index of 0.5.
message_peak = max(abs(m_resampled));

if message_peak == 0
    error('The filtered message is silent, so modulation cannot be generated.');
end

A = 2 * message_peak;
modulation_index = message_peak / A;

dsb_tc = (m_resampled + A) .* carrier;

%% Plot the DSB-SC and DSB-TC frequency spectra
f_new = (-floor(N_new/2):ceil(N_new/2)-1)' * (Fs_new/N_new);

DSB_SC_spectrum = fftshift(fft(dsb_sc));
DSB_TC_spectrum = fftshift(fft(dsb_tc));

DSB_SC_spectrum_db = 20 * log10( ...
    abs(DSB_SC_spectrum) / max(abs(DSB_SC_spectrum)) + eps);

DSB_TC_spectrum_db = 20 * log10( ...
    abs(DSB_TC_spectrum) / max(abs(DSB_TC_spectrum)) + eps);

fig = figure('Name', 'DSB Modulation Spectra', 'Position', [80 60 900 680]);
carrier_band = f_new >= Fc-5000 & f_new <= Fc+5000;

subplot(2,1,1);
plot(f_new(carrier_band)/1000, DSB_SC_spectrum_db(carrier_band), 'LineWidth', 1);
grid on;
xlabel('Frequency (kHz)');
ylabel('Normalized Magnitude (dB)');
title('DSB-SC Spectrum');
xlim([95 105]); ylim([-80 5]);

subplot(2,1,2);
plot(f_new(carrier_band)/1000, DSB_TC_spectrum_db(carrier_band), 'LineWidth', 1);
grid on;
xlabel('Frequency (kHz)');
ylabel('Normalized Magnitude (dB)');
title('DSB-TC Spectrum');
xlim([95 105]); ylim([-80 5]);
saveas(fig, fullfile(outDir, 'DSB_Modulation_Spectra.png'));

%Pass the common signals in memory to the three experiments
S = struct('Fs', Fs_new, 'Fc', Fc, 'BW', BW, 'Fs_original', Fs_original, ...
    'P', P, 'Q', Q, 'm_resampled', m_resampled, 't_new', t_new, ...
    'A', A, 'carrier', carrier, 'dsb_sc', dsb_sc, 'dsb_tc', dsb_tc);

fprintf('\n=== Audio preparation and DSB generation ===\n');
fprintf('Original sampling frequency: %.0f Hz\n', Fs_original);
fprintf('Simulation sampling frequency: %.0f Hz\n', Fs_new);
fprintf('Carrier frequency: %.0f Hz\n', Fc);
fprintf('Message bandwidth: %.0f Hz\n', BW);
fprintf('DC bias A: %.6f\n', A);
fprintf('Modulation index: %.2f\n', modulation_index);
fprintf('Resampling ratio: %d/%d\n', P, Q);

disp('DSB-SC suppresses the carrier, so it uses transmitted power more efficiently.');
disp('DSB-TC transmits the carrier, which makes envelope detection possible but reduces power efficiency.');
end

function dsb_envelope(S, outDir, play_audio)
%Compare clean envelope detection for transmitted and suppressed carriers.
Fs = S.Fs;
Fs_audio = S.Fs_original;
A = S.A;
m = S.m_resampled;
t = S.t_new;
s_sc = S.dsb_sc;
s_tc = S.dsb_tc;
N = numel(m);
m_ref = resample(m, S.Q, S.P);
env_tc = envelope_detect(s_tc);               % = A + m(t)
env_sc = envelope_detect(s_sc);               % = |m(t)|

%remove DC (only for listening/plotting), then decrease Fs for playback
rx_tc_full = env_tc - A;
rx_sc_full = env_sc - mean(env_sc);
rx_tc = resample(rx_tc_full, S.Q, S.P);
rx_sc = resample(rx_sc_full, S.Q, S.P);
L = min([numel(rx_tc) numel(rx_sc) numel(m_ref)]);
rx_tc = rx_tc(1:L); rx_sc = rx_sc(1:L); mr = m_ref(1:L);
t48 = (0:L-1).'/Fs_audio;

%quantitative observation
c_tc_m   = local_corr(rx_tc, mr);
c_sc_m   = local_corr(rx_sc, mr);
c_sc_abs = local_corr(env_sc(1:end) - mean(env_sc), abs(m) - mean(abs(m)));
fprintf('\n=== DSB envelope detection ===\n');
fprintf('corr(DSB-TC output , message) = %.4f   (close to 1 -> recovered)\n', c_tc_m);
fprintf('corr(DSB-SC output , message) = %.4f   (low -> NOT recovered)\n', c_sc_m);
fprintf('corr(DSB-SC envelope, |message|) = %.4f (envelope is |m(t)|)\n', c_sc_abs);

%plots: modulated signals (zoom) and received signals (time domain)
tz = local_zoom(N, Fs, 1e-3);                 % 1 ms window for passband zoom
fig = figure('Name','Exp1 - Envelope detection of DSB','Position',[80 60 1100 800]);
subplot(3,2,1); plot(t(tz)*1e3, s_tc(tz)); hold on; plot(t(tz)*1e3, env_tc(tz),'r','LineWidth',1.2);
grid on; title('DSB-TC (zoom) with detected envelope'); xlabel('Time (ms)'); ylabel('Amplitude');
legend('s_{TC}(t)','envelope','Location','northeast');
subplot(3,2,2); plot(t(tz)*1e3, s_sc(tz)); hold on; plot(t(tz)*1e3, env_sc(tz),'r','LineWidth',1.2);
grid on; title('DSB-SC (zoom) with detected envelope'); xlabel('Time (ms)'); ylabel('Amplitude');
legend('s_{SC}(t)','envelope','Location','northeast');
subplot(3,2,3); plot(t48, mr); grid on;
title('Original message (reference)'); xlabel('Time (s)'); ylabel('Amplitude');
subplot(3,2,4); plot(t48, mr); grid on;
title('Original message (reference)'); xlabel('Time (s)'); ylabel('Amplitude');
subplot(3,2,5); plot(t48, rx_tc); grid on;
title(sprintf('Recovered DSB-TC (corr = %.3f)', c_tc_m));
xlabel('Time (s)'); ylabel('Amplitude');
subplot(3,2,6); plot(t48, rx_sc); grid on;
title(sprintf('Recovered DSB-SC (corr = %.3f)', c_sc_m));
xlabel('Time (s)'); ylabel('Amplitude');
saveas(fig, fullfile(outDir,'DSB_Envelope.png'));

%playback
local_play(rx_tc, Fs_audio, play_audio, 'DSB-TC received via envelope detector (clean)');
local_play(rx_sc, Fs_audio, play_audio, 'DSB-SC received via envelope detector (distorted: |m(t)|)');
end

function dsb_coherent(S, outDir, play_audio)
% Coherently recover DSB-SC with noise and receiver oscillator mismatch.
%author: Sophie 
SNR_values = [0 10 30];
localFreq = 100100;
phaseError = 20;
ref = recover_audio(S.dsb_sc, S, S.Fc, 0);
freq_clean = recover_audio(S.dsb_sc, S, localFreq, 0);
phase_clean = recover_audio(S.dsb_sc, S, S.Fc, phaseError);
fprintf('Local oscillator frequency error = %g Hz (beating).\n', localFreq-S.Fc);
fprintf('Clean frequency-mismatch RMSE = %.6f\n', sqrt(mean((freq_clean-ref).^2)));
fprintf('Local oscillator phase error = %g degrees; amplitude factor = %.4f.\n', ...
    phaseError, (ref'*phase_clean)/(ref'*ref));

rng(1);
inputPower = mean(S.dsb_sc.^2);
panel_size = [80 60 1050 780];
figs = [figure('Name', 'DSB-SC coherent detection', 'Position', panel_size), ...
        figure('Name', 'DSB-SC with frequency error', 'Position', panel_size), ...
        figure('Name', 'DSB-SC with phase error', 'Position', panel_size)];
results = {'Coherent', 'Frequency_Mismatch', 'Phase_Mismatch'};
labels = {'Synchronized', '100 Hz frequency mismatch', '20 degree phase mismatch'};
for i = 1:numel(SNR_values)
    snr_dB = SNR_values(i);
    % Reuse the same noisy input to compare the three receivers at each SNR.
    noisy = S.dsb_sc + sqrt(inputPower/10^(snr_dB/10))*randn(size(S.dsb_sc));
    recovered = {recover_audio(noisy, S, S.Fc, 0), ...
                 recover_audio(noisy, S, localFreq, 0), ...
                 recover_audio(noisy, S, S.Fc, phaseError)};
    for k = 1:numel(recovered)
        y = recovered{k};
        fprintf('DSB-SC %s, input SNR %g dB, RMSE %.6f\n', ...
            labels{k}, snr_dB, sqrt(mean((y-ref).^2)));
        set(0, 'CurrentFigure', figs(k));
        plot_recovery(y, S.Fs_original, snr_dB, i);
        if play_audio
            fprintf('Playing %s at %g dB input SNR\n', labels{k}, snr_dB);
            sound(y/max(1,max(abs(y))), S.Fs_original);
            pause(numel(y)/S.Fs_original + 0.5);
        end
    end
end
for k = 1:numel(figs)
    saveas(figs(k), fullfile(outDir, ['DSB_' results{k} '.png']));
end
end

function y = recover_audio(received, S, fc, phase)
    y = resample(coherent_detect(received, S.Fs, fc, S.BW, phase), S.Q, S.P);
end

function plot_recovery(x, Fs, snr_dB, row)
N = numel(x);
t = (0:N-1)' / Fs;
f = (-floor(N/2):ceil(N/2)-1)' * (Fs/N);
subplot(3,2,2*row-1);
plot(t,x); grid on;
title(sprintf('Waveform, SNR %g dB', snr_dB));
xlabel('Time (s)'); ylabel('Amplitude');
subplot(3,2,2*row);
plot(f/1000,abs(fftshift(fft(x)))/N); grid on; xlim([-5 5]);
title(sprintf('Spectrum, SNR %g dB', snr_dB));
xlabel('Frequency (kHz)'); ylabel('Magnitude');
end
%author: mariam emad 
function [ssb_ideal, rx_ideal] = ssb_coherent(S, outDir, play_audio)
%keep the lsb
ssb_ideal = create_ssb(S.dsb_sc, S.Fs, S.Fc, 'ideal', S.BW); 
ssb_butter = create_ssb(S.dsb_sc, S.Fs, S.Fc, 'butter', S.BW);
fig = figure('Name', 'DSB and SSB Spectra', 'Position', [80 60 900 800]);
subplot(3,1,1);
plot_spec(S.dsb_sc, S.Fs, 'DSB-SC before filtering', [95 105]);
subplot(3,1,2);
plot_spec(ssb_ideal, S.Fs, 'SSB-SC with ideal LSB filter', [95 105]);
subplot(3,1,3);
plot_spec(ssb_butter, S.Fs, 'SSB-SC with 4th-order Butterworth filter', [95 105]);
saveas(fig, fullfile(outDir, 'DSB_and_SSB_Spectra.png'));

%coherent detection already uses gain 2. A second factor of 2 restores
% the message amplitude because the SSB transmitter retained one sideband
rx_ideal = 2*coherent_detect(ssb_ideal, S.Fs, S.Fc, S.BW);
rx_butter = 2*coherent_detect(ssb_butter, S.Fs, S.Fc, S.BW);
report_rx(rx_ideal, S, outDir, 'Ideal', play_audio);
report_rx(rx_butter, S, outDir, 'Butterworth', play_audio);

fprintf('Ideal SSB USB/LSB power: %.2f dB\n', sideband_ratio(ssb_ideal, S));
fprintf('Butterworth SSB USB/LSB power: %.2f dB\n', sideband_ratio(ssb_butter, S));
end

function plot_spec(x, Fs, label, limits)
N = numel(x);
f = (-floor(N/2):ceil(N/2)-1)' * (Fs/N) / 1000;
magnitude = abs(fftshift(fft(x)));
keep = f >= limits(1) & f <= limits(2);
dB = 20*log10(magnitude(keep)/max(max(magnitude), eps) + eps);
plot(f(keep), dB);
xlim(limits); ylim([-80 5]); grid on;
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)'); title(label);
end

function report_rx(rx, S, outDir, label, play_audio)
y = resample(rx, S.Q, S.P);
t = (0:numel(y)-1)' / S.Fs_original;
fig = figure('Name', [label ' SSB-SC reception'], 'Position', [80 60 900 680]);
subplot(2,1,1);
plot(t,y); grid on;
xlabel('Time (s)'); ylabel('Amplitude'); title([label ' SSB-SC recovered waveform']);
subplot(2,1,2);
plot_spec(y, S.Fs_original, [label ' SSB-SC recovered spectrum'], [-6 6]);
saveas(fig, fullfile(outDir, ['SSB_Recovered_' label '.png']));
if play_audio
    disp(['Playing recovered audio: ' label ' SSB-SC']);
    sound(y / max(1,max(abs(y))), S.Fs_original);
    pause(numel(y)/S.Fs_original + 0.5);
end
end
%author: miriam atef
function ratio = sideband_ratio(x, S)
N = numel(x);
f = (-floor(N/2):ceil(N/2)-1)' * (S.Fs/N);
energy = abs(fftshift(fft(x))).^2;
lsb = f >= S.Fc-S.BW & f < S.Fc;
usb = f > S.Fc & f <= S.Fc+S.BW;
ratio = 10*log10(sum(energy(usb))/sum(energy(lsb)));
end

function ssb_noise_and_envelope(S, ssb_ideal, rx_ideal, outDir, play_audio)
%Recover the ideal LSB in noise, and recover clean SSB-TC by its envelope
Fs = S.Fs;
Fc = S.Fc;
BW = S.BW;
Fs_audio = S.Fs_original;
A = S.A;
t = S.t_new;
carrier = S.carrier;
tz = local_zoom(numel(t), Fs, 1e-3);
m_ref = resample(S.m_resampled, S.Q, S.P);
r48 = resample(rx_ideal, S.Q, S.P);
SNR_list = [0 10 30];
rng(1);

fprintf('\n=== SSB-SC with AWGN, coherent detection ===\n');
outSNR = zeros(size(SNR_list));

for k = 1:numel(SNR_list)
    snr_dB = SNR_list(k);
    rx_ssb = local_awgn(ssb_ideal, snr_dB); %received passband signal
    y      = 2 * coherent_detect(rx_ssb, Fs, Fc, BW); %recovered message

    %output SNR relative to the noise-free coherent output
    y48 = resample(y, S.Q, S.P);
    Lk  = numel(y48);
    outSNR(k) = 10*log10(sum(r48.^2) / sum((y48 - r48).^2));
    fprintf('Input SNR = %2d dB  ->  output SNR after coherent detection = %.2f dB\n', snr_dB, outSNR(k));

    %plots: received and recovered, time + frequency
    fig = figure('Name',sprintf('SSB-SC, SNR = %d dB',snr_dB),'Position',[80 60 1100 750]);
    subplot(2,2,1); plot(t(tz)*1e3, rx_ssb(tz)); grid on;
    title(sprintf('SSB-SC + noise (SNR = %d dB), zoom', snr_dB));
    xlabel('Time (ms)'); ylabel('Amplitude');
    subplot(2,2,2); local_plot_spec(rx_ssb, Fs, [90 110]);
    title(sprintf('Received spectrum (SNR = %d dB)', snr_dB));
    subplot(2,2,3); plot((0:Lk-1)/Fs_audio, y48); grid on;
    title(sprintf('Recovered message, output SNR = %.1f dB', outSNR(k)));
    xlabel('Time (s)'); ylabel('Amplitude');
    subplot(2,2,4); local_plot_spec(y, Fs, [-10 10]);
    title(sprintf('Recovered spectrum (SNR = %d dB)', snr_dB));
    saveas(fig, fullfile(outDir, sprintf('SSB_SC_Noise_%ddB.png', snr_dB)));

    local_play(y48, Fs_audio, play_audio, sprintf('SSB-SC recovered, input SNR = %d dB', snr_dB));
end

%% SSB-TC envelope detection
%SSB-TC ideal: carrier of amplitude A = 2*peak(m) transmitted
%together with the LSB of the message, then envelope detection (no noise).
%s_SSB-TC(t) = A cos(2 pi Fc t) + s_SSB-SC(t)
ssb_tc = A*carrier + ssb_ideal;
env_ssbtc = envelope_detect(ssb_tc);
rx_ssbtc_full = env_ssbtc - mean(env_ssbtc);
rx_ssbtc = resample(rx_ssbtc_full, S.Q, S.P);
Ls = min(numel(rx_ssbtc), numel(m_ref)); rx_ssbtc = rx_ssbtc(1:Ls); mrs = m_ref(1:Ls);
c_ssbtc = local_corr(rx_ssbtc, mrs);
fprintf('\n=== SSB-TC envelope detection ===\n');
fprintf('corr(SSB-TC output, message) = %.4f  (not 1 -> residual distortion)\n', c_ssbtc);

fig = figure('Name','SSB-TC with envelope detection','Position',[80 60 1100 750]);
subplot(2,2,1); plot(t(tz)*1e3, ssb_tc(tz)); hold on; plot(t(tz)*1e3, env_ssbtc(tz),'r','LineWidth',1.2);
grid on; title('SSB-TC waveform (zoom) + envelope'); xlabel('Time (ms)'); ylabel('Amplitude');
legend('s_{SSB-TC}(t)','envelope','Location','northeast');
subplot(2,2,2); plot_spec(ssb_tc, Fs, 'SSB-TC spectrum', [90 110]);
subplot(2,2,3); plot((0:Ls-1)/Fs_audio, rx_ssbtc); grid on;
title(sprintf('Recovered SSB-TC (corr = %.3f)', c_ssbtc));
xlabel('Time (s)'); ylabel('Amplitude');
subplot(2,2,4); plot((0:Ls-1)/Fs_audio, mrs); grid on;
title('Original message (reference)'); xlabel('Time (s)'); ylabel('Amplitude');
saveas(fig, fullfile(outDir,'SSB_TC_Envelope.png'));

local_play(rx_ssbtc, Fs_audio, play_audio, 'SSB-TC received via envelope detector');

%% observations
fprintf('\n================ WRITTEN OBSERVATIONS ================\n');
fprintf(['1) DSB-TC: with A = 2*peak(m) (mu = 0.5) the envelope A+m(t) is never negative,\n' ...
         '   so abs(hilbert(.)) returns A+m(t); after removing the DC the message is recovered cleanly.\n']);
fprintf(['2) DSB-SC: the carrier phase flips whenever m(t) changes sign, so the envelope is |m(t)|\n' ...
         '   (full-wave rectified message). The output is distorted (frequency doubling / harmonics)\n' ...
         '   -> of the two DSB cases, only DSB-TC recovers the signed message.\n']);
fprintf(['3) SSB-SC + AWGN: the coherent detector (LPF = 4 kHz) rejects the out-of-band noise;\n' ...
         '   output SNR = %.1f / %.1f / %.1f dB for input SNR = 0 / 10 / 30 dB.\n' ...
         '   The output SNR is higher because the receiver rejects out-of-band noise.\n'], ...
         outSNR(1), outSNR(2), outSNR(3));
fprintf(['4) SSB-TC: the restored carrier makes envelope detection possible.\n' ...
         '   The envelope sqrt((A+m/2)^2 + (mhat/2)^2) includes the quadrature term.\n' ...
         '   Distortion is small when A >> |m|, at the cost of carrier power.\n']);
end


function y = local_awgn(x, snr_dB)
%add white Gaussian noise so that SNR (measured signal power) = snr_dB
    Ps = mean(x.^2);
    Pn = Ps / 10^(snr_dB/10);
    y  = x + sqrt(Pn) * randn(size(x));
end

function idx = local_zoom(N, Fs, winSec)
% Index range of a short window in the middle of the signal
    n  = round(winSec*Fs);
    s0 = max(1, round(0.4*N));
    idx = s0:min(N, s0+n-1);
end

function local_plot_spec(x, Fs, limits)
% Magnitude spectrum over the frequency range relevant to this case.
    x = x(:); N = numel(x);
    f = (-floor(N/2):ceil(N/2)-1).' * Fs/N / 1000;
    X = abs(fftshift(fft(x)))/N;
    keep = f >= limits(1) & f <= limits(2);
    plot(f(keep), X(keep)); grid on;
    xlabel('Frequency (kHz)'); ylabel('|X(f)|'); xlim(limits);
end

function local_play(y, Fs, play_audio, label)
% Normalise and play a signal (Fs must already be an audio rate).
    y = y(:) - mean(y);
    y = y / (max(abs(y)) + eps);
    if play_audio
        fprintf('Playback: %s\n', label);
        sound(y, Fs);
        pause(numel(y)/Fs + 0.5);
    end
end

function r = local_corr(a, b)
% Correlation coefficient (avoids the Statistics Toolbox).
    c = corrcoef(a(:), b(:));
    r = c(1,2);
end

function fm_experiment(S, outDir, play_audio)
%author: Youssef Reda
% Generate narrowband and wideband FM, then demodulate both without noise.
m = S.m_resampled;
t = S.t_new;
Fs = S.Fs;
Fc = S.Fc;
BW = S.BW;
Fs_original = S.Fs_original;

% For this band-limited message, beta = peak frequency deviation / BW.
% Narrowband FM needs beta much smaller than 1; wideband FM uses beta > 1.
beta_N = 0.1;
beta_W = 5;
[nbfm, kf_N, delta_f_N] = fm_mod(m, Fs, Fc, BW, beta_N);
[wbfm, kf_W, delta_f_W] = fm_mod(m, Fs, Fc, BW, beta_W);

% The real FM spectrum is symmetric, so plot the sidebands around +Fc.
N = numel(m);
f = (-floor(N/2):ceil(N/2)-1)' * (Fs/N);
keep = abs(f-Fc) <= 30e3;
fig = figure('Name', 'Narrowband and Wideband FM Spectra', 'Position', [80 60 900 680]);
subplot(2,1,1);
plot_fm_spectrum(nbfm, f, keep, 'NBFM, beta = 0.1');
subplot(2,1,2);
plot_fm_spectrum(wbfm, f, keep, 'WBFM, beta = 5');
saveas(fig, fullfile(outDir, 'FM_Spectra.png'));

fprintf('NBFM: deviation %.0f Hz, estimated Carson bandwidth %.0f Hz.\n', ...
    delta_f_N, 2*(delta_f_N+BW));
fprintf('WBFM: deviation %.0f Hz, estimated Carson bandwidth %.0f Hz.\n', ...
    delta_f_W, 2*(delta_f_W+BW));

%author: Heaven Hani
%% Demodulate both FM signals without noise
% fm_demod uses diff followed by the Hilbert envelope detector.
[m_N, idx_N] = fm_demod(nbfm, Fs, Fc, kf_N);
[m_W, idx_W] = fm_demod(wbfm, Fs, Fc, kf_W);
assert(isequal(idx_N, idx_W), 'Recovered time axes must match.');
t_rec = t(idx_N);
m_ref = m(idx_N);

%% Plot original and recovered messages
fig1 = figure('Name', 'FM Recovered Messages', 'Position', [80 60 900 800]);
overview = 1:20:numel(t_rec);
subplot(3,1,1);
plot(t_rec(overview), m_ref(overview));
title('Original Message (reference)');
xlabel('Time (s)'); ylabel('Amplitude'); grid on;
subplot(3,1,2);
plot(t_rec(overview), m_N(overview));
title('Recovered NBFM Message');
xlabel('Time (s)'); ylabel('Amplitude'); grid on;
subplot(3,1,3);
plot(t_rec(overview), m_W(overview));
title('Recovered WBFM Message');
xlabel('Time (s)'); ylabel('Amplitude'); grid on;

%% Plot a short section for a clearer comparison
% Choose 30 ms around the largest reference amplitude.
[~, peak_idx] = max(abs(m_ref));
start_idx = max(1, peak_idx-round(0.015*Fs));
end_idx = min(length(m_ref), start_idx+round(0.03*Fs));
sel = start_idx:end_idx;
fig2 = figure('Name', 'FM Demodulation Comparison', 'Position', [80 60 900 680]);
subplot(2,1,1);
plot(t_rec(sel), m_ref(sel), 'b', t_rec(sel), m_N(sel), 'r--');
title('Original vs. Recovered NBFM');
xlabel('Time (s)'); ylabel('Amplitude'); grid on;
legend('Original', 'Recovered', 'Location', 'northeast');
subplot(2,1,2);
plot(t_rec(sel), m_ref(sel), 'b', t_rec(sel), m_W(sel), 'r--');
title('Original vs. Recovered WBFM');
xlabel('Time (s)'); ylabel('Amplitude'); grid on;
legend('Original', 'Recovered', 'Location', 'northeast');

%% Resample the recovered audio for listening (optional check)
audio_N = resample(m_N, S.Q, S.P);
audio_W = resample(m_W, S.Q, S.P);
% Save WAV files without clipping. Scale both by the same factor if needed.
audio_gain = max([1; abs(audio_N); abs(audio_W)]);
audiowrite(fullfile(outDir, 'Recovered_NBFM.wav'), audio_N/audio_gain, Fs_original);
audiowrite(fullfile(outDir, 'Recovered_WBFM.wav'), audio_W/audio_gain, Fs_original);
if play_audio
    disp('Playing recovered NBFM...');
    sound(audio_N/audio_gain, Fs_original);
    pause(length(audio_N)/Fs_original + 0.5);
    disp('Playing recovered WBFM...');
    sound(audio_W/audio_gain, Fs_original);
end

%% Save results and figures
saveas(fig1, fullfile(outDir, 'FM_Recovered_Messages.png'));
saveas(fig2, fullfile(outDir, 'FM_Demodulation_Comparison.png'));

fprintf('\n=== FM demodulation ===\n');
fprintf('Recovered audio sampling rate: %.0f Hz\n', Fs_original);
fprintf('Recovered duration: %.3f s\n', length(m_N)/Fs);
c_N = corrcoef(m_ref, m_N);
c_W = corrcoef(m_ref, m_W);
fprintf('Recovered message correlation, NBFM = %.8f, WBFM = %.8f\n', c_N(1,2), c_W(1,2));
end

function plot_fm_spectrum(x, f, keep, label)
magnitude = abs(fftshift(fft(x)));
plot(f(keep)/1000, 20*log10(magnitude(keep)/max(magnitude) + eps));
xlim([70 130]); ylim([-85 5]); grid on;
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)'); title(label);
end

function [y, f, X, Y] = ideal_lpf(x, Fs, cutoff)
%IDEAL_LPF Ideal low-pass filter using the FFT.
%   [y, f, X, Y] = ideal_lpf(x, Fs, cutoff)
%
%   x      : input signal
%   Fs     : sampling frequency in Hz
%   cutoff : low-pass cutoff frequency in Hz
%   y      : filtered signal in the time domain
%   f      : centered frequency axis in Hz
%   X      : centered FFT of the input signal
%   Y      : centered FFT after filtering

if nargin ~= 3
    error('Use ideal_lpf(x, Fs, cutoff).');
end

if isempty(x) || ~isvector(x)
    error('The input signal must be a non-empty vector.');
end

if ~isscalar(Fs) || Fs <= 0
    error('Fs must be a positive number.');
end

if ~isscalar(cutoff) || cutoff < 0 || cutoff > Fs/2
    error('The cutoff frequency must be between 0 and Fs/2.');
end

x = x(:);
N = length(x);

% Frequency bins that match fftshift for both even and odd N.
f = (-floor(N/2):ceil(N/2)-1)' * (Fs/N);

% Move the signal to the frequency domain.
X = fftshift(fft(x));

% Keep frequencies from -cutoff to +cutoff.
passband = abs(f) <= cutoff;
Y = X .* passband;

% Return to the time domain.
y = real(ifft(ifftshift(Y)));
end

function ssb = create_ssb(dsb, Fs, Fc, filterchoice, BW)
% Retain the lower sideband of a real DSB signal.
if nargin < 5, BW = 4000; end
assert(BW > 0 && BW < Fc && Fc + BW < Fs/2, ...
    'The sidebands must fit between DC and Nyquist.');
dsb = dsb(:);

switch lower(filterchoice)
    case 'ideal'
        N = numel(dsb);
        f = (-floor(N/2):ceil(N/2)-1)' * (Fs/N);
        spectrum = fftshift(fft(dsb));
        spectrum(abs(f) < Fc-BW | abs(f) > Fc) = 0;
        ssb = real(ifft(ifftshift(spectrum)));
    case 'butter'
        % Shift the positive LSB to [-BW/2, BW/2]. The adjacent USB starts
        % at +BW/2, where the finite transition band begins.
        t = (0:numel(dsb)-1)' / Fs;
        oscillator = exp(1i*2*pi*(Fc-BW/2)*t);
        [b, a] = butter(4, BW/Fs, 'low');
        filtered = filter(b, a, dsb .* conj(oscillator));
        % Restore the conjugate sideband to produce a real passband signal.
        ssb = 2*real(filtered .* oscillator);
    otherwise
        error('Select the ideal or butter filter.');
end
end

function [fm_signal, kf, delta_f] = fm_mod(message, Fs, Fc, BW, beta)
% Generate unit-amplitude FM with beta = peak frequency deviation / BW.
message = message(:);
peak = max(abs(message));
assert(~isempty(peak) && peak > 0 && beta > 0, ...
    'FM needs a nonzero message and a positive modulation index.');
delta_f = beta * BW;
assert(Fc-delta_f > 0 && Fc+delta_f < Fs/2, ...
    'The instantaneous frequency must remain between DC and Nyquist.');
kf = delta_f / peak;
t = (0:numel(message)-1)' / Fs;
message_integral = cumsum(message) / Fs;
fm_signal = cos(2*pi*Fc*t + 2*pi*kf*message_integral);
end

function [message, idx] = fm_demod(fm_signal, Fs, Fc, kf)
%recover a noise-free FM signal
% Differentiator followed by an envelope detector. Works for both FM types.
% idx gives the corresponding sample indices in the original FM/message.

    x = fm_signal(:);
    assert(numel(x) >= 30 && Fs > 0 && kf > 0 && Fc > 0,'Invalid FM signal or parameters.');

    % differentiator (unscaled first difference)
    d = diff(x);
    L = min(round(0.02*Fs), floor((length(d)-1)/10));
    if L >= 2
        w = 0.5 - 0.5*cos(pi*(0:L-1)'/(L-1));
        d(1:L) = d(1:L).*w;
        d(end-L+1:end) = d(end-L+1:end).*flipud(w);
    else
        L = 0;
    end

    %Envelope of the differentiated FM carrier.
    env = envelope_detect(d);

    %correct the finite-difference gain. For a unit-amplitude FM
    %carrier, env = 2*sin(pi*f_inst/Fs), with 0 < f_inst < Fs/2.
    %inverting this relation avoids the error of treating diff as an
    %exact continuous differentiator at Fc/Fs = 0.2.
    keep = (L+1:length(d)-L)';
    f_inst = (Fs/pi)*asin(min(max(env(keep)/2, 0), 1));

    % Remove the carrier/DC term, then undo frequency sensitivity.
    message = (f_inst - Fc)/kf;

    % The modulator uses cumsum(m)/Fs, so diff pairs with m(2:end).
    idx = keep + 1;
end

function recovered = coherent_detect(received, Fs, localFreq, BW, phaseDeg)
% Mix with the local oscillator and retain the 4 kHz baseband.

if nargin < 5
    phaseDeg = 0;
end

received = received(:);
t = (0:length(received)-1)' / Fs;

localCarrier = cos(2*pi*localFreq*t + deg2rad(phaseDeg));

mixed = 2 * received .* localCarrier;

recovered = ideal_lpf(mixed, Fs, BW);

end

function env = envelope_detect(x)
% The analytic signal envelope applies to AM and differentiated FM.
env = abs(hilbert(x(:)));
end
