# Analog Communication Systems in MATLAB

A team project that simulates DSB, SSB, and FM modulation and demodulation using a 48 kHz speech recording.

- **DSB:** Suppressed- and transmitted-carrier signals, envelope detection, and coherent detection with carrier frequency and phase offsets.
- **SSB:** Lower-sideband generation with ideal and Butterworth filters, plus recovery under additive noise.
- **FM:** Narrowband and wideband FM generation, demodulation, and comparison with the original audio.

## Run the project

Open the repository folder in MATLAB with Signal Processing Toolbox installed. Keep `eric.wav` beside `run_all.m`, then run:

```matlab
run_all(false)
```

This runs the experiments without audio playback. Use `run_all` to enable playback. The script writes figures and recovered audio to `results/`.

The [project report](Analog%20report.pdf) contains the method, figures, and team credits.
