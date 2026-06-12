# ECG Wavelet Denoising in MATLAB

MATLAB demo for synthetic ECG denoising with adaptive wavelet thresholding.

## What It Does

- generates a synthetic ECG-like signal
- adds configurable noise
- compares adaptive BayesShrink-style wavelet denoising with baseline methods
- reports SNR, RMSE, PRD, and visual comparisons
- writes figures and performance data under `results/`

## Project Structure

```text
main.m                         main experiment entry point
generate_synthetic_ecg.m        synthetic ECG signal generator
add_noise_to_ecg.m              noise injection helper
adaptive_wavelet_denoise.m      adaptive wavelet threshold denoising
visushrink_denoise.m            baseline wavelet denoising
butterworth_denoise.m           baseline filter denoising
evaluate_denoising.m            metric calculation
plot_all_results.m              figure export
results/                        generated figures and MATLAB data
```

## Run

Open MATLAB in this folder and run:

```matlab
main
```

## Notes

The repository uses a synthetic ECG signal for reproducible demonstration. It does not include private medical records, personal documents, or coursework identity files.
