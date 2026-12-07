# FracKEM: Zubal dynamic PET simulation

Standalone MATLAB code for fractional spatiotemporal kernel reconstruction.
The spatial intensity kernel and fractional derivative kernel share one
bandwidth, `cfg.sigma`, with default value **1**.

中文快速开始：下载后，在 MATLAB 中打开 `demo.m`，点击“运行”即可。
空间强度特征核和分数阶导数特征核使用同一个 `cfg.sigma`，默认值为 1。

## Run the demo

1. Clone or download this repository.
2. Open `demo.m` in MATLAB and click **Run**.

The demo generates the dynamic/composite MLEM priors, applies guided filtering,
extracts fractional XYT features, builds a common kernel, and reconstructs
all 24 frames. The only file it generates is a reconstruction PNG for frames
2, 12 and 24, under `results/seed08/`. All reconstructed arrays remain available
as `result.X` and `result.rate` in the MATLAB workspace.

```matlab
run('demo.m')
```

To change the shared kernel bandwidth:

```matlab
addpath('src');
cfg = frackem_defaults();
cfg.sigma = 1;                 % Same bandwidth for intensity and derivative kernels
cfg.alpha = 0.5;
cfg.figure_visible = 'off';    % For batch runs
result = run_frackem(cfg);
```

Set `cfg.output_dir` to a different directory when keeping multiple runs.
`cfg.make_figures = false` runs reconstruction without creating a figure.

## Requirements

- MATLAB R2019b or newer; validated with MATLAB R2022a.
- Base MATLAB is sufficient. No required Image Processing, Statistics,
  Deep Learning or Parallel Computing Toolbox; no Python, GPU or downloads.
- Normal MATLAB is needed for plotting. With `-nojvm`, disable figures.
- Approximately 4 GB of available memory is recommended.

The default KNN backend uses `knnsearch` when Statistics and Machine Learning
Toolbox is available. Otherwise a blocked exact KNN implementation uses base
MATLAB `mink`. Set `cfg.knn_backend = 'block'` to select this implementation
explicitly. Exact-distance ties can select different neighbors across backends.

## Default simulation settings

| Parameter | Value |
|---|---|
| Phantom | 2D Zubal brain, 111 × 111 pixels, 1 mm × 1 mm |
| Dynamic acquisition | 24 frames, 60 min |
| Frame durations | 4 × 20 s, 4 × 40 s, 4 × 60 s, 4 × 180 s, 8 × 300 s |
| Projection geometry | Siddon system matrix, 336 radial bins × 192 views |
| Expected events | 8,000,000, including 20% uniform random expectation |
| Corrections | Known attenuation and random expectation; no PSF or scatter |
| Dynamic/composite MLEM priors | 60 iterations |
| Composite intervals | 0–20, 20–40 and 40–60 min |
| Composite Gaussian prefilter | 3 × 3; standard deviation ≈ 0.637 pixels |
| Guided image filter | Radius 1; relative regularization 10⁻³ |
| Fractional features | X, Y and T; Caputo L1; α = 0.5 |
| Bilateral combination | Signed (left + right)/2 |
| Initial global neighbors | 48, including the target voxel |
| Shared kernel bandwidth | σ = 1 for both feature blocks |
| Kernel averaging | Equal arithmetic mean of all 24 frame kernels |
| Final KEM reconstruction | 60 iterations per frame, using the same common kernel |

The Gaussian prefilter standard deviation and the shared kernel bandwidth
`cfg.sigma` are different parameters. Changing `cfg.sigma` affects the kernel
feature distances and weights; it does not change the prefilter or GIF.

## Method details

Three composite activity columns supply the spatial intensity features.
GIF is applied to each dynamic MLEM activity image, using its corresponding
composite as the guide. Its regularizer is
`epsilon = cfg.gif_epsilon_relative * max(guide(:))^2`; both inputs are raw
activity rates, and the output is clamped nonnegative.

The filtered dynamic images supply the signed fractional X, Y and T features.
Spatial derivatives use unit pixel spacing, and temporal derivatives use
actual nonuniform frame centers in seconds. The bilateral operator is
`(left + right)/2`, using the signed reflected-coordinate right derivative.
There is no additional TAC smoothing or temporal interpolation.

Each feature channel is divided by its sample standard deviation. With
normalized feature vectors `v` (intensity) and `d` (derivatives), and feature
counts `m` and `q`, the unnormalized neighbor weight is

```text
w(i,j) = exp(-||v(i)-v(j)||² / (2 m sigma²))
       * exp(-||d(i)-d(j)||² / (2 q sigma²))
```

The same `sigma` is also used in both feature blocks during global KNN search.
Weights are normalized so each kernel row sums to one. The 24 frame kernels
are averaged without truncation, symmetrization or tissue-label masking.
The mean kernel is then used for every reconstructed frame. Ground truth is
used for forward simulation and for the reference image in the output figure;
it is not used for GIF guidance, feature extraction or reconstruction updates.

## Input data

- `data/zubal_system.mat`: phantom labels, attenuation map, TACs, frame times
  and the sparse unblurred projection matrix.
- `data/observations_seed08.mat`: input Poisson acquisition for seed08, stored
  losslessly as integer counts.
- `data/manifest.json`: input dimensions, provenance and SHA-256 checksums.

The repository includes simulation inputs, not precomputed reconstructions,
figures, kernels or result examples. Every run recomputes all priors, filters,
features, kernels and final reconstructions.

The default uses the exact seed08 acquisition from the main experiment.
Changing `cfg.seed`, `cfg.count` or `cfg.random_fraction` generates a new
acquisition with a base-MATLAB inverse-CDF Poisson sampler. Its samples are
reproducible but do not match `poissrnd` bit-for-bit for the same seed.
The bundled matrix fixes the demo image grid, attenuation alignment and
scanner geometry; changing them requires compatible simulation inputs.

## Source layout

```text
demo.m                    Entry point; edit cfg.sigma here
src/frackem_defaults.m    Default simulation and method parameters
src/run_frackem.m         Complete simulation/reconstruction pipeline
src/frackem_kernel.m      Shared-sigma feature kernel and global KNN
src/frackem_fractional.m  Signed Caputo XYT features
src/frackem_gif.m         Composite-guided filtering
src/frackem_em.m          MLEM/KEM updates
src/frackem_poisson.m     Toolbox-free Poisson sampling
src/frackem_plot.m        Reconstruction image output
data/                    Simulation inputs
tests/test_frackem.m      Operator and numerical property checks
```

## Checks

```matlab
addpath('tests');
test_frackem;
```

The checks cover GIF scaling, Caputo constant/SUM conventions, toolbox-free
KNN, equal treatment of the two feature blocks under the shared bandwidth,
weight spreading as sigma increases, kernel row sums, EM consistency and
Poisson sampling. The full demo is also checked from a clean directory
against the default main-study reconstruction.

## Attribution

The phantom and TAC inputs are the Zubal-based simulation data used in this
project. Their provenance is recorded under `data/`. The bundled projection
matrix was generated with the project's Siddon scanner model.
