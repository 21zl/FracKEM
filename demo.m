%% FracKEM: self-contained Zubal dynamic PET demo
% Open this file in MATLAB and click Run. No working-directory change needed.
% MATLAB R2019b+; no required add-on toolboxes, Python, GPU, or downloads.
demo_root = fileparts(mfilename('fullpath'));
addpath(fullfile(demo_root, 'src'));

cfg = frackem_defaults();
cfg.seed = 8;                  % Bundled exact main-study noisy acquisition
cfg.alpha = 0.5;               % Signed bilateral SUM: (left + right)/2
cfg.sigma = 1;                % Shared bandwidth for intensity and XYT features
cfg.pre_iterations = 60;
cfg.iterations = 60;
cfg.make_figures = true;
if usejava('desktop')
    cfg.figure_visible = 'on';  % Show figures when Run is clicked in MATLAB
else
    cfg.figure_visible = 'off'; % Batch mode still saves all figures
end

% Optional: cfg.knn_backend = 'block'; forces toolbox-free exact KNN.
% Optional: cfg.seed = 9; generates fresh Poisson observations, without GT fitting.
result = run_frackem(cfg);
fprintf('\nResults: %s\n', result.output_dir);
