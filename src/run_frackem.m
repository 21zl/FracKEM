function result = run_frackem(overrides)
% Rebuild MLEM priors, GIF, XYT fractional features, 24 kernels, and final KEM.
% No cached priors/reconstructions and no access to any parent project folder.
cfg=frackem_defaults();
if nargin>0
    names=fieldnames(overrides);
    for i=1:numel(names)
        assert(isfield(cfg,names{i}),'Unknown parameter: %s',names{i});
        cfg.(names{i})=overrides.(names{i});
    end
end
validateattributes(cfg.seed,{'numeric'},{'scalar','integer','nonnegative','finite'});
validateattributes(cfg.count,{'numeric'},{'scalar','positive','finite'});
validateattributes(cfg.random_fraction,{'numeric'},{'scalar','>=',0,'<',1});
validateattributes(cfg.alpha,{'numeric'},{'scalar','>',0,'<=',1});
for name={'pre_iterations','iterations','neighbors','knn_block_size'}
    validateattributes(cfg.(name{1}),{'numeric'},{'scalar','integer','positive','finite'});
end
for name={'sigma','gif_epsilon_relative'}
    validateattributes(cfg.(name{1}),{'numeric'},{'scalar','positive','finite'});
end
validateattributes(cfg.gif_radius,{'numeric'},{'scalar','integer','nonnegative','finite'});
assert(any(strcmp(cfg.knn_backend,{'auto','block'})));
assert(any(strcmp(cfg.figure_visible,{'on','off'})));
root=fileparts(fileparts(mfilename('fullpath')));
if isempty(cfg.output_dir),cfg.output_dir=fullfile(root,'results',sprintf('seed%02d',cfg.seed));end
if ~exist(cfg.output_dir,'dir'),mkdir(cfg.output_dir);end
timer=tic;original_rng=rng;restore_rng=onCleanup(@()rng(original_rng)); %#ok<NASGU>
data=load(fullfile(root,'data','zubal_system.mat'));
G=data.G;model=data.model;imgsiz=size(model);T=size(data.scant,1);n=numel(model);
assert(isequal(imgsiz,[111 111]) && T==24 && cfg.neighbors<=n);
dt=double(diff(data.scant,1,2))'/60;
time_seconds=mean(double(data.scant),2)';
assert(isequal(round(dt*60),[20*ones(1,4),40*ones(1,4),60*ones(1,4),180*ones(1,4),300*ones(1,8)]));
truth=zeros(n,T);labels=[0 32 64 128 196 255];
for j=1:numel(labels)
    truth(model(:)==labels(j),:)=repmat(double(data.TAC(:,j))'.*dt,nnz(model==labels(j)),1);
end
% Forward simulation: attenuated true events + uniform random events; no PSF/scatter.
attenuation=exp(-(G*double(data.u(:)))/10);
signal=attenuation.*(G*truth);
random=repmat(mean(signal,1)*cfg.random_fraction/(1-cfg.random_fraction),size(G,1),1);
scale=cfg.count/sum(signal+random,'all');ni=attenuation*scale;ri=random*scale;
expected=signal*scale+ri;
if cfg.seed==8 && cfg.count==8e6 && cfg.random_fraction==0.2
    acquired=load(fullfile(root,'data','observations_seed08.mat'));
    yi=double(acquired.yi);observation_source='bundled exact seed08 main-study acquisition';
else
    rng(cfg.seed,'twister');yi=frackem_poisson(expected);
    observation_source='new base-MATLAB inverse-CDF Poisson realization';
end
assert(isequal(size(yi),size(expected)) && abs(sum(expected,'all')-cfg.count)<1e-6);
fprintf('FracKEM: seed%d, %d frames, expected %.0f events, observed %.0f.\n',cfg.seed,T,cfg.count,sum(yi,'all'));
fprintf('[1/5] Dynamic-frame MLEM priors (%d iterations)...\n',cfg.pre_iterations);
target_prior=frackem_em(G,yi,ni,ri,[],cfg.pre_iterations);
groups={1:16,17:20,21:24};yc=zeros(size(G,1),3);rc=yc;composite_dt=zeros(1,3);
for g=1:3,ids=groups{g};yc(:,g)=sum(yi(:,ids),2);rc(:,g)=sum(ri(:,ids),2);composite_dt(g)=sum(dt(ids));end
fprintf('[2/5] Three composite MLEM priors and 3x3 Gaussian prefilter...\n');
composite_prior=frackem_em(G,yc,ni,rc,[],cfg.pre_iterations);
prefilter_sigma=3/(4*sqrt(2*log(2)));[gx,gy]=meshgrid(-1:1);h=exp(-(gx.^2+gy.^2)/(2*prefilter_sigma^2));h=h/sum(h(:));
U=zeros(n,3);
for g=1:3,image=conv2(reshape(composite_prior(:,g),imgsiz),h,'same');U(:,g)=image(:)/composite_dt(g);end
raw_rate=target_prior./dt;rate=zeros(n,T);guide_index=zeros(1,T);gif_epsilon=zeros(1,T);
fprintf('[3/5] Composite-guided GIF and fractional XYT SUM features...\n');
for f=1:T
    g=find(time_seconds(f)>=[0 1200 2400] & time_seconds(f)<[1200 2400 3600],1);guide_index(f)=g;
    [Q,gif_epsilon(f)]=frackem_gif(reshape(U(:,g),imgsiz),reshape(raw_rate(:,f),imgsiz),cfg.gif_radius,cfg.gif_epsilon_relative);
    rate(:,f)=Q(:);
end
[Dx,Dy,Dt]=frackem_fractional(rate,imgsiz,time_seconds,cfg.alpha);
fprintf('[4/5] %d joint-feature kernels, shared sigma=%g, equal-weight mean...\n',T,cfg.sigma);
Kmean=sparse(n,n);backends=cell(1,T);
for f=1:T
    [K,backends{f}]=frackem_kernel(U,[Dx(:,f),Dy(:,f),Dt(:,f)],cfg);
    Kmean=Kmean+K/T;
    if mod(f,4)==0,fprintf('  kernel %d/%d; %.1f s elapsed\n',f,T,toc(timer));end
end
assert(max(abs(full(sum(Kmean,2))-1))<1e-10 && all(nonzeros(Kmean)>=0));
fprintf('[5/5] Final independent-frame KEM (%d iterations)...\n',cfg.iterations);
selected_frames=[2 12 24];
X=frackem_em(G,yi,ni,ri,Kmean,cfg.iterations);
elapsed=toc(timer);
result=struct('X',X,'rate',X./dt,'truth',truth,'dt_minutes',dt,'time_seconds',time_seconds, ...
    'model',model,'selected_frames',selected_frames, ...
    'config',cfg,'elapsed_seconds',elapsed,'output_dir',cfg.output_dir, ...
    'observation_source',observation_source,'observed_events',sum(yi,'all'), ...
    'knn_backends',{backends},'mean_kernel_degree',mean(full(sum(spones(Kmean),2))), ...
    'kernel_max_row_sum_error',max(abs(full(sum(Kmean,2))-1)));
if cfg.make_figures,frackem_plot(result);end
fprintf('DONE: %d dynamic frames reconstructed; elapsed %.1f s.\n',T,elapsed);
end
