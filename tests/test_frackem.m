function test_frackem()
% Small operator/property tests. Does not need the system matrix or toolboxes.
root=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(root,'src'));rng(17);
I=rand(9,8);p=rand(9,8);
[q,e]=frackem_gif(I,p,1,.001);[scaled,es]=frackem_gif(I*7,p*5,1,.001);
assert(norm(scaled-5*q,'fro')<1e-11 && abs(es/e-49)<1e-10);
[x,y,t]=frackem_fractional(ones(30,4),[5 6],[10 25 80 140],.5);
assert(max(abs([x(:);y(:);t(:)]))<1e-12);
[~,~,t]=frackem_fractional(repmat([10 25 80 140],30,1),[5 6],[10 25 80 140],1);
assert(max(abs(t(:,2:3)),[],'all')<1e-12); % SUM of signed left/right slopes cancels inside.
cfg=frackem_defaults();cfg.neighbors=4;cfg.knn_backend='block';cfg.knn_block_size=7;
[K,backend]=frackem_kernel(rand(30,3),rand(30,3),cfg);
assert(strcmp(backend,'block') && max(abs(full(sum(K,2))-1))<1e-12);
assert(all(full(diag(K))>0) && all(full(sum(spones(K),2))==4));
% A shared bandwidth must treat equal-sized intensity/derivative blocks alike.
probe=rand(12,3);zero=zeros(12,3);shared=cfg;shared.neighbors=12;
for sigma=[.5 1 2]
    shared.sigma=sigma;
    intensity=frackem_kernel(probe,zero,shared);
    derivative=frackem_kernel(zero,probe,shared);
    assert(norm(intensity-derivative,'fro')<1e-11);
end
shared.sigma=.5;narrow=frackem_kernel(probe,probe,shared);
shared.sigma=2;wide=frackem_kernel(probe,probe,shared);
assert(all(diag(narrow)>diag(wide))); % Increasing sigma spreads positive weights.
G=rand(18,30);truth=rand(30,3);n=.2+rand(18,3);b=ones(18,3)*.01;yi=n.*(G*truth)+b;
[X,S]=frackem_em(G,yi,n,b,K,4,[2 4],[1 3]);
for f=1:3
    ref=frackem_em(G,yi(:,f),n(:,f),b(:,f),K,4);
    assert(norm(ref-X(:,f))<1e-11);
end
assert(norm(S(:,:,2)-X(:,[1 3]),'fro')<1e-12);
z=frackem_poisson(ones(40000,1)*4);assert(abs(mean(z)-4)<.07 && abs(var(z)-4)<.18);
z=frackem_poisson(ones(10000,1)*250);assert(abs(mean(z)-250)<.7 && abs(var(z)-250)<14);
fprintf('PASS: GIF scaling; Caputo SUM; toolbox-free KNN; shared-sigma symmetry and weight spreading; kernel stochasticity; batched EM; Poisson sampling.\n');
end
