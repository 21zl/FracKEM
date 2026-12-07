function [X,snapshots] = frackem_em(G,yi,ni,ri,K,iterations,checkpoints,selected_frames)
% Frame-integral Poisson EM; a=1 initially, x=K*a. No PSF or post-filter.
% Empty K means ordinary MLEM. All frame columns update independently.
if nargin<7,checkpoints=[];end
if nargin<8,selected_frames=[];end
n=size(G,2);T=size(yi,2);identity=isempty(K);
if isvector(ni),ni=repmat(ni(:),1,T);end
sens=G'*ni;if ~identity,sens=K'*sens;end
mask=sens>0;sens(~mask)=1;
a=ones(n,T);a(~mask)=0;yeps=mean(yi,1)*1e-9;
snapshots=zeros(n,numel(selected_frames),numel(checkpoints));
for it=1:iterations
    if identity,z=a;else,z=K*a;end
    yb=ni.*(G*z)+ri;
    ratio=yi./(yb+yeps);ratio(yb==0 & yi==0)=1;
    back=G'*(ni.*ratio);if ~identity,back=K'*back;end
    a=a./sens.*back;a(~mask)=0;
    k=find(checkpoints==it,1);
    if ~isempty(k)
        if identity,z=a;else,z=K*a;end
        snapshots(:,:,k)=z(:,selected_frames);
    end
end
if identity,X=a;else,X=K*a;end
assert(all(isfinite(X(:))) && all(X(:)>=0),'EM produced invalid images.');
end
