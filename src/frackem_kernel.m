function [K,backend] = frackem_kernel(U,D,cfg)
% Joint normalized block distance, global KNN, self included, row-normalized.
% Uses optional Statistics Toolbox KNN, otherwise exact blocked distances.
% One shared cfg.sigma for composite-intensity and fractional-XYT blocks.
sv=std(U,0,1);sv(sv<=0)=1;V=(U-mean(U,1))./sv;
sd=std(D,0,1);sd(sd<=0)=1;D=D./sd;
m=size(V,2);q=size(D,2);n=size(U,1);k=cfg.neighbors;
F=[V/(sqrt(m)*cfg.sigma),D/(sqrt(q)*cfg.sigma)];
backend='block';
if strcmp(cfg.knn_backend,'auto') && exist('knnsearch','file')==2 && license('test','Statistics_Toolbox')
    N=knnsearch(F,F,'K',k,'Distance','euclidean');backend='knnsearch';
else
    N=zeros(n,k);norms=sum(F.^2,2)';
    for first=1:cfg.knn_block_size:n
        ids=first:min(n,first+cfg.knn_block_size-1);
        dist=max(sum(F(ids,:).^2,2)+norms-2*(F(ids,:)*F'),0);
        [~,N(ids,:)]=mink(dist,k,2);
    end
end
self=(1:n)';missing=~any(N==self,2);N(missing,end)=self(missing);
dv=zeros(n,k);dd=dv;
for j=1:m,dv=dv+(V(:,j)-reshape(V(N,j),n,k)).^2;end
for j=1:q,dd=dd+(D(:,j)-reshape(D(N,j),n,k)).^2;end
W=exp(-dv/(2*m*cfg.sigma^2)).*exp(-dd/(2*q*cfg.sigma^2));
W=W./sum(W,2);rows=repmat(self,1,k);
K=sparse(rows(:),N(:),W(:),n,n);
assert(max(abs(full(sum(K,2))-1))<1e-10 && all(nonzeros(K)>=0));
end
