function y=frackem_poisson(lambda)
% Exact inverse-CDF Poisson sampling using base MATLAB only.
% Split large means into sums of independent Poisson variables to avoid exp underflow.
assert(all(isfinite(lambda(:))) && all(lambda(:)>=0));
parts=max(1,ceil(max(lambda(:))/100));mu=lambda/parts;y=zeros(size(lambda));
for part=1:parts
    u=rand(size(mu));p=exp(-mu);cdf=p;k=0;active=u>cdf;
    while any(active(:))
        k=k+1;p(active)=p(active).*mu(active)/k;
        cdf(active)=cdf(active)+p(active);y(active)=y(active)+1;
        active=u>cdf;
        assert(k<1000,'Poisson inversion failed to converge.');
    end
end
end
