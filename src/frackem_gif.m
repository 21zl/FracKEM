function [q,epsilon] = frackem_gif(I,p,r,epsilon_relative)
% Scalar guided filter using truncated local means (no padded-zero bias).
% I: composite guide, p: dynamic-frame activity rate. Epsilon uses GUIDE max.
peak=max(I(:));if peak==0,peak=1;end
epsilon=max(realmin,epsilon_relative*peak^2);
w=ones(2*r+1);counts=conv2(ones(size(I)),w,'same');
boxmean=@(x)conv2(x,w,'same')./counts;
muI=boxmean(I);mup=boxmean(p);
variance=boxmean(I.*I)-muI.*muI;
covariance=boxmean(I.*p)-muI.*mup;
a=covariance./(variance+epsilon);b=mup-a.*muI;
q=max(boxmean(a).*I+boxmean(b),0);
assert(all(isfinite(q(:))),'GIF produced invalid values.');
end
