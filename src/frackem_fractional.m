function [Dx,Dy,Dt] = frackem_fractional(rate,imgsiz,time_seconds,alpha)
% Caputo L1 features: (D_left + D_right)/2 in X,Y,T.
% The right derivative has the reflected-coordinate Caputo sign convention.
% Consequently the SUM is not the usual centered first derivative at alpha=1.
% Spatial intervals are one pixel; temporal intervals use true frame centers.
validateattributes(alpha,{'numeric'},{'scalar','real','>',0,'<=',1});
A=reshape(rate,[imgsiz size(rate,2)]);
Dx=axis_sum(A,2,alpha);Dy=axis_sum(A,1,alpha);
B=sum_operator(time_seconds,alpha);Dt=double(rate)*B';
end
function D=axis_sum(A,dim,alpha)
order=[setdiff(1:3,dim,'stable'),dim];V=permute(A,order);sz=size(V);
B=sum_operator(0:sz(end)-1,alpha);
D=reshape(ipermute(reshape(reshape(V,[],sz(end))*B',sz),order),[],size(A,3));
end
function B=sum_operator(t,alpha)
t=double(t(:)');assert(all(diff(t)>0));
L=l1(t,alpha);J=fliplr(eye(numel(t)));R=J*l1(-fliplr(t),alpha)*J;
B=(L+R)/2;
end
function L=l1(t,alpha)
T=numel(t);L=zeros(T);
for i=2:T
    if alpha==1
        w=1/(t(i)-t(i-1));L(i,i)=w;L(i,i-1)=-w;
    else
        for j=2:i
            w=((t(i)-t(j-1))^(1-alpha)-(t(i)-t(j))^(1-alpha))/((t(j)-t(j-1))*gamma(2-alpha));
            L(i,j)=L(i,j)+w;L(i,j-1)=L(i,j-1)-w;
        end
    end
end
end
