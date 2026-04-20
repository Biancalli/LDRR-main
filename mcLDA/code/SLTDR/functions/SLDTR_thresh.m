%%
% Trace Ratio Optimization for High-Dimensional Multi-Class Discrimination
% Soft-thresholding

% V_ini: initial subspace
% lambda : positive scalar between 0 and 1
% p : dimension of data
% r : dimension of the discriminant space
% Produce p x r discrimant subspace, orthonormal columns

function [Vnew] = SLDTR_thresh(V_ini, lambda, p, r)

% Simple group-wise thresholding
Vnew = V_ini;
V    = Vnew;
del  = sqrt(sum(V.^2, 2));
Vnew = max(0, 1 - max(del)*lambda./repmat(del, 1, r)).* V;
    
[Vnew,~] = qr(Vnew,0);

if rank(Vnew) < r
    Vnew = zeros(p,r);
end


end
