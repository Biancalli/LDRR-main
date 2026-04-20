%%
% Trace Ratio Optimization for High-Dimensional Multi-Class Discrimination
% Initial subspace

% Q: p x (n-1) orthonormal basis of S_t -> to obtain the initial 
% Sw: p x p, pooled within-class covariance
% Sb: p x p, between-class covariance
% alpha : Trace regularization parameter
% r : dimension of the discriminant space



function [V_ini,L1, L2] = SLDTR_Ini(Q, Sw, Sb, alpha, r)

n = size(Q,2);
S = Q'*((1-alpha)*Sb - alpha*Sw)*Q;   % n x n

[C, L] = eig(S);

L1 = min(diag(L));
L2 = max(diag(L));

[L, I] = sort(diag(L), 'descend');

C = C(:,I(1:r));

V_ini = Q*C;






