%% Generate various simulation data for SLDTR simulation study
function [Xtr, Xtu, Xte, Ytr, Ytu, Yte, vdisc] = SimulationData(p, n, K, ibal, isp, isetting)

% Arguments
% p: Dimension
% n: Size of training set.  Tunining set has the same size.
%    Testing set has 50 times n.
% K: number of classes (3 - 5)
% ibal: 1 - balanced, 2 - unbalanced (25 + 35 + 40 = 100%)
% isp: mean sparsity level s, where s=p/10, p/20
% isetting : Data setting. See Section 3.1 of the manuscript


% Outputs
% Xtr : Training data
% Xtu : Tuning data
% Xte : Test data
% Ytr : Training label
% Ytu : Tuning label
% Yte : Test label
% vdisc : Basis of discriminant space


Xtr = [];  % n x p
Xtu = [];  % n x p
Xte = [];  % 50n x p


s  = [round(p/10), round(p/20)] ; % s out of p variables are relevant to classification

vdisc = randn(s(isp), K-1)/5 + 2* binornd(1, .5, s(isp), K-1) - 1;  % basis of discriminant space
[vdisc, ~] = qr(vdisc, 0);  % orthogonal basis


% Covariance setting
if isetting == 1 || isetting == 3  % Three different covariances with three classes
    
    Sigma = cell(1,3);
    II = repmat((1:s(isp))',1,s(isp));
    JJ = repmat(1:s(isp),s(isp),1);
    
    Sigma{1} = .5*ones(s(isp)) + (1-.5)*eye(s(isp));    
    Sigma{2} = .8.^abs(II-JJ);
    Sigma{3} =  eye(s(isp));
    
    
elseif isetting == 2 || isetting == 4 % Common covariance, AR(.8)
    
    r = .8;
    II = repmat((1:p)',1,p);
    JJ = repmat(1:p,p,1);
    Sigma=r.^abs(II-JJ);
    
elseif isetting == 5 || isetting == 6 % Identity covariance
    Sigma = eye(p);
    
end


if  isetting == 1 || isetting == 3  || ...
    isetting == 5 || isetting == 6
    
    aa= randn( s(isp), K-1 );
    aa= aa./repmat( sum( aa.^2 ).^(1/2),s(isp),1);
    Mu = [( 4 )*aa ]; % + randn(p,K-1)/10;
    Mu = [zeros(s(isp),1), Mu];
    Mu = [Mu;zeros(p-s(isp),K)];
    
elseif isetting == 2 ||  isetting == 4
    
    Mu = 4 *Sigma * [vdisc; zeros(p-s(isp), K-1)];
    Mu = [zeros(p,1), Mu];  % p x K

end 


% Class size
if ibal == 1 % balanced
        
    ntr = round(n/K)*ones(K-1,1);
    ntr = [ntr; n - sum(ntr)];                % Sample size of each class
    Ytr = kron([1:K], ones(1,round(n/K)))';   % Class label
        
elseif ibal == 2 % unbalanced, considered only if when K = 3;
    if K == 3
    ntr = round(n*[.25, .35])';
    ntr = [ntr;  n - sum(ntr)];               % 25%, 35%, 40%
    Ytr = [];
    
      for k = 1:K
          Ytr = [Ytr ; repmat(k, ntr(k),1)];  % Class label
      end
            
else
     disp('Unbalance setting error');
end
end
    
    ntu = ntr;      % Same tuning set size as the training
    nte = 50*ntr;   % Test set size (50 times the training set size)
    
    %n = size(Ytr,1);
    Ytu = Ytr;      % Traing and Tuning data label
    Yte = kron(Ytr, ones(50,1)); % Test data label
    

if isetting == 1   % multivariate normal

    for k = 1:K        
  Xtr = [Xtr; ...
      [mvnrnd(Mu(1:s(isp)    ,k)', Sigma{k},      ntr(k)),...
       mvnrnd(Mu(s(isp)+1:end,k)', eye(p-s(isp)), ntr(k) )]];
  Xtu = [Xtu; ...
      [mvnrnd(Mu(1:s(isp)    ,k)', Sigma{k},      ntu(k)),...
       mvnrnd(Mu(s(isp)+1:end,k)', eye(p-s(isp)), ntu(k) )]];
  Xte = [Xte; ...
      [mvnrnd(Mu(1:s(isp)    ,k)', Sigma{k},      nte(k)),...
       mvnrnd(Mu(s(isp)+1:end,k)', eye(p-s(isp)), nte(k) )]];
    end
    
elseif isetting == 2 % multivariate normal
    for k = 1:K
       
        Xtr = [Xtr; mvnrnd(Mu(:,k)', Sigma, ntr(k))];  % each n x p
        Xtu = [Xtu; mvnrnd(Mu(:,k)', Sigma, ntu(k))];  % each n x p
        Xte = [Xte; mvnrnd(Mu(:,k)', Sigma, nte(k))];  % each n x p
        
    end
elseif isetting == 3 % multivariate t(4)
    
    for k = 1:K
        
  Xtr = [Xtr; ...
      [mvtrnd(Sigma{k}, 4, ntr(k))+ repmat(Mu(1:s(isp),k)', ntr(k),1),...
       mvtrnd(eye(p-s(isp)), 4, ntr(k) )]];
  Xtu = [Xtu; ...
      [mvtrnd(Sigma{k}, 4, ntu(k))+ repmat(Mu(1:s(isp),k)', ntu(k),1),...
       mvtrnd(eye(p-s(isp)), 4, ntu(k) )]];
  Xte = [Xte; ...
      [mvtrnd(Sigma{k}, 4, nte(k))+ repmat(Mu(1:s(isp),k)', nte(k),1),...
       mvtrnd(eye(p-s(isp)), 4, nte(k) )]];
        
    end
    
    
elseif isetting == 4 % multivariate t(4)
    
    for k = 1:K
        
        Xtr = [Xtr; mvtrnd(Sigma, 4, ntr(k)) + repmat(Mu(:,k)', ntr(k),1)] ;  % each n x p
        Xtu = [Xtu; mvtrnd(Sigma, 4, ntu(k)) + repmat(Mu(:,k)', ntu(k),1)] ;  % each n x p
        Xte = [Xte; mvtrnd(Sigma, 4, nte(k)) + repmat(Mu(:,k)', nte(k),1)] ;  % each n x p
        
    end
elseif isetting == 5
    % Half signals from normal, half signals from uniform, independent
    
    ss = s(isp);
    ns = round(ss/2);
    
    for k = 1:K
        Xtr = [Xtr; mvnrnd(Mu(1:ns,k)', eye(ns), ntr(k)), ...
            sqrt(12)*(rand(ntr(k), ss - ns) -.5) + repmat(Mu(ns+1:ss, k)', ntr(k),1), ...
            mvnrnd(Mu(ss+1:p,k)', eye(p-ss), ntr(k))];
        
        Xtu = [Xtu;  mvnrnd(Mu(1:ns,k)', eye(ns), ntu(k)), ...
            sqrt(12)*(rand(ntu(k), ss - ns) - .5) + repmat(Mu(ns+1:ss, k)', ntu(k),1), ...
            mvnrnd(Mu(ss+1:p,k)', eye(p-ss), ntu(k))];
        
        Xte = [Xte; mvnrnd(Mu(1:ns,k)', eye(ns), nte(k)), ...
            sqrt(12)*(rand(nte(k), ss - ns) - .5) + repmat(Mu(ns+1:ss, k)', nte(k),1), ...
            mvnrnd(Mu(ss+1:p,k)', eye(p-ss), nte(k))];
    end
    
elseif isetting == 6
    % Half signals from normal, half signals from binary, independent
    
    ss = s(isp);
    ns = round(ss/2);
    
    for k = 1:K
        
        Xtr = [Xtr; mvnrnd(Mu(1:ns,k)', eye(ns), ntr(k)), ...
            2*(binornd(1, .5,  ntr(k), ss - ns) - .5) + repmat(Mu(ns+1:ss, k)', ntr(k),1), ...
            mvnrnd(Mu(ss+1:p,k)', eye(p-ss), ntr(k))];
        
        Xtu = [Xtu;  mvnrnd(Mu(1:ns,k)', eye(ns), ntu(k)), ...
             2*(binornd(1, .5,  ntr(k), ss - ns) - .5) + repmat(Mu(ns+1:ss, k)', ntu(k),1), ...
            mvnrnd(Mu(ss+1:p,k)', eye(p-ss), ntu(k))];
        
        Xte = [Xte; mvnrnd(Mu(1:ns,k)', eye(ns), nte(k)), ...
             2*(binornd(1, .5,  nte(k), ss - ns) - .5) + repmat(Mu(ns+1:ss, k)', nte(k),1), ...
            mvnrnd(Mu(ss+1:p,k)', eye(p-ss), nte(k))];
    end

else
    disp('Data setting error');
    
end





