%%
% Trace Ratio Optimization for High-Dimensional Multi-Class Discrimination
%datapath = '/Volumes/Samsung_T5/Data/RT_LDA_realData/';
%addpath('/Users/heecheolchung/Dropbox/MATLAB/TraceRatio20/functions')
datapath = '/work/jalab/RT_LDA_realData/'
resultpath = '/home/hc32681/RT_LDA/Realdata/_results/'
%---------------------------------------------------------------
irep = 1
%---------------------------------------------------------------
imeth = 2; %Non-sparse DTR
%---------------------------------------------------------------
cl=parcluster('local');
t=tempname();
mkdir(t);
cl.JobStorageLocation=t;
cpool = parpool(cl,5)
datetime()
data_names = readtable( strcat(datapath,'dataNames.csv'),'ReadVariableNames',false) ;
data_names = table2cell(data_names);
data_names = data_names(1:(end-1) );
ndata   = size(data_names,2);

Kfolds  = csvread( strcat(datapath,'Kfolds.csv') );

V_est   = cell(1,ndata);
trainErr= zeros(1,ndata);
testErr = zeros(1,ndata);

ntune = 10;
ng_alpha = 10; ng_lambda = 30;
gr_alpha = linspace(1e-3, 1-1e-3, ng_alpha);
gr_lambda= logspace(1e-3, 2-1e-3, ng_lambda)/(10^2);


% imeth = 2 corresponds to non-sparse DTR
if(imeth == 2)   gr_lambda = 0;  ng_lambda=1; end

for dd = 1:ndata

K = Kfolds(dd);
Xtr = csvread( strcat(datapath,data_names{dd},'/', 'Xtr','_',num2str(irep),'.csv') );
Ytr = csvread( strcat(datapath,data_names{dd},'/', 'Ytr','_',num2str(irep),'.csv') );
Xte = csvread( strcat(datapath,data_names{dd},'/', 'Xte','_',num2str(irep),'.csv') );
Yte = csvread( strcat(datapath,data_names{dd},'/', 'Yte','_',num2str(irep),'.csv') );
tuInd=   csvread( strcat(datapath,data_names{dd},'/','tuInd','_',num2str(irep),'.csv') );
r           = max(Ytr)-1;
pp          = size(Xtr, 2);


TrainErr = zeros(length(gr_alpha), length(gr_lambda)) ;
ValErr   = zeros(length(gr_alpha), length(gr_lambda)) ;





for itune = 1:ntune
    
    xtr = Xtr(tuInd(:,itune)==2,:);ytr = Ytr(tuInd(:,itune)==2);
    xvl = Xtr(tuInd(:,itune)==1,:);yvl = Ytr(tuInd(:,itune)==1);
    
    dropv1 = find( var(xtr) == 0 ); % Drop the variables with variance 0
    dropv2 = find( var(xvl) == 0 ); % Drop the variables with variance 0
    dropv  = union(dropv1,dropv2);
    if size(dropv,2) == 0
        xtr = stdize(xtr);
        xvl = stdize(xvl);
    else
        xtr = stdize(xtr(:,setdiff(1:pp,dropv)) );
        xvl = stdize(xvl(:,setdiff(1:pp,dropv)) );
    end
    
    [ntr, p] = size(xtr);
    [nvl, ~] = size(xvl);

    nC = max(ytr); M = mean(xtr);
    xtc = xtr - repmat(M, ntr, 1);
    [Q, D, ~] = svd(xtc', 'econ');
    
    St = cov(xtr)*(ntr - 1);
    Sw = zeros(p);
    for kk = 1:nC
        nk    = sum(ytr == kk);
        datak = xtr(ytr == kk,:);
        Sw    = Sw + (nk-1)*cov(datak);
    end
    Sb = St - Sw;
    alpha_opt  = zeros(1,1); lambda_opt = zeros(1,1);


    parfor ialpha = 1:ng_alpha
        [V_ini, ~, ~] = SLDTR_Ini(Q, Sw, Sb, gr_alpha( ialpha ) , r);
        for ilambda = 1:ng_lambda
            [V1]= SLDTR_thresh(V_ini, gr_lambda( ilambda ), p, r);
        
            if norm(V1) ~= 0
                Vxtr = xtr*V1;
                Vxvl = xvl*V1;
                fit3nn = fitcknn(Vxtr,ytr,...
                    'NumNeighbors',3,'Standardize',1,'BreakTies', 'nearest');
                TrainErr(ialpha, ilambda)   = ...
                    TrainErr(ialpha, ilambda) + mean( fit3nn.predict(Vxtr) ~= ytr );
                ValErr(ialpha, ilambda)     = ...
                    ValErr(ialpha, ilambda)   + mean( fit3nn.predict(Vxvl) ~= yvl );     
            else
                TrainErr( ialpha, ilambda) = ...
                    TrainErr( ialpha, ilambda) + 1;
                ValErr( ialpha, ilambda)   = ...
                    ValErr( ialpha, ilambda) + 1;
            end
        end
    end
    
end

ValErr = ValErr./ntune; % Validation error


minErr1  = min(min(ValErr(:,:)));
[I1, J1] = find(squeeze(ValErr(:,:)) == minErr1);
alpha_opt(1)  = gr_alpha( round(median(I1)) );
lambda_opt(1) = gr_lambda(round(median(J1)) );

best_para = [alpha_opt(1),lambda_opt(1)];

    dropv1 = find( var(Xtr) == 0 );
    dropv2 = find( var(Xte) == 0 );
    dropv  = union(dropv1,dropv2);
    if size(dropv,2) == 0
        Xtr = stdize(Xtr);
        Xte = stdize(Xte);
    else
        Xtr = stdize(Xtr(:,setdiff(1:pp,dropv)) );
        Xte = stdize(Xte(:,setdiff(1:pp,dropv)) );
    end

p  = size(Xtr,2);
St = cov(Xtr)*(size(Xtr,1) - 1);
Sw = zeros(p);
    for kk = 1:nC
        nk    = sum(Ytr == kk);
        datak = Xtr(Ytr == kk,:);
        Sw    = Sw + (nk-1)*cov(datak);
    end
Sb = St - Sw;
M = mean(Xtr);
Xtc = Xtr - repmat(M, size(Xtr,1), 1);
[Q, D, ~] = svd(Xtc', 'econ');

[V_ini, L1, L2] = SLDTR_Ini(Q, Sw, Sb, alpha_opt(1) , r);
[V_opt]         = SLDTR_thresh(V_ini, lambda_opt(1), p, r);

best3nn = fitcknn(Xtr*V_opt,Ytr,'NumNeighbors',3,'Standardize',1,'BreakTies', 'nearest');

trainErr(dd) = mean( best3nn.predict(Xtr*V_opt) ~= Ytr );
testErr(dd)  = mean( best3nn.predict(Xte*V_opt) ~= Yte );
V_est{dd} = V_opt;


end


save( strcat(resultpath,'NDtr_res_',num2str(irep),'.mat' ), 'testErr', 'trainErr', 'V_est','best_para')
delete(cpool)


















