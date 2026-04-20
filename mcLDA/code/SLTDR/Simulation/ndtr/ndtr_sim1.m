%%
% Sparse Linear Discrimination with Trace Regularization
%datapath = '/Volumes/Samsung_T5/Data/RT_LDA_simData/';
%addpath('/Users/heecheolchung/Dropbox/MATLAB/TraceRatio20/functions')
datapath = '/work/jalab/RT_LDA_simData/'
addpath('/home/hc32681/RT_LDA/ndtr/funcs')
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

p = 1000;
nn = 2; % Two settings of sample sizes
K  = 3;
ns = [30*K,50*K];  % Balanced sample size
nsetting = 6;

% s out of p variables are relevant to classification
%s  = [round(p/5), round(p/10), round(p/20), round(p/50)] ;
s  = [round(p/10), round(p/20)] ;
nsp = length(s);

V_est   = cell(nsetting,nsp,nn);
testErr = zeros(nsetting,nsp,nn);


for in = 1:nn
    n = ns(in);
    for isp = 1:nsp
        for isetting = 1:nsetting
            
Xtr = csvread(strcat(datapath,'n',num2str(ns(in)),'s',num2str(s(isp)),...
              '/','Xtr',num2str(isetting),'_',num2str(irep),'.csv') );
Xtu = csvread(strcat(datapath,'n',num2str(ns(in)),'s',num2str(s(isp)),...
                '/','Xtu',num2str(isetting),'_',num2str(irep),'.csv') );
Xte = csvread(strcat(datapath,'n',num2str(ns(in)),'s',num2str(s(isp)),...
                '/','Xte',num2str(isetting),'_',num2str(irep),'.csv') );
Ytr = csvread(strcat(datapath,'n',num2str(ns(in)),'s',num2str(s(isp)),...
                '/','Ytr',num2str(isetting),'_',num2str(irep),'.csv') );
Ytu = csvread(strcat(datapath,'n',num2str(ns(in)),'s',num2str(s(isp)),...
                '/','Ytu',num2str(isetting),'_',num2str(irep),'.csv') );
Yte = csvread(strcat(datapath,'n',num2str(ns(in)),'s',num2str(s(isp)),...
                '/','Yte',num2str(isetting),'_',num2str(irep),'.csv') );
vdisc=csvread(strcat(datapath,'n',num2str(ns(in)),'s',num2str(s(isp)),...
                '/','vdisc',num2str(isetting),'_',num2str(irep),'.csv') );

Xtr = stdize(Xtr);
Xtu = stdize(Xtu);
Xte = stdize(Xte);            
            
r           = max(Ytr)-1;
[ntrain, p] = size(Xtr);
[nval, ~]   = size(Xtu);

nC = max(Ytr); M = mean(Xtr);
XTc = Xtr - repmat(M, ntrain, 1);
[Q, D, ~] = svd(XTc', 'econ');

St = cov(Xtr)*(ntrain - 1);
Sw = zeros(p);
for k = 1:nC
    nk = sum(Ytr == k);
    datak = Xtr(Ytr == k,:);
    Sw = Sw + (nk-1)*cov(datak);
end
Sb = St - Sw;

ng_alpha = 30; ng_lambda = 30;
gr_alpha = linspace(0,  1, ng_alpha+2);
gr_alpha = gr_alpha(2:end-1);
                
gr_lambda= logspace(0, 2, ng_lambda +2 )/(10^2);
gr_lambda= gr_lambda(2:end-1);


% imeth = 2 corresponds to non-sparse DTR
if imeth == 2
    gr_lambda = 0;
    ng_lambda = 1;
end

TrainErr = zeros(length(gr_alpha), length(gr_lambda)) ;
ValErr   = zeros(length(gr_alpha), length(gr_lambda)) ;
V_array  = zeros(length(gr_alpha), length(gr_lambda), p, r) ;
V_opt    = zeros(p,r) ;

alpha_opt  = zeros(1,1); lambda_opt = zeros(1,1);


L0        = zeros( size(gr_alpha,2), size(gr_lambda,2));
%alpha = gr_alpha(5);%lambda= gr_lambda(20);
%tic
parfor ialpha = 1:ng_alpha
    [V_ini, L1, L2] = SLDTR_Ini(Q, Sw, Sb, gr_alpha( ialpha ) , r);
    for ilambda = 1:ng_lambda
        [V1]= SLDTR_thresh(V_ini, gr_lambda( ilambda ), p, r);
        V_array( ialpha, ilambda, :,:) = V1;
        
        if norm(V1) ~= 0
        VXtr = Xtr*V1;       
        VXtu = Xtu*V1;
        
        fit3nn = fitcknn(VXtr,Ytr,...
            'NumNeighbors',3,'Standardize',1,'BreakTies', 'nearest');

        TrainErr(ialpha, ilambda) = mean( fit3nn.predict(VXtr) ~= Ytr );
        ValErr(ialpha, ilambda)    = mean( fit3nn.predict(VXtu) ~= Ytu );        
        else
           TrainErr( ialpha, ilambda) = 1;
           ValErr( ialpha, ilambda)   = 1;
        end
            
    end
end

minErr1  = min(min(ValErr(:,:)));
[I1, J1] = find(squeeze(ValErr(:,:)) == minErr1);
alpha_opt(1)  = gr_alpha( round(median(I1)) );
lambda_opt(1) = gr_lambda(round(median(J1)) );


best_para = [alpha_opt(1),lambda_opt(1)];
V_opt = squeeze( V_array(round(median(I1)), round(median(J1)), :,:) ) ;
best3nn = fitcknn(Xtr*V_opt,Ytr,'NumNeighbors',3,'Standardize',1,'BreakTies', 'nearest');

testErr(isetting, isp, in) = mean( best3nn.predict(Xte*V_opt) ~= Yte );
V_est{isetting,isp,in} = V_opt;


        end%isetting    
    end%isp
end%in

save( strcat('NDtr_res_',num2str(irep),'.mat' ), 'testErr','V_est')
delete(cpool)
