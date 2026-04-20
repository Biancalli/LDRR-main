%% Data generation
clear;clc;close all;
rng(0)
seeds = datasample(1:1e6,1e6,'Replace',false);
csvwrite('seeds.csv', seeds);
seedcount = 0;

K = 3; % Number of classes
nn = 2; % Two settings of sample sizes
ibal = 1;% Balanced sample size

%
datapath = '/Volumes/HC_Data/RT_LDA_simData/'


p = 1000;
ns = [30*K,50*K];  % Balanced sample size

nsetting = 6;

% s out of p variables are relevant to classification
%s  = [round(p/5), round(p/10), round(p/20), round(p/50)] ;
s  = [round(p/10), round(p/20)] ;
nsp = length(s);


ndata = 100; % Number of data replicates



%%

for in = 1:nn % Sample size
    n = ns(in);
    for isp = 1:nsp % Sparsity 
        for isetting = 1:nsetting % Data setting
            parfor ii = 1:ndata % Number of replicates

                rng(seeds(seedcount+ii),'twister')
                [Xtr, Xtu, Xte, Ytr, Ytu, Yte, vdisc] = SimulationData(p, n, K, ibal, isp, isetting);
                % Training data
                csvwrite(strcat(datapath,'n',num2str(ns(in)),'s',num2str(s(isp)),...
                 '/','Xtr',num2str(isetting),'_',num2str(ii),'.csv'),  Xtr );
                % Tuning data
                csvwrite(strcat(datapath,'n',num2str(ns(in)),'s',num2str(s(isp)),...
                 '/','Xtu',num2str(isetting),'_',num2str(ii),'.csv'),  Xtu );
                % Test data
                csvwrite(strcat(datapath,'n',num2str(ns(in)),'s',num2str(s(isp)),...
                '/','Xte',num2str(isetting),'_',num2str(ii),'.csv'),  Xte );
                % Training label
                csvwrite(strcat(datapath,'n',num2str(ns(in)),'s',num2str(s(isp)),...
                 '/','Ytr',num2str(isetting),'_',num2str(ii),'.csv'),  Ytr );
                % Tuning label
                csvwrite(strcat(datapath,'n',num2str(ns(in)),'s',num2str(s(isp)),...
                 '/','Ytu',num2str(isetting),'_',num2str(ii),'.csv'),  Ytu );
                % Test label
                csvwrite(strcat(datapath,'n',num2str(ns(in)),'s',num2str(s(isp)),...
                '/','Yte',num2str(isetting),'_',num2str(ii),'.csv'),  Yte );
                % 
                csvwrite(strcat(datapath,'n',num2str(ns(in)),'s',num2str(s(isp)),...
                 '/','vdisc',num2str(isetting),'_',num2str(ii),'.csv'),  vdisc );
            end
            seedcount = seedcount + ndata
        end
    end
end






