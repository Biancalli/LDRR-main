%% Data split and cross validation index generation

% cec    37x903    -> 903  K=3 Antibiotic_1
% fec    37x607    -> 607  K=3 Antibiotic_2
% diab   144x12093 -> 2000 K=3
% crohn  128x3251  -> 2000 K=3 IBD

% gbm    234x23293 -> 2000 K=3
% habitat183x2734  -> 2000 K=3
% ilb    817x16615 -> 2000 K=5
% tox171 171x5748  -> 2000 K=4
% race   295x922   -> 922  K=3

clear;clc;
datapath = '/Users/heecheolchung/Dropbox/MATLAB/TraceRatio20/RealData'
%data_names = {'gbm','ilb','tox171','crohn','cec','fec','diab','race','habitat'};
data_names = {'cec','fec','diab','race','habitat','gbm','crohn','ilb','tox171'};

Kfolds = zeros(1,size(data_names,2) );

% Sanity check
nrep = 50; ntune = 10;
rng(1234,'twister')
for dd = 1:size(data_names,2)
    filename = strcat('data_Cui_',data_names{dd},'.mat')
    load(filename);
    Kfolds(dd) = 3;
    r=nC-1
    [n p] = size(x);
end    



nrep = 50; 
ntune = 10; % Number of 2:1 split for tuning
rng(1234,'twister')
for dd = 1:size(data_names,2)
    filename = strcat('data_Cui_',data_names{dd},'.mat')
    load(filename);
    Kfolds(dd) = 3;
    r=nC-1;
    [n p] = size(x);
    
    for irep = 1:nrep
        ind1 = [];
            for iii = 1:nC
                ind1 = [ ind1 ; crossvalind( 'Kfold', sum( y==iii ), L) ];
            end
    
        Xtr = x(ind1~=1,:); % Training
        Ytr = y(ind1~=1  ); % Training
        Xte = x(ind1==1,:); % Test
        Yte = y(ind1==1  ); % Test
          
            ind2 = [];  % 3-fold CV index for training set
            
        for itune = 1:ntune
            ind2tmp = [];  
            for iiii = 1:nC
                ind2tmp = [ ind2tmp ; crossvalind( 'Kfold', sum( Ytr==iiii ), 3) ];
            end
            
            ind2tmp(ind2tmp~=1) = 2;
            ind2 = [ind2, ind2tmp];
        end
    
        csvwrite(strcat(datapath,data_names{dd},'/',...
                 'Xtr','_',num2str(irep),'.csv'),  Xtr );
        csvwrite(strcat(datapath,data_names{dd},'/',...
                 'Ytr','_',num2str(irep),'.csv'),  Ytr );
        csvwrite(strcat(datapath,data_names{dd},'/',...
                 'Xte','_',num2str(irep),'.csv'),  Xte );
        csvwrite(strcat(datapath,data_names{dd},'/',...
                 'Yte','_',num2str(irep),'.csv'),  Yte );
        csvwrite(strcat(datapath,data_names{dd},'/',...
                 'tuInd','_',num2str(irep),'.csv'),  ind2 );
    end
end


csvwrite( strcat(datapath,'Kfolds.csv'), Kfolds );


commaHeader = [data_names;repmat({','},1,numel(data_names))]; %insert commaas
commaHeader = commaHeader(:)';
textHeader = cell2mat(commaHeader); %cHeader in text with commas
%write header to file
fid = fopen(strcat(datapath,'dataNames.csv'),'w'); 
fprintf(fid,'%s\n',textHeader)
fclose(fid)
    






