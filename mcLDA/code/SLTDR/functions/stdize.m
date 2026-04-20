function [xx] = stdize(xx)
% Standardize matrix xx.
% xx   : n x p matrix


np = size(xx);
xx = xx- repmat( mean(xx,1)   ,np(1),1);
xx = xx./repmat(  std(xx,[],1),np(1),1);


end











