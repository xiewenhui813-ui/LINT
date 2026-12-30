function [Core, U] = tensorSVD2(D,rank)
% Initialize the Tucker core and factors using cyclic unfoldings.
dim        = length(size(D));
sizeD      = size(D);
U          = cell(dim,1);
Core       = D;
if nargin<2
    rank = sizeD;
end
for i = 1:dim
    UnfoD = reshape(shiftdim(double(D),i-1),sizeD(i),[]);
    if size(UnfoD,1)<size(UnfoD,2)
        DxD   = UnfoD*UnfoD';
            [U{i} , ~, ~]    = svd(DxD);
            U{i}             = U{i}(:,1:rank(i));
        U{i}          = U{i};
        Core          = my_ttm(Core,{U{1:i-1},U{i}',U{i+1:dim}},i,sizeD,rank,dim);
        sizeD(i)      = rank(i);
    else
        [U{i} , ~, ~] = svd(UnfoD,'econ');
        U{i}          = U{i}(:,1:rank(i));
        Core          = my_ttm(Core,{U{1:i-1},U{i}',U{i+1:dim}},i,sizeD,rank,dim);
        sizeD(i)      = rank(i);
    end
end
end
