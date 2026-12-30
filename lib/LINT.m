function [X,iter,UU,S] = LINT(Y,Omega,opts)
% Complete a third-order tensor by Laplace-regularized Tucker factorization (LUTF2).
assert(islogical(Omega) && isequal(size(Y),size(Omega)) && any(Omega(:)));
Y(~Omega)=0;
if ~isfield(opts,'funchoice'), opts.funchoice='b'; end
% Initialize full Tucker factors from the masked input alone.
[S,UU] = tensorSVD2(Y);
N=size(Y);
beta=opts.beta;beta1=opts.beta1;n_s=opts.n_s;rho=opts.rho;
alpha=opts.alpha;w=opts.w;epsilon1=opts.epsilon1;epsilon2=opts.epsilon2;
tol=opts.tol;maxiter=opts.maxiter;funchoice=opts.funchoice;
MM=cell(1,3);WW=cell(1,2); T=zeros(N);

WW{1}=Y;WW{2}=Y;JJ{1}=zeros(N);JJ{2}=zeros(N);
for i=1:3
    MM{i}=Y;
    QQ{i}=zeros(N);
end
b_hat=3*beta+3*beta1;
X=zeros(N);X(Omega)=Y(Omega);X(~Omega)=mean(Y(Omega));
for iter=1:maxiter
    O=(beta1*MM{1}-QQ{1}+beta1*MM{2}-QQ{2}...
      +beta1*MM{3}-QQ{3}+beta*WW{1}-JJ{1}...
      +beta*WW{2}-JJ{2}+beta*X-T)/b_hat;
    % Update orthogonal factors by three Procrustes solves.
    tempO{1}=unfold_mode_n_Nthorder(O,1,N);
    tempO{2}=unfold_mode_n_Nthorder(O,2,N);
    tempO{3}=unfold_mode_n_Nthorder(O,3,N);

    for mode = 1:3
        j = mod(mode,3)+1;
        k = mod(mode+1,3)+1;
        % Use Tensor Toolbox locally or the supplied dense implementation.
        if exist('tensor','file') == 2
            partial = double(ttm(tensor(ttm(tensor(S),UU{j},j)),UU{k},k));
        else
            partial = my_ttm(S,UU,[j k],N,N,3);
        end
        partialM = unfold_mode_n_Nthorder(partial,mode,N);
        [B,~,C] = svd(tempO{mode}*partialM','econ');
        UU{mode} = B*C';
    end

    % Project onto the new factors and update the core for both RGB and video.
    S_pre=S;    b=1/b_hat;sizeS=size(S);
    temp_S_pre=sum(sum(sum(Laplace_fun((abs(S_pre))...
        ,epsilon1,funchoice))));
    tempQ=O;
    dim =length(size(O));
    for i=1:dim
        tempQ = my_ttm(tempQ,{UU{1:i-1},UU{i}',UU{i+1:dim}},i,N,N,dim);
    end

    S=reweighted_l1_prox(S_pre,tempQ, b, epsilon1,funchoice);

    temp_S_last=sum(sum(sum(Laplace_fun((abs(S))...
        ,epsilon1,funchoice))));
    tempX=S;
    temp_pre=tempX;
    for i=1:dim
        tempX = my_ttm(tempX,{UU{1:i-1},UU{i},UU{i+1:dim}},i,sizeS,sizeS,dim);
    end

    temp_x_pre=rho/2*norm(X(:))^2;
    % Project onto the affine set of observed entries.
    X=(1/(beta+rho))*(beta*tempX+T);
    X(Omega)=Y(Omega);

    temp_x_last=rho/2*norm(X(:))^2;
    % Shrink mode-wise singular values using the preceding spectrum.
    MM_pre=MM;
    temp_M_last=0;temp_M_pre=0;
    for j=1:3
        M_tilde{j}=tempX+QQ{j}/beta1;
        M_tildeM=unfold_mode_n_Nthorder(M_tilde{j},j,N);
        [U,Sigma,V]=svd(M_tildeM,'econ');
        MM_pre_M=unfold_mode_n_Nthorder(MM_pre{j},j,N);
        [~,sigmas,~]=svd(MM_pre_M,'econ');
        temp1_M=sum(Laplace_fun(diag(sigmas),epsilon2,funchoice));
        temp_M_pre=temp_M_pre+alpha(j)*temp1_M;
        input_M.Sigma=Sigma;
        input_M.alphas=alpha(j);input_M.beta=beta1;input_M.sigmas=sigmas;
        input_M.epsilon=epsilon2;input_M.funchoice=funchoice;

        TTMP=solve_M(input_M);
        temp2_M=sum(Laplace_fun(diag(TTMP),epsilon2,funchoice));
        temp_M_last=temp_M_last+alpha(j)*temp2_M;
        MM_m{j}=U*TTMP*V';
        MM{j}=refold_mode_n_Nthorder(MM_m{j},j,N);

    end

    % Smooth the two modes selected by the data model.
    for jj=1:length(n_s)
        n=n_s(jj);
        H=-diff(eye(size(Y,n)));
        HH=H'*H;
        W_unfold_pre=unfold_mode_n_Nthorder(WW{jj},n,N);
        temp_w_pre(jj)=0.5*w(jj)*norm(H*W_unfold_pre,'fro')^2+...
            0.5*rho*norm(WW{jj}(:))^2;
        W_unfold=(w(jj)*HH+(beta+rho)*eye(size(HH)))...
                \(unfold_mode_n_Nthorder(beta*tempX+JJ{jj},n,N));
        WW{jj}=refold_mode_n_Nthorder(W_unfold,n,N);
        temp_w_last(jj)=0.5*w(jj)*norm(H*W_unfold,'fro')^2+...
            0.5*rho*norm(WW{jj}(:))^2;
    end

    % Update the observation and smoothness multipliers.
    T=T+beta*(tempX-X);

    for jj=1:2
        JJ{jj}=JJ{jj}+beta*(tempX-WW{jj});
    end
    Obj_rel_err1=abs(temp_w_pre(1)-temp_w_last(1))/abs(temp_w_last(1));
    Obj_rel_err2=abs(temp_w_pre(2)-temp_w_last(2))/abs(temp_w_last(2));
    Obj_rel_err3=abs(temp_x_pre-temp_x_last)/abs(temp_x_last);
    Obj_rel_err4=abs(temp_M_pre-temp_M_last)/abs(temp_M_last);
    Obj_rel_err5=abs(temp_S_pre-temp_S_last)/abs(temp_S_last);
    % Stop once all five regularization costs stabilize.
    if iter >= 30 && all([Obj_rel_err1 Obj_rel_err2 Obj_rel_err3 ...
            Obj_rel_err4 Obj_rel_err5] < tol)
        break
    end
end
end

function Xunfold = unfold_mode_n_Nthorder(X, mode, N)
% Convert between a tensor and its mode-n matrix using the original ordering.
if nargin < 3
    N = size(X);
end
orderX = size(N,2);
if mode == 1
    dim2 = prod(N(2:orderX));
    Xunfold = reshape(X,N(1), dim2);
else
    perm = [mode, 1:(mode-1), (mode+1):orderX];
    dim2 = prod(N([1:(mode-1), (mode+1):orderX]));
    Xunfold = reshape(permute(X, perm), N(mode), dim2);
end
end

function X = refold_mode_n_Nthorder(Xunfold, mode, N)
% Convert between a tensor and its mode-n matrix using the original ordering.
orderX = size(N,2);
if mode == 1
    X=reshape(Xunfold, N);
else
    if mode == orderX
        X=reshape(Xunfold', N);
    else
        perm = [2:mode, 1, (mode+1):orderX];
        resh = [N(mode), N(1:(mode-1)), N((mode+1):orderX)];
        X=permute(reshape(Xunfold, resh), perm);
    end
end
end
