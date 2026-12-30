function varargout = demo_image(choice,fileName,limit)
% Run LINT on one RGB image and evaluate the recovery.
if nargin < 1, choice = 'b'; end
if nargin < 2, fileName = 'W2.jpg'; end
root = fileparts(mfilename('fullpath'));
oldPath = path;
oldState = rng;
restorePath = onCleanup(@() path(oldPath));
restoreState = onCleanup(@() rng(oldState));
addpath(fullfile(root,'lib'));
toolbox = fullfile(root,'lib','tensor_toolbox');
if isfolder(toolbox)
    addpath(toolbox,'-end');
end
rng(42,'twister');
file = fullfile(root,'dataset',fileName);
ref = double(imread(file))/255;
if size(ref,1)==321 || size(ref,1)==481
    ref = ref(1:end-1,1:end-1,:);
end
Omega = rand(size(ref)) < 0.02;
opts = struct('beta',8.8,'w',[30 30],'n_s',[1 2], ...
    'epsilon1',0.8,'epsilon2',0.6,'tol',5e-3,'maxiter',120);
G = ref .* Omega;
opts.beta1 = opts.beta;
opts.alpha = [1 1 1]/3;
opts.rho = 1e-3;
opts.funchoice = choice;
if nargin >= 3, opts.maxiter = limit; end
[X,iterations] = LINT(G,Omega,opts);
scores = evaluate_result(ref,X,false);
scores.iterations = iterations;
fprintf('LINT image | %s | observed %.2f%% | %d iterations | RSE %.6f | PSNR %.5f dB | SSIM %.5f\n', ...
    fileName,100*mean(Omega(:)),iterations,scores.rse,scores.psnr,scores.ssim);
if nargout == 0
    figure('Name','LINT image');
    images = {ref,G,X};
    labels = {'Reference','Observed','LINT'};
    for j = 1:3
        subplot(1,3,j);
        frame = images{j};
        image(min(1,max(0,frame)));
        axis image off
        title(labels{j});
    end
else
    outputs = {X,scores,G,Omega};
    varargout = outputs(1:nargout);
end
end
