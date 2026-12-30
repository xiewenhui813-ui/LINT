function varargout = demo_video(choice,fileName,limit)
% Run LINT on one grayscale video and evaluate the recovery.
if nargin < 1, choice = 'b'; end
if nargin < 2, fileName = 'hall_qcif.mat'; end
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
data = load(file,'WW');
ref = double(data.WW(:,:,1:40));
ref = ref/max(abs(ref(:)));
% Structured loss, case 1: remove ten complete frames as well.
Omega = rand(size(ref)) < 0.8;
Omega(:,:,randperm(40,10)) = false;
opts = struct('beta',17.5,'w',[3.5 150],'n_s',[1 3], ...
    'epsilon1',0.9,'epsilon2',0.005,'tol',1e-3,'maxiter',200);
G = ref .* Omega;
opts.beta1 = opts.beta;
opts.alpha = [1 1 1]/3;
opts.rho = 1e-3;
opts.funchoice = choice;
if nargin >= 3, opts.maxiter = limit; end
[X,iterations] = LINT(G,Omega,opts);
% Both original video drivers clip before computing the scores.
X = min(1,max(0,X));
scores = evaluate_result(ref,X,true);
scores.iterations = iterations;
fprintf('LINT video | %s | observed %.2f%% | %d iterations | RSE %.6f | PSNR %.5f dB | SSIM %.5f | FSIM %.5f\n', ...
    fileName,100*mean(Omega(:)),iterations,scores.rse,scores.psnr,scores.ssim,scores.fsim);
if nargout == 0
    figure('Name','LINT video');
    images = {ref,G,X};
    labels = {'Reference','Observed','LINT'};
    for j = 1:3
        subplot(1,3,j);
        frame = images{j};
        frame = repmat(frame(:,:,20),[1 1 3]);
        image(min(1,max(0,frame)));
        axis image off
        title(labels{j});
    end
else
    outputs = {X,scores,G,Omega};
    varargout = outputs(1:nargout);
end
end
