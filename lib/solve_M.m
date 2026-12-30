function P_S = solve_M(input_M)
% Update the singular values of one LINT auxiliary matrix by weighted shrinkage.
previous = diag(input_M.sigmas);
[~,weights] = Laplace_fun(previous,input_M.epsilon,input_M.funchoice);
P_S = diag(max(diag(input_M.Sigma)-weights/(input_M.beta/input_M.alphas),0));
end
