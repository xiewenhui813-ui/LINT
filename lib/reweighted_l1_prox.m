function s = reweighted_l1_prox(x,tempQ, b, epsilon,funchoice)
% Apply the original weighted candidate and compare its cost with zero.
    [~,w] = Laplace_fun(x,epsilon,funchoice);
        w_new = soft_thresholding(tempQ,w, b);
       travel_0=0.5*(tempQ.^2);
       Omega_1 = b*Laplace_fun(w_new,epsilon,funchoice)...
           +0.5*(w_new-tempQ).^2<=travel_0;
       w_new(~Omega_1)=0;
    % Retain the original early-exit return value.
    if norm(w_new(:)-w(:)) < 1e-3
        s = w;
    else
        s = w_new;
    end
end

function y = soft_thresholding(x,w,lambda)
% Evaluate the signed stationary candidate before the cost test.
y = sign(x).*(abs(x)-lambda.*w);
end
