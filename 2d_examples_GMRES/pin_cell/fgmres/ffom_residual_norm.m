function value = ffom_residual_norm(H,beta)
% Algorithm 1 only defines the FFOM residual for a nonsingular leading block.
m = size(H,2);
G = H(1:m,:);
if ~(rcond(G)>eps(class(G)))
    value = NaN;
    return
end
rhs = zeros(m,1);
rhs(1) = beta;
y = G\rhs;
value = abs(H(m+1,m)*y(m));
end
