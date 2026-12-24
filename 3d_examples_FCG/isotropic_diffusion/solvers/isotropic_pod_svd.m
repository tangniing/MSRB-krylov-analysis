function [U,Sigma,info] = isotropic_pod_svd(S,config,level,target_rank)
% Randomized range finder with explicit out-of-range Frobenius error.
% A private stream leaves the caller's RNG and online test parameters unchanged.
if nargin<3, level=1; end
if nargin<4, target_rank=0; end
limit=min(size(S));
info=struct('requested_method',config.method,'actual_method','standard', ...
    'sketch_size',limit,'discarded_tail_norm',0,'standard_fallback',false);
if strcmp(config.method,'standard')
    [U,Sigma,~]=svd(S,'econ');
    return;
end
if target_rank==0, target_rank=config.rank; end
sketch_size=min(limit,target_rank+config.oversampling);
if sketch_size>=limit
    [U,Sigma,~]=svd(S,'econ');
    info.standard_fallback=true;
    return;
end
stream=RandStream('mt19937ar','Seed',mod(config.seed+level-1,2^32));
Omega=randn(stream,size(S,2),sketch_size);
[Q,~]=qr(S*Omega,0);

for iteration=1:config.power_iterations
    [Z,~]=qr(S'*Q,0);
    [Q,~]=qr(S*Z,0);
end
B=Q'*S;
[small_U,Sigma,~]=svd(B,'econ');
U=Q*small_U;

% Explicit residual avoids total-minus-captured cancellation near roundoff.
% Block columns to avoid allocating a second full snapshot matrix.
tail=0;
for first=1:8:size(S,2)
    columns=first:min(first+7,size(S,2));
    tail=hypot(tail,norm(S(:,columns)-Q*B(:,columns),'fro'));
end
info.actual_method='randomized';
info.sketch_size=sketch_size;
info.discarded_tail_norm=tail;
end
