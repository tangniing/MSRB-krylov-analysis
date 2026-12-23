function schedule = pod_tolerance_schedule(sigma,R,initial,alpha,discarded_tail_norm)
% Distinct nested ranks along epsilon_t = initial*alpha^t (t starts at zero).
% POD tolerance is a relative Frobenius tail, including discarded modes.
% Repeated-rank tolerance steps need no matrix work. Jump over long plateaus
% analytically so alpha close to one cannot cause an impractically long loop.
validateattributes(initial,{'numeric'},{'scalar','real','positive','<',1,'finite'});
validateattributes(alpha,{'numeric'},{'scalar','real','positive','<',1,'finite'});
if nargin<5, discarded_tail_norm=0; end
validateattributes(discarded_tail_norm,{'numeric'},{'scalar','real','nonnegative','finite'});
sigma=sigma(:);
assert(all(isfinite(sigma) & sigma>=0) && all(diff(sigma)<=0), ...
    'Expected finite descending singular values.');
assert(R>=0 && R==fix(R) && R<=numel(sigma),'Invalid numerical rank.');
schedule=struct('ranks',zeros(1,0),'tolerances',zeros(1,0), ...
    'tightening_steps',zeros(1,0),'skipped_before',zeros(1,0));
if R==0, return; end
assert(sigma(R)>0,'Retained singular values must be positive.');

% A reverse hypot accumulation avoids total-minus-prefix cancellation and
% avoids underflow from squaring tiny, discarded singular values.
relative_tail=zeros(numel(sigma)+1,1);
scaled=sigma/sigma(1);
relative_tail(end)=discarded_tail_norm/sigma(1);
for j=numel(sigma):-1:1
    relative_tail(j)=hypot(scaled(j),relative_tail(j+1));
end
relative_tail=relative_tail/relative_tail(1);
tail=relative_tail(2:R+1);
epsilon=initial; steps=0; skipped=0;
while true
    rank=find(tail<=epsilon,1);
    if isempty(rank), rank=R; end % Below the discarded tail floor: numerical full rank.
    schedule.ranks(end+1)=rank;
    schedule.tolerances(end+1)=epsilon;
    schedule.tightening_steps(end+1)=steps;
    schedule.skipped_before(end+1)=skipped;
    if rank==R, break; end
    % The next rank changes only once epsilon becomes strictly smaller than
    % the tail at the current rank; equality still admits the current rank.
    jump=max(1,floor((log(tail(rank))-log(epsilon))/log(alpha))+1);
    next=epsilon*alpha^jump;

    % Correct logarithmic rounding at a boundary without repeating any
    % matrix products or prematurely accepting an equal-rank step.
    while next>=tail(rank)
        jump=jump+max(1,eps(jump));
        next=epsilon*alpha^jump;
    end
    while jump>1 && epsilon*alpha^(jump-max(1,eps(jump)))<tail(rank)
        jump=jump-max(1,eps(jump));
        next=epsilon*alpha^jump;
    end
    steps=steps+jump;
    skipped=jump-1;
    epsilon=next;
end
end
