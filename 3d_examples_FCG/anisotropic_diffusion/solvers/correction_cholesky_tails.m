function [tail_energy,error_energy] = correction_cholesky_tails(A,U,d,e,G)
% Rows 1:R+1 correspond to ranks 0:R; denominator is pre-fine e'*A*e.
% For d in span(U): c=U'*d, G=U'*A*U=L*L', z=L'*c.
% The energy left at rank ell is sum(z(ell+1:R).^2).
error_energy = real(e'*(A*e));
if ~isfinite(error_energy) || error_energy < 0
    error('santo:InvalidEnergy','Expected a finite nonnegative e''*A*e.');
end
c = U'*d;
remainder = d-U*c;
if isempty(U)
    tail_energy = real(d'*(A*d));
    return;
end
if nargin < 5, G = U'*(A*U); end
L = chol((G+G')/2,'lower');
z = L'*c;

% Floating-point projection or a supplied partial basis can leave a remainder.
% Use its A-orthogonal decomposition so the same tail scan remains valid
% even at targets below that component; never silently set its energy to 0.
z_remainder = L\(U'*(A*remainder));
z = z+z_remainder;
remainder = remainder-U*(L'\z_remainder);
remainder_energy = max(real(remainder'*(A*remainder)),0);
tail_energy = [flipud(cumsum(flipud(abs(z).^2)));0]+remainder_energy;
end
