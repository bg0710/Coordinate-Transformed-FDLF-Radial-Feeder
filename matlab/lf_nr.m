function R = lf_nr(Ybus, Sspec, tol, maxIter)
%LF_NR  Full Newton-Raphson load flow in polar form (reference solution).
%   Flat start, slack = index 1, all other buses PQ.
%   Returns struct R: status, iter, V, hist ([max|dP| max|dQ|]).

if nargin < 3 || isempty(tol),     tol = 1e-10; end
if nargin < 4 || isempty(maxIter), maxIter = 50; end

nbus = size(Ybus,1);  pq = 2:nbus;  npq = numel(pq);
V = ones(nbus,1);
R.hist = zeros(0,2);  R.status = 'maxiter';
for it = 1:maxIter
    Ib = Ybus*V;
    Sx = V.*conj(Ib);
    mis = [real(Sspec(pq)-Sx(pq)); imag(Sspec(pq)-Sx(pq))];
    R.hist(it,:) = [max(abs(mis(1:npq))) max(abs(mis(npq+1:end)))];
    if max(abs(mis)) < tol
        R.status = 'converged';  break;
    end
    Vn = V./abs(V);
    dS_dVa = 1j*diag(V)*conj(diag(Ib) - Ybus*diag(V));
    dS_dVm = diag(V)*conj(Ybus*diag(Vn)) + conj(diag(Ib))*diag(Vn);
    J = [real(dS_dVa(pq,pq)) real(dS_dVm(pq,pq));
         imag(dS_dVa(pq,pq)) imag(dS_dVm(pq,pq))];
    dx = J \ mis;
    Va = angle(V);  Vm = abs(V);
    Va(pq) = Va(pq) + dx(1:npq);
    Vm(pq) = Vm(pq) + dx(npq+1:end);
    V = Vm.*exp(1j*Va);
    if any(~isfinite(V)), R.status = 'diverged'; break; end
end
R.iter = it;
R.V = V;
end
