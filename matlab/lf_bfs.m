function R = lf_bfs(branch, Sspec, base, tol, maxIter)
%LF_BFS  Backward/forward sweep load flow for a radial feeder.
%   Branch rows must be ordered so that each from-bus appears before it is
%   used as a to-bus (true for feeder28). Convergence: max|V(k)-V(k-1)| < tol.
%   Returns struct R: status, iter, V, hist (max voltage change per sweep).

if nargin < 4 || isempty(tol),     tol = 1e-10; end
if nargin < 5 || isempty(maxIter), maxIter = 200; end

nbus = numel(Sspec);  nbr = size(branch,1);
f = branch(:,1)+1;  t = branch(:,2)+1;
z = (branch(:,3)+1j*branch(:,4))/base.Z;
V = ones(nbus,1);
R.hist = [];  R.status = 'maxiter';
for it = 1:maxIter
    % backward sweep: load currents accumulated towards the source
    J = conj(-Sspec./V);  J(1) = 0;
    for k = nbr:-1:1
        if f(k) ~= 1, J(f(k)) = J(f(k)) + J(t(k)); end
    end
    % forward sweep: voltage drops from the source outwards
    Vnew = V;
    for k = 1:nbr
        Vnew(t(k)) = Vnew(f(k)) - z(k)*J(t(k));
    end
    R.hist(it,1) = max(abs(Vnew - V));
    V = Vnew;
    if ~all(isfinite(V)) || any(abs(V) < 1e-3)
        R.status = 'diverged';  break;
    end
    if R.hist(it) < tol
        R.status = 'converged';  break;
    end
end
R.iter = it;
R.V = V;
end
