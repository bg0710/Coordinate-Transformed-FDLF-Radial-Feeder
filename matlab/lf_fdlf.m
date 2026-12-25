function R = lf_fdlf(Ybus, Sspec, method, phi_deg, tol, maxIter)
%LF_FDLF  Standard or coordinate-transformed fast decoupled load flow.
%   R = lf_fdlf(Ybus, Sspec, 'standard')
%   R = lf_fdlf(Ybus, Sspec, 'transformed', phi_deg)   (Ochi et al. 2013)
%   Returns struct R with fields: status ('converged' | 'diverged' |
%   'maxiter'), iter, V (complex), hist ([max|dP| max|dQ|] per iteration),
%   gamma_deg, condB1, condB2.
%   Flat start, slack = index 1, all other buses PQ.

if nargin < 4 || isempty(phi_deg), phi_deg = -90; end
if nargin < 5 || isempty(tol),     tol = 1e-10;   end
if nargin < 6 || isempty(maxIter), maxIter = 500; end

nbus = size(Ybus,1);  pq = 2:nbus;
gamma = zeros(nbus,1);

switch lower(method)
    case 'standard'
        Yc = Ybus;  Sc = Sspec;
        B  = -imag(Ybus);
        B1 = B(pq,pq);  B2 = B(pq,pq);

    case 'transformed'
        % gamma_i = phi - angle(Y_ii); rotate PQ rows of Ybus and S
        gamma(pq) = deg2rad(phi_deg) - angle(diag(Ybus(pq,pq)));
        Yc = Ybus;  Sc = Sspec;
        for i = pq
            Yc(i,:) = exp(1j*gamma(i))*Ybus(i,:);
            Sc(i)   = exp(-1j*gamma(i))*Sspec(i);  % P'=Pc+Qs, Q'=-Ps+Qc
        end
        G = real(Yc);  Bt = imag(Yc);
        Bf = zeros(nbus);
        for i = pq
            for j = 1:nbus
                if j ~= i && abs(Yc(i,j)) > 1e-12
                    Bf(i,j) = -Bt(i,j) - 0.4*G(i,j) - 0.3*G(i,j)^2/Bt(i,j);
                end
            end
            Bf(i,i) = -sum(Bf(i,[1:i-1, i+1:nbus]));
        end
        Bd = G - Bt;
        B1 = Bf(pq,pq);  B2 = Bd(pq,pq);

    otherwise
        error('method must be ''standard'' or ''transformed''');
end

R.gamma_deg = rad2deg(gamma(pq));
if all(isfinite(B1(:))) && all(isfinite(B2(:)))
    R.condB1 = cond(B1);  R.condB2 = cond(B2);
else
    R.condB1 = Inf;  R.condB2 = Inf;
end

Vm = ones(nbus,1);  Va = zeros(nbus,1);
R.hist = zeros(0,2);  R.status = 'maxiter';
for it = 1:maxIter
    V  = Vm.*exp(1j*Va);
    Sx = V.*conj(Yc*V);
    dP = real(Sc(pq)) - real(Sx(pq));
    dQ = imag(Sc(pq)) - imag(Sx(pq));
    R.hist(it,:) = [max(abs(dP)) max(abs(dQ))];
    if max(R.hist(it,:)) < tol
        R.status = 'converged';  break;
    end
    % singular B matrix -> treat as divergence
    if ~(rcond(B1) >= 1e-14) || ~(rcond(B2) >= 1e-14)   % also catches NaN
        R.status = 'diverged';  break;
    end
    dTh = B1 \ (dP./Vm(pq));
    dV  = B2 \ (dQ./Vm(pq));
    Vm_old = Vm;  Va_old = Va;
    Va(pq) = Va(pq) + dTh;
    Vm(pq) = Vm(pq) + dV;
    if any(~isfinite(Vm)) || any(~isfinite(Va)) || any(Vm <= 0) ...
            || max(R.hist(it,:)) > 1e3
        Vm = Vm_old;  Va = Va_old;
        R.status = 'diverged';  break;
    end
end
R.iter = it;
R.V = Vm.*exp(1j*Va);
end
