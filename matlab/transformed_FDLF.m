%% COORDINATE-TRANSFORMED FDLF - 28 BUS RADIAL FEEDER
% Method: Ochi et al. (2013),
% "The Development and The Application of Fast Decoupled Load Flow
% Method for Distribution Systems with High R/X Ratio Lines"
%
% Feeder data: Gupta & Brar (2010), Appendix A, page 4.
% Physical bus 0 = slack; physical buses 1-27 = PQ.
%
% Base: 100 MVA, 11 kV line-line.
% Base values follow the published Gupta & Brar (2010) feeder data.
%
% Base impedance:
%   Zbase = Vbase^2 / Sbase = (11 kV)^2 / 100 MVA = 1.21 ohm.
%
% Ochi coordinate-transformation equations:
%
%   gamma_i = phi_i - angle(Y_ii)
%
%   [P'i; Q'i] =
%   [ cos(gamma)   sin(gamma);
%    -sin(gamma)   cos(gamma)] [Pi; Qi]
%
%   [G'ij; B'ij] =
%   [ cos(gamma)  -sin(gamma);
%     sin(gamma)   cos(gamma)] [Gij; Bij]
%
% Modified FDLF matrices:
%
%   Bfdlf_ij = -Brot_ij - 0.4*Grot_ij ...
%                         - 0.3*(Grot_ij)^2/Brot_ij
%
%   Bfdlf_ii = -sum(j ~= i) Bfdlf_ij
%
%   Bdoubleprime_ij = Grot_ij - Brot_ij
%   including diagonal elements.
%
% NOTE:
% The source paper reuses B' to represent both rotated
% susceptance and the modified FDLF matrix.
% In this MATLAB implementation, Brot and Bfdlf are
% used as separate variable names for clarity.
%
% Transformation angle: phi = -90 degrees.
% Convergence tolerance: 1e-10 p.u.
%
% The same feeder data, base values, initial conditions and
% convergence tolerance are used for comparison with standard FDLF.

clear; clc;

%% 1. FEEDER DATA: [from, to, R(ohm), X(ohm), P(kW), Q(kVAr)]
branch = [
 0  1  1.197  0.820  35.28  36.00;
 1  2  1.796  1.231  14.00  14.28;
 2  3  1.306  0.896  35.28  36.00;
 3  4  1.851  1.268  14.00  14.28;
 4  5  1.524  1.044  35.28  36.00;
 5  6  1.905  1.305  35.28  36.00;
 6  7  1.197  0.820  35.28  36.00;
 7  8  0.653  0.447  14.00  14.28;
 8  9  1.143  0.783  14.00  14.28;
 3 10  2.823  1.172  56.00  57.13;
10 11  1.184  0.491  35.28  36.00;
11 12  1.002  0.416  35.28  36.00;
12 13  0.455  0.189  14.00  14.28;
13 14  0.546  0.227  35.28  36.00;
 4 15  2.550  1.058  35.28  36.00;
 5 16  1.366  0.567   8.96   9.14;
16 17  0.819  0.340   8.96   9.14;
17 18  1.548  0.642  35.28  36.00;
18 19  1.366  0.567  35.28  36.00;
19 20  3.552  1.474  14.00  14.28;
 6 21  1.548  0.642  35.28  36.00;
21 22  1.092  0.453   8.96   9.14;
22 23  0.910  0.378  56.00  57.13;
23 24  0.455  0.189   8.96   9.14;
24 25  0.364  0.151  35.28  36.00;
 7 26  0.546  0.226  35.28  36.00;
26 27  0.273  0.113  35.28  36.00
];

nbus = 28;
slack = 1;                         % physical bus 0
pq = 2:nbus;

%% 2. PER-UNIT BASES
Sbase = 100e6;                       % VA, 3-phase
VLLbase = 11e3;                    % V, line-line
Zbase = VLLbase^2/Sbase;

fprintf('Base MVA = %.3f MVA (published feeder base)\n',Sbase/1e6);
fprintf('Base voltage = %.3f kV line-line\n',VLLbase/1e3);
fprintf('Zbase = %.4f ohm\n',Zbase);

%% 3. FORM ORIGINAL YBUS
Ybus = complex(zeros(nbus,nbus));

for k = 1:size(branch,1)
    i = branch(k,1)+1;
    j = branch(k,2)+1;
    zpu = (branch(k,3)+1j*branch(k,4))/Zbase;
    ypu = 1/zpu;

    Ybus(i,i) = Ybus(i,i)+ypu;
    Ybus(j,j) = Ybus(j,j)+ypu;
    Ybus(i,j) = Ybus(i,j)-ypu;
    Ybus(j,i) = Ybus(j,i)-ypu;
end

fprintf('\nYbus size = %d x %d\n',size(Ybus,1),size(Ybus,2));

%% 4. SPECIFIED INJECTIONS (GENERATION - LOAD), PER UNIT
Sspec = complex(zeros(nbus,1));
for k = 1:size(branch,1)
    b = branch(k,2)+1;             % receiving bus
    Sloadpu = (branch(k,5)+1j*branch(k,6))*1e3/Sbase;
    Sspec(b) = Sspec(b)-Sloadpu;
end
Pspec = real(Sspec);
Qspec = imag(Sspec);

%% 5. CHOOSE TRANSFORMATION ANGLE AND ROTATE PQ ROWS
phi_deg = -90;                     % initial test value from Ochi paper demo
phi = deg2rad(phi_deg);

gamma = zeros(nbus,1);
for i = pq
    delta_ii = angle(Ybus(i,i));
    gamma(i) = phi-delta_ii;
end
gamma(slack) = 0;                  % slack row is not transformed

Yrot = Ybus;
for i = pq
    Yrot(i,:) = exp(1j*gamma(i))*Ybus(i,:);
end

% Rotate specified complex power injections at PQ buses.
Pspec_rot = Pspec;
Qspec_rot = Qspec;
for i = pq
    c = cos(gamma(i));
    s = sin(gamma(i));
    Pspec_rot(i) = c*Pspec(i)+s*Qspec(i);
    Qspec_rot(i) = -s*Pspec(i)+c*Qspec(i);
end

%% 6. FORM MODIFIED B' AND B'' MATRICES
Grot = real(Yrot);
Brot = imag(Yrot);

Bfdlf = zeros(nbus,nbus);
Bdoubleprime = zeros(nbus,nbus);

% Off-diagonal B' elements from Ochi equation (13).
for i = pq
    for j = 1:nbus
        if j ~= i && abs(Yrot(i,j)) > 1e-12
            Bij = Brot(i,j);
            Gij = Grot(i,j);

            if abs(Bij) < 1e-12
                error('Rotated susceptance is nearly zero at (%d,%d); cannot use Eq. 13.',i-1,j-1);
            end

            Bfdlf(i,j) = -Bij - 0.4*Gij - 0.3*(Gij^2)/Bij;
        end
    end
end

% Diagonal B' is negative sum of off-diagonal terms in each PQ row.
for i = pq
    Bfdlf(i,i) = -sum(Bfdlf(i,[1:i-1,i+1:nbus]));
end

% B'' elements from Ochi equation (14).
for i = pq
    for j = 1:nbus
        if i == j
            Bdoubleprime(i,j) = Grot(i,j)-Brot(i,j);
        else
            Bdoubleprime(i,j) = Grot(i,j)-Brot(i,j);
        end
    end
end

% Reduced matrices for PQ buses only.
B1 = Bfdlf(pq,pq);
B2 = Bdoubleprime(pq,pq);

fprintf('\nTransformation angle phi = %.2f degrees\n',phi_deg);
fprintf('gamma range = %.4f to %.4f degrees\n', ...
    min(rad2deg(gamma(pq))),max(rad2deg(gamma(pq))));
fprintf('cond(Bprime transformed) = %.3e\n',cond(B1));
fprintf('cond(Bdoubleprime transformed) = %.3e\n',cond(B2));

%% 7. INITIAL CONDITIONS
Vmag = ones(nbus,1);
Vang = zeros(nbus,1);
Vmag(slack) = 1.0;
Vang(slack) = 0.0;

tol = 1e-10;
maxIter = 500;
converged = false;
diverged = false;
iter = 0;

fprintf('\nIteration\tmax|dP''| (pu)\tmax|dQ''| (pu)\n');

%% 8. TRANSFORMED FDLF ITERATION
for iter = 1:maxIter

    V = Vmag.*exp(1j*Vang);

    % Calculate transformed network powers using row-rotated Y matrix.
    Scalc_rot = V.*conj(Yrot*V);
    Pcalc_rot = real(Scalc_rot);
    Qcalc_rot = imag(Scalc_rot);

    dP = Pspec_rot(pq)-Pcalc_rot(pq);
    dQ = Qspec_rot(pq)-Qcalc_rot(pq);

    pMis = max(abs(dP));
    qMis = max(abs(dQ));

    fprintf('%d\t\t%.6e\t%.6e\n',iter,pMis,qMis);

    if max([pMis,qMis]) < tol
        converged = true;
        break;
    end

    % Modified decoupled corrections.
    dTheta = B1 \ (dP./Vmag(pq));
    dV = B2 \ (dQ./Vmag(pq));

    Vmag_old = Vmag;
    Vang_old = Vang;

    Vang(pq) = Vang(pq)+dTheta;
    Vmag(pq) = Vmag(pq)+dV;

    if any(~isfinite(Vmag)) || any(~isfinite(Vang)) || any(Vmag<=0)
        Vmag = Vmag_old;
        Vang = Vang_old;
        diverged = true;
        fprintf('\nTRANSFORMED FDLF DIVERGED at iteration %d.\n',iter);
        break;
    end
end

if ~converged && ~diverged && iter==maxIter
    fprintf('\nTransformed FDLF did not converge within %d iterations.\n',maxIter);
end

%% 9. FINAL RESULTS
fprintf('\n========== COORDINATE-TRANSFORMED FDLF RESULTS ==========\n');
if converged
    fprintf('Status: CONVERGED\n');
else
    fprintf('Status: NOT CONVERGED\n');
end
fprintf('Iterations executed = %d\n',iter);

V = Vmag.*exp(1j*Vang);
Scalc_rot = V.*conj(Yrot*V);
dPfinal = Pspec_rot(pq)-real(Scalc_rot(pq));
dQfinal = Qspec_rot(pq)-imag(Scalc_rot(pq));

fprintf('Final max active transformed mismatch = %.8e pu\n',max(abs(dPfinal)));
fprintf('Final max reactive transformed mismatch = %.8e pu\n',max(abs(dQfinal)));

if converged
    fprintf('Minimum voltage = %.6f pu at physical bus %d\n', ...
        min(Vmag(pq)),find(Vmag(pq)==min(Vmag(pq)),1));

    fprintf('\nBus\tVoltage (pu)\tAngle (degree)\n');
    for b = 2:nbus
        fprintf('%d\t%.6f\t\t%.4f\n',b-1,Vmag(b),rad2deg(Vang(b)));
    end

    % Physical branch losses must be calculated using original Y/branch data,
    % not the row-rotated equivalent matrix.
    Ploss_kW = 0;
    Qloss_kVAr = 0;
    for k = 1:size(branch,1)
        i = branch(k,1)+1;
        j = branch(k,2)+1;
        zpu = (branch(k,3)+1j*branch(k,4))/Zbase;
        Iij_pu = (V(i)-V(j))/zpu;
        Sloss_pu = abs(Iij_pu)^2*zpu;
        Ploss_kW = Ploss_kW+real(Sloss_pu)*Sbase/1e3;
        Qloss_kVAr = Qloss_kVAr+imag(Sloss_pu)*Sbase/1e3;
    end
    fprintf('\nPhysical active power loss = %.4f kW\n',Ploss_kW);
    fprintf('Physical reactive power loss = %.4f kVAr\n',Qloss_kVAr);
else
    fprintf('\nVoltage profile and physical losses are not reported as converged results.\n');
end
