%% STANDARD FAST DECOUPLED LOAD FLOW (FDLF) - 28 BUS RADIAL FEEDER
% Source data: Gupta and Brar (2010), Appendix A, page 4.
% Balanced three-phase feeder.
% Physical bus 0 is slack; physical buses 1-27 are PQ buses.
%
% BASE VALUES:
% Published base MVA = 100 MVA.
% Base voltage = 11 kV line-line.
% Base impedance:
%   Zbase = Vbase^2 / Sbase
%         = (11 kV)^2 / 100 MVA
%         = 1.21 ohm.
%
% FDLF FORMULATION:
%   B'  * delta(theta) = delta(P) ./ |V|
%   B'' * delta(|V|)   = delta(Q) ./ |V|
%
% B' and B'' are the reduced -imag(Ybus) matrices
% for this conventional FDLF implementation.
%
% This is the standard decoupled approximation, used as
% the baseline for comparison with the coordinate-transformed
% FDLF method proposed by Ochi et al. (2013).
%
% COMMON SIMULATION SETTINGS:
% Base MVA = 100 MVA.
% Base voltage = 11 kV.
% Convergence tolerance = 1e-10 p.u.
% Same feeder data and initial voltage conditions are used
% in both standard and coordinate-transformed FDLF.
%
% NOTE:
% The conventional FDLF may exhibit convergence difficulties
% for resistance-dominant distribution networks with high R/X ratios.

clear; clc;

%% 1. FEEDER DATA
% Columns: [from_bus, to_bus, R_ohm, X_ohm, P_kW, Q_kVAr]
% Loads are assigned to the receiving/to bus.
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
slack = 1;             % MATLAB index corresponding to physical bus 0
pq = 2:nbus;

%% 2. BASE VALUES AND PER-UNIT CONVERSION
Sbase = 100e6;           % VA, three-phase base (chosen for this script)
VLLbase = 11e3;        % V, line-to-line base
Zbase = VLLbase^2/Sbase;

fprintf('Base MVA = %.3f MVA (published feeder base)\n',Sbase/1e6);
fprintf('Base voltage = %.3f kV line-line\n',VLLbase/1e3);
fprintf('Zbase = %.4f ohm\n',Zbase);

%% 3. FORM YBUS
Ybus = complex(zeros(nbus,nbus));

for k = 1:size(branch,1)
    i = branch(k,1) + 1;
    j = branch(k,2) + 1;

    z_ohm = branch(k,3) + 1j*branch(k,4);
    z_pu = z_ohm/Zbase;
    y_pu = 1/z_pu;

    Ybus(i,i) = Ybus(i,i) + y_pu;
    Ybus(j,j) = Ybus(j,j) + y_pu;
    Ybus(i,j) = Ybus(i,j) - y_pu;
    Ybus(j,i) = Ybus(j,i) - y_pu;
end

fprintf('\nYbus size = %d x %d\n',size(Ybus,1),size(Ybus,2));
fprintf('Ybus symmetry error = %.3e\n',max(max(abs(Ybus-Ybus.'))));

%% 4. SPECIFIED BUS POWERS (GENERATION - LOAD), PER UNIT
Sspec = complex(zeros(nbus,1));

for k = 1:size(branch,1)
    receiving_bus = branch(k,2) + 1;
    Sload_MVA = (branch(k,5) + 1j*branch(k,6))*1e3/Sbase;
    Sspec(receiving_bus) = Sspec(receiving_bus) - Sload_MVA;
end

Pspec = real(Sspec);
Qspec = imag(Sspec);

fprintf('\nTotal P load = %.2f kW\n',sum(branch(:,5)));
fprintf('Total Q load = %.2f kVAr\n',sum(branch(:,6)));

%% 5. FORM STANDARD FDLF B' AND B'' MATRICES
% Remove the slack-bus row and column.
Bfull = -imag(Ybus);
Bprime = Bfull(pq,pq);
Bdoubleprime = Bfull(pq,pq);

fprintf('\ncond(Bprime) = %.3e\n',cond(Bprime));
fprintf('cond(Bdoubleprime) = %.3e\n',cond(Bdoubleprime));

%% 6. INITIAL CONDITIONS
Vmag = ones(nbus,1);
Vang = zeros(nbus,1);
Vmag(slack) = 1.0;
Vang(slack) = 0.0;

tol = 1e-10;
maxIter = 500;
converged = false;
diverged = false;
iter = 0;

fprintf('\nIteration\tmax|dP| (pu)\tmax|dQ| (pu)\n');

%% 7. STANDARD FDLF ITERATION
for iter = 1:maxIter

    % Calculate bus complex power using present voltage estimate.
    V = Vmag.*exp(1j*Vang);
    Scalc = V.*conj(Ybus*V);

    Pcalc = real(Scalc);
    Qcalc = imag(Scalc);

    % Power mismatches at PQ buses.
    dP = Pspec(pq) - Pcalc(pq);
    dQ = Qspec(pq) - Qcalc(pq);

    pMismatch = max(abs(dP));
    qMismatch = max(abs(dQ));

    fprintf('%d\t\t%.6e\t%.6e\n',iter,pMismatch,qMismatch);

    % Convergence check.
    if max([pMismatch,qMismatch]) < tol
        converged = true;
        break;
    end

    % Solve decoupled correction equations.
    dTheta = Bprime \ (dP./Vmag(pq));
    dV = Bdoubleprime \ (dQ./Vmag(pq));

    % Save previous voltage state before applying corrections.
    Vmag_old = Vmag;
    Vang_old = Vang;

    % Update voltage angles and magnitudes at PQ buses.
    Vang(pq) = Vang(pq) + dTheta;
    Vmag(pq) = Vmag(pq) + dV;

    % Detect invalid voltage update; restore last valid state.
    if any(~isfinite(Vmag)) || any(~isfinite(Vang)) || any(Vmag <= 0)
        Vmag = Vmag_old;
        Vang = Vang_old;
        diverged = true;
        fprintf('\nFDLF DIVERGED: invalid voltage update at iteration %d.\n',iter);
        break;
    end
end

if ~converged && ~diverged && iter == maxIter
    fprintf('\nFDLF did not converge within %d iterations.\n',maxIter);
end

%% 8. DISPLAY FINAL STATUS
fprintf('\n========== STANDARD FDLF RESULTS ==========\n');

if converged
    fprintf('Status: CONVERGED\n');
else
    fprintf('Status: NOT CONVERGED\n');
end
fprintf('Iterations executed = %d\n',iter);

% Recalculate mismatches using the last valid voltage state.
V = Vmag.*exp(1j*Vang);
Scalc = V.*conj(Ybus*V);
dPfinal = Pspec(pq) - real(Scalc(pq));
dQfinal = Qspec(pq) - imag(Scalc(pq));

fprintf('Final max active mismatch = %.8e pu\n',max(abs(dPfinal)));
fprintf('Final max reactive mismatch = %.8e pu\n',max(abs(dQfinal)));

if converged
    fprintf('Minimum voltage = %.6f pu at physical bus %d\n', ...
        min(Vmag(pq)),find(Vmag(pq)==min(Vmag(pq)),1));
    fprintf('\nBus\tVoltage (pu)\tAngle (degree)\n');
    for b = 2:nbus
        fprintf('%d\t%.6f\t\t%.4f\n',b-1,Vmag(b),rad2deg(Vang(b)));
    end

    %% 9. BRANCH LOSSES (ONLY IF FDLF CONVERGED)
    Ploss_kW = 0;
    Qloss_kVAr = 0;

    for k = 1:size(branch,1)
        i = branch(k,1)+1;
        j = branch(k,2)+1;

        z_pu = (branch(k,3)+1j*branch(k,4))/Zbase;
        Iij_pu = (V(i)-V(j))/z_pu;

        Sloss_pu = abs(Iij_pu)^2*z_pu;
        Ploss_kW = Ploss_kW + real(Sloss_pu)*Sbase/1e3;
        Qloss_kVAr = Qloss_kVAr + imag(Sloss_pu)*Sbase/1e3;
    end

    fprintf('\nTotal active power loss = %.4f kW\n',Ploss_kW);
    fprintf('Total reactive power loss = %.4f kVAr\n',Qloss_kVAr);
else
    fprintf('\nVoltage profile and branch losses are not reported as converged results.\n');
    fprintf('Loss calculation skipped because FDLF did not converge.\n');
end
