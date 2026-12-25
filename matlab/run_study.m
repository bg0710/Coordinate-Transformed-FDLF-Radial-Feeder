%% RUN_STUDY.m  Coordinate-transformed FDLF on the 28-bus, 11 kV feeder
% Runs every stage of the project and saves white-background figures to
% ./figures. Needs: feeder28.m, lf_fdlf.m, lf_nr.m, lf_bfs.m,
% feeder_losses.m in the same folder.
%
%  Stage 1  Standard FDLF on the feeder (diverges)
%  Stage 2  Coordinate-transformed FDLF, phi = -90 deg (converges)
%  Stage 3  Validation against Newton-Raphson and backward/forward sweep
%  Stage 4  Sensitivity: R/X ratio, rotation angle phi, loading

clear; clc; close all;
set(groot,'defaultFigureColor','w','defaultAxesFontSize',11, ...
    'defaultLineLineWidth',1.6);
% save figures next to this script, whatever the current folder is
here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
cd(here);
outdir = fullfile(here, 'figures');
if ~isfolder(outdir)
    [ok, msg] = mkdir(outdir);
    if ~ok, error('Cannot create %s: %s', outdir, msg); end
end
fprintf('Saving figures to %s\n', outdir);
savefig_ = @(h,name) exportgraphics(h, fullfile(outdir,[name '.png']), ...
    'Resolution',200,'BackgroundColor','white');
cB = [0 0.447 0.741];  cO = [0.85 0.325 0.098];  cG = [0.466 0.674 0.188];
cP = [0.494 0.184 0.556];

[Y, S, branch, base] = feeder28();
nbus = size(Y,1);  buses = 0:nbus-1;
RX = branch(:,3)./branch(:,4);
fprintf('Feeder: %d buses, P = %.2f kW, Q = %.2f kVAr\n', nbus, ...
    sum(branch(:,5)), sum(branch(:,6)));
fprintf('R/X: mean %.3f, min %.3f, max %.3f\n', mean(RX), min(RX), max(RX));

%% Fig 1 - R/X of every branch
h = figure('Position',[100 100 900 340]);
bar(1:numel(RX), RX, 0.7, 'FaceColor', cB); hold on;
yline(1,'--k');
lbl = arrayfun(@(k) sprintf('%d-%d',branch(k,1),branch(k,2)), 1:numel(RX), ...
    'UniformOutput', false);
set(gca,'XTick',1:numel(RX),'XTickLabel',lbl,'XTickLabelRotation',60);
ylabel('R/X'); xlabel('Branch (from-to)'); grid on; box on;
title(sprintf('Branch R/X ratio (mean %.2f; dashed line = 1, all branches above it)', mean(RX)));
savefig_(h,'01_branch_rx');

%% Stage 1 - standard FDLF
Rs = lf_fdlf(Y, S, 'standard');
fprintf('\nSTANDARD FDLF: %s after %d iterations, cond(B'') = %.3e\n', ...
    Rs.status, Rs.iter, Rs.condB1);
disp(Rs.hist);

%% Stage 2 - coordinate-transformed FDLF
Rt = lf_fdlf(Y, S, 'transformed', -90);
Lt = feeder_losses(Rt.V, branch, base);
[Vmin, ib] = min(abs(Rt.V));
fprintf(['TRANSFORMED FDLF: %s in %d iterations, gamma %.4f to %.4f deg,\n' ...
    '  cond(B''fdlf) = %.3e, cond(B'''') = %.3e\n' ...
    '  Vmin = %.6f pu at bus %d, loss = %.4f kW + j%.4f kVAr\n'], ...
    Rt.status, Rt.iter, min(Rt.gamma_deg), max(Rt.gamma_deg), ...
    Rt.condB1, Rt.condB2, Vmin, ib-1, real(Lt), imag(Lt));

% Fig 2 - head-to-head mismatch
h = figure('Position',[100 100 760 420]);
semilogy(1:Rs.iter, Rs.hist(:,1), '-o', 'Color', cO, 'MarkerFaceColor', cO); hold on;
semilogy(1:Rs.iter, Rs.hist(:,2), '--s', 'Color', cO);
semilogy(1:Rt.iter, Rt.hist(:,1), '-o', 'Color', cB, 'MarkerFaceColor', cB);
semilogy(1:Rt.iter, Rt.hist(:,2), '--s', 'Color', cB);
yline(1e-10, ':k', 'tolerance 10^{-10}', 'LabelHorizontalAlignment','center');
grid on; box on; xlabel('Iteration'); ylabel('Maximum mismatch (p.u.)');
xlim([0.5 max(Rs.iter,Rt.iter)+0.5]);
legend('Standard FDLF  max|\DeltaP|','Standard FDLF  max|\DeltaQ|', ...
    'Transformed FDLF  max|\DeltaP''|','Transformed FDLF  max|\DeltaQ''|', ...
    'Location','southwest');
title(sprintf('Standard FDLF diverges; transformed FDLF converges in %d iterations', Rt.iter));
savefig_(h,'02_mismatch_standard_vs_transformed');

%% Stage 3 - validation with Newton-Raphson and backward/forward sweep
Rn = lf_nr(Y, S);          Ln = feeder_losses(Rn.V, branch, base);
Rb = lf_bfs(branch, S, base);  Lb = feeder_losses(Rb.V, branch, base);
fprintf('\nVALIDATION\n%-18s %6s %10s %10s %10s %12s\n','Method','iter', ...
    'Vmin','P loss','Q loss','max|dV| vs NR');
T = {'Transformed FDLF',Rt; 'Newton-Raphson',Rn; 'Backward/fwd sweep',Rb};
for k = 1:3
    Rk = T{k,2};  Lk = feeder_losses(Rk.V, branch, base);
    fprintf('%-18s %6d %10.6f %10.4f %10.4f %12.2e\n', T{k,1}, Rk.iter, ...
        min(abs(Rk.V)), real(Lk), imag(Lk), max(abs(Rk.V - Rn.V)));
end

% Fig 3 - voltage profile, three methods
h = figure('Position',[100 100 900 400]);
plot(buses, abs(Rt.V), '-o', 'Color', cB, 'MarkerFaceColor', cB, 'MarkerSize', 5); hold on;
plot(buses, abs(Rn.V), 'x', 'Color', cO, 'MarkerSize', 9, 'LineWidth', 1.4);
plot(buses, abs(Rb.V), 's', 'Color', cG, 'MarkerSize', 9, 'LineWidth', 1.2);
yline(0.95, '--k', '0.95 p.u.', 'LabelHorizontalAlignment','left');
plot(ib-1, Vmin, 'o', 'MarkerSize', 12, 'Color', 'k');
text(ib-1, Vmin-0.006, sprintf('V_{min} = %.4f p.u. (bus %d)', Vmin, ib-1), ...
    'HorizontalAlignment','right');
xlim([0 nbus-1]); ylim([0.89 1.01]); set(gca,'XTick',buses);
grid on; box on; xlabel('Bus'); ylabel('|V| (p.u.)');
legend('Transformed FDLF','Newton-Raphson','Backward/forward sweep', ...
    'Location','northeast');
title('Voltage profile: all three methods agree');
savefig_(h,'03_voltage_profile_validation');

% Fig 4 - convergence of all methods
h = figure('Position',[100 100 760 420]);
semilogy(1:Rs.iter, max(Rs.hist,[],2), '-o', 'Color', cO); hold on;
semilogy(1:Rt.iter, max(Rt.hist,[],2), '-o', 'Color', cB, 'MarkerFaceColor', cB);
semilogy(1:Rn.iter, max(Rn.hist,[],2), '-d', 'Color', cP, 'MarkerFaceColor', cP);
semilogy(1:Rb.iter, Rb.hist, '-s', 'Color', cG);
yline(1e-10, ':k', 'tolerance', 'LabelHorizontalAlignment','left');
grid on; box on; xlabel('Iteration'); ylabel('Convergence measure (p.u.)');
legend(sprintf('Standard FDLF (diverged at %d)',Rs.iter), ...
    sprintf('Transformed FDLF (%d)',Rt.iter), sprintf('Newton-Raphson (%d)',Rn.iter), ...
    sprintf('BFS, max|\\DeltaV| (%d)',Rb.iter), 'Location','northeast');
title('Convergence of the four load-flow methods');
savefig_(h,'04_convergence_all_methods');

%% Stage 4a - sweep the R/X ratio (scale every branch R)
kR = [0.1 0.2 0.3 0.4 0.45 0.5 0.6 0.7 0.8 0.9 1.0 1.25 1.5 2.0];
itS = nan(size(kR)); itT = itS; itN = itS;
for m = 1:numel(kR)
    [Ym, Sm] = feeder28(1, kR(m));
    a = lf_fdlf(Ym, Sm, 'standard');           if strcmp(a.status,'converged'), itS(m) = a.iter; end
    b = lf_fdlf(Ym, Sm, 'transformed', -90);   if strcmp(b.status,'converged'), itT(m) = b.iter; end
    c = lf_nr(Ym, Sm);                         if strcmp(c.status,'converged'), itN(m) = c.iter; end
end
rxm = kR*mean(RX);
fprintf('\nR/X SWEEP\n mean R/X   standard   transformed   NR\n');
fprintf('  %5.2f      %5g       %5g       %3g\n', [rxm; itS; itT; itN]);
h = figure('Position',[100 100 760 420]);
semilogy(rxm, itS, '-o', 'Color', cO, 'MarkerFaceColor', cO); hold on;
semilogy(rxm, itT, '-o', 'Color', cB, 'MarkerFaceColor', cB);
semilogy(rxm, itN, '-d', 'Color', cP);
xline(1, '--k', 'R/X = 1', 'LabelVerticalAlignment','middle');
xline(mean(RX), ':k', 'this feeder', 'LabelVerticalAlignment','top');
ylim([3 600]);
grid on; box on; xlabel('Mean branch R/X'); ylabel('Iterations to 10^{-10} p.u.');
legend('Standard FDLF (gap = diverged)','Transformed FDLF (\phi = -90°)', ...
    'Newton-Raphson','Location','east');
title('Standard FDLF stops converging at R/X \approx 1');
savefig_(h,'05_rx_sweep');

%% Stage 4b - sweep the rotation angle phi
phis = -180:5:180;  itP = nan(size(phis));
for m = 1:numel(phis)
    r = lf_fdlf(Y, S, 'transformed', phis(m));
    if strcmp(r.status,'converged'), itP(m) = r.iter; end
end
ok = ~isnan(itP);
fprintf('\nPHI SWEEP: converges for phi in [%s] deg\n', num2str(phis(ok)));
[itBest, kb] = min(itP);
fprintf('  fewest iterations: %d at phi = %d deg\n', itBest, phis(kb));
h = figure('Position',[100 100 760 400]);
semilogy(phis(ok), itP(ok), 'o', 'Color', cB, 'MarkerFaceColor', cB); hold on;
semilogy(phis(~ok), 6*ones(1,sum(~ok)), 'x', 'Color', cO, 'MarkerSize', 8, 'LineWidth', 1.4);
xline(-90, ':k', '\phi = -90°');
set(gca,'XTick',-180:30:180); xlim([-180 180]); ylim([5 600]);
grid on; box on; xlabel('Rotation angle \phi (deg)'); ylabel('Iterations');
legend('converged','diverged / no solution','Location','north');
title('Transformed FDLF: convergence window in \phi (periodic in 180°)');
savefig_(h,'06_phi_sweep');

%% Stage 4c - scale the load
ks = [0.5 1 1.5 2 2.5 3 3.25 3.5];
itS2 = nan(size(ks)); itT2 = itS2; itN2 = itS2; itB2 = itS2; vmin2 = itS2;
for m = 1:numel(ks)
    [Ym, Sm, bm, basem] = feeder28(ks(m), 1);
    a = lf_fdlf(Ym, Sm, 'standard');          if strcmp(a.status,'converged'), itS2(m) = a.iter; end
    b = lf_fdlf(Ym, Sm, 'transformed', -90);  if strcmp(b.status,'converged'), itT2(m) = b.iter; end
    c = lf_nr(Ym, Sm);                        if strcmp(c.status,'converged'), itN2(m) = c.iter; vmin2(m) = min(abs(c.V)); end
    d = lf_bfs(bm, Sm, basem);                if strcmp(d.status,'converged'), itB2(m) = d.iter; end
end
fprintf('\nLOAD SWEEP\n load x  standard  transformed  NR  BFS   Vmin(NR)\n');
fprintf('  %4.2f    %5g     %5g     %3g  %3g   %.4f\n', [ks; itS2; itT2; itN2; itB2; vmin2]);
h = figure('Position',[100 100 900 380]);
subplot(1,2,1);
plot(ks, itT2, '-o', 'Color', cB, 'MarkerFaceColor', cB); hold on;
plot(ks, itB2, '-s', 'Color', cG);  plot(ks, itN2, '-d', 'Color', cP);
grid on; box on; xlabel('Load multiplier'); ylabel('Iterations');
legend('Transformed FDLF','BFS','Newton-Raphson','Location','northwest');
title('Iterations vs loading');
subplot(1,2,2);
plot(ks, vmin2, '-o', 'Color', cB, 'MarkerFaceColor', cB);
yline(0.95,'--k','0.95'); grid on; box on;
xlabel('Load multiplier'); ylabel('V_{min} (p.u.)'); title('Minimum voltage (bus 25)');
savefig_(h,'07_load_sweep');

fprintf('\nFigures saved to %s\n', outdir);
