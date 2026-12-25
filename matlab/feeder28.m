function [Ybus, Sspec, branch, base] = feeder28(loadScale, rScale)
%FEEDER28  28-bus, 11 kV radial feeder (Gupta & Brar 2010, Appendix A).
%   [Ybus, Sspec, branch, base] = feeder28(loadScale, rScale)
%   loadScale : multiplies every P and Q load   (default 1)
%   rScale    : multiplies every branch R, i.e. scales R/X (default 1)
%   Bus 0 is the slack (MATLAB index 1); buses 1-27 are PQ.
%   Sspec is the specified injection (generation - load) in p.u.

if nargin < 1, loadScale = 1; end
if nargin < 2, rScale = 1; end

% [from, to, R (ohm), X (ohm), P (kW), Q (kVAr)], load at the to-bus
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
26 27  0.273  0.113  35.28  36.00];

branch(:,3)   = branch(:,3)*rScale;
branch(:,5:6) = branch(:,5:6)*loadScale;

base.S = 100e6;                 % VA
base.V = 11e3;                  % V line-line
base.Z = base.V^2/base.S;       % 1.21 ohm
nbus = 28;

Ybus  = complex(zeros(nbus));
Sspec = complex(zeros(nbus,1));
for k = 1:size(branch,1)
    i = branch(k,1)+1;  j = branch(k,2)+1;
    y = 1/((branch(k,3)+1j*branch(k,4))/base.Z);
    Ybus(i,i) = Ybus(i,i)+y;   Ybus(j,j) = Ybus(j,j)+y;
    Ybus(i,j) = Ybus(i,j)-y;   Ybus(j,i) = Ybus(j,i)-y;
    Sspec(j)  = Sspec(j) - (branch(k,5)+1j*branch(k,6))*1e3/base.S;
end
end
