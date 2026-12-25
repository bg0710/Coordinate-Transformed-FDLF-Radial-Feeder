function S_kVA = feeder_losses(V, branch, base)
%FEEDER_LOSSES  Total series loss (kW + j kVAr) from bus voltages,
%   computed on the physical branch data (not the rotated matrix).
S_kVA = 0;
for k = 1:size(branch,1)
    i = branch(k,1)+1;  j = branch(k,2)+1;
    z = (branch(k,3)+1j*branch(k,4))/base.Z;
    I = (V(i)-V(j))/z;
    S_kVA = S_kVA + abs(I)^2*z*base.S/1e3;
end
end
