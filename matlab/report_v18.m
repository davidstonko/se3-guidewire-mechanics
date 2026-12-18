function R = report_v18()
%REPORT_V18  Extra quantities quoted in draft v18, read from the saved solutions.
%
%   R = report_v18() loads results/base.mat (planar base case, widening lumen) and
%   threed/results/run3d_R6.mat (non-planar case, constant radius) and computes
%
%     - the lengths of the edges of the deformed vessel polygon in the planar base case,
%       against the State 1 spacing (the vessel has no axial stiffness, §3.3 and §7.1),
%     - the arc length along the wire at which the wire leaves the iliac segment, that is,
%       where the State 1 label of its nearest point on the deformed centerline passes S_il
%       (the vertical line in Figures 5B and 7D),
%     - where the tip of the wire lies along the vessel at equilibrium (§6.2),
%     - the largest and smallest clock shift over all vessel nodes of the non-planar case (§6.6).
%
%   Writes results/report_v18.json and results/report_v18.log. No solve is run.

here = fileparts(mfilename('fullpath'));
B = load(fullfile(here, 'results', 'base.mat'));
T = load(fullfile(here, 'threed', 'results', 'run3d_R6.mat'));
F = T.fig;

R = struct();

% ---- planar base case: stretch of the vessel polygon
e1 = vecnorm(diff(B.P, 1, 1), 2, 2);          % State 1 edge lengths
e2 = vecnorm(diff(B.Pv, 1, 1), 2, 2);         % State 2 edge lengths
strain = e2 ./ e1 - 1;
R.planar_edge_state1_mm = median(e1);
R.planar_edge_min_mm = min(e2);
R.planar_edge_max_mm = max(e2);
R.planar_strain_min = min(strain);
R.planar_strain_max = max(strain);
R.planar_edges_beyond_10pct = sum(abs(strain) > 0.10);
R.planar_vessel_length_state1_mm = sum(e1);
R.planar_vessel_length_state2_mm = sum(e2);

% ---- planar base case: where the wire leaves the iliac segment, and where the tip lies
sig = nearest_label(B.Pw, B.Pv, B.s_v(:));
R.planar_S_il_mm = B.S_il;
R.planar_wire_leaves_iliac_s_mm = crossing(B.s_w(:), sig, B.S_il);
R.planar_tip_label_mm = sig(end);
R.planar_tip_into_aorta_mm = sig(end) - B.S_il;
R.planar_tip_short_of_end_mm = B.s_v(end) - sig(end);

% ---- non-planar case
s1 = [0; cumsum(vecnorm(diff(F.P1, 1, 1), 2, 2))];   % State 1 arc length of the vessel nodes
sig3 = nearest_label(F.Pw, F.Pv, s1);
R.nonplanar_S_il_mm = F.S_il;
R.nonplanar_wire_leaves_iliac_s_mm = crossing(F.s_w(:), sig3, F.S_il);
R.nonplanar_tip_into_aorta_mm = sig3(end) - F.S_il;

% ---- non-planar case: clock shift at every vessel node, not only at the stations of table S3
addpath(fullfile(here, 'threed'));
Gm = T.S.geometry;
st = (1:size(F.P1, 1) - 2)' * Gm.hv;                  % State 1 arc lengths of the interior nodes
C = clock_shift3d(F.P1, T.S.base.Pv, [0 0 1], st, Gm.hv);
C50 = clock_shift3d(F.P1, T.S.base.Pv, [0 0 1], [50; 150], Gm.hv);
R.clock_shift_at_50_and_150_deg = C50.shift(:)';      % must reproduce table S3 (+2.8 and -6.9)
[R.clock_shift_max_deg, i1] = max(C.shift);
R.clock_shift_max_at_sigma_mm = st(i1);
[R.clock_shift_min_deg, i2] = min(C.shift);
R.clock_shift_min_at_sigma_mm = st(i2);

% ---- output
fid = fopen(fullfile(here, 'results', 'report_v18.json'), 'w');
fprintf(fid, '%s\n', jsonencode(R, 'PrettyPrint', true));
fclose(fid);
fid = fopen(fullfile(here, 'results', 'report_v18.log'), 'w');
c = onCleanup(@() fclose(fid));
fn = fieldnames(R);
for i = 1:numel(fn)
    fprintf(fid, '%-36s %s\n', fn{i}, num2str(R.(fn{i}), 6));
    fprintf('%-36s %s\n', fn{i}, num2str(R.(fn{i}), 6));
end
end


function sig = nearest_label(W, V, s)
%NEAREST_LABEL  For each row of W, the label s interpolated at its nearest point on the
%   polygon V (one row per node, label s at the nodes).
n = size(W, 1);
sig = zeros(n, 1);
A = V(1:end-1, :);
D = diff(V, 1, 1);
L2 = sum(D.^2, 2);
for j = 1:n
    t = sum((W(j, :) - A) .* D, 2) ./ L2;
    t = min(max(t, 0), 1);
    X = A + t .* D;
    [~, k] = min(sum((W(j, :) - X).^2, 2));
    sig(j) = s(k) + t(k) * (s(k+1) - s(k));
end
end


function sc = crossing(sw, sig, S)
%CROSSING  First wire arc length at which the label sig passes S (linear interpolation).
k = find(sig(1:end-1) < S & sig(2:end) >= S, 1, 'first');
if isempty(k)
    sc = NaN;
else
    sc = sw(k) + (S - sig(k)) / (sig(k+1) - sig(k)) * (sw(k+1) - sw(k));
end
end
