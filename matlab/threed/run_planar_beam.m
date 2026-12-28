function R = run_planar_beam(parts)
%RUN_PLANAR_BEAM  The planar test problem of Sections 6.2 to 6.4.
%
%   R = RUN_PLANAR_BEAM() solves the planar iliac segment (GEOMETRY3D with
%   A = 0) with a constant lumen radius of 6 mm, so that Assumption 5.1(c)
%   holds, and with the geometrically linear vessel beam of Section 3.3. The
%   wire, the solver and the contact constraint are those of the non-planar
%   problem (RUN_DEMOS_3D). Four parts, selected by the string parts
%   (default 'lsri'):
%
%     l  lengths: 0 to 180 mm of wire added to the iliac arc length. Every
%        length is solved from scratch by CONTINUATION_SOLVE3D (rigid vessel,
%        wire stiffness raised, foundation relaxed). No solution of another
%        length is used as a start.
%     s  other starts for the 120 mm case: random smooth initial wires inside
%        the lumen, in and out of the plane, with the final parameters from
%        the first solve on and no continuation.
%     i  insertion: the wire is advanced from 20 mm in steps of 10 mm, each
%        equilibrium started from the previous one.
%     r  refinement of the 120 mm case to node spacings of 0.8 and 0.4 mm.
%
%   For each solution: energy, wall reaction, contact arcs, displacement split
%   into parts normal and tangential to the State 1 centreline, edge strain of
%   the vessel, material force and line load.
%   Output: results/planar_beam.mat, planar_beam_summary.json, planar_beam.log.

if nargin < 1, parts = 'lsir'; end
here = fileparts(mfilename('fullpath'));  resdir = fullfile(here, 'results');
fid = fopen(fullfile(resdir, 'planar_beam.log'), 'w');  c = onCleanup(@() fclose(fid));
say(fid, '%s   MATLAB %s\n', char(datetime('now')), version);
say(fid, 'Planar geometry (A = 0), constant lumen radius 6 mm, linear vessel beam B_v = 200 N mm^2, k = 0.0158 N/mm^2\n');
B = 158.4e3*pi*0.889^4/64;  kbar = 0.0158;  Rl = 6;
G = geometry3d(1.6, 0, Rl);
R = struct('B', B, 'kbar', kbar, 'S_il', G.S_il, 'min_Rc', G.check.min_Rc, 'h', G.hv);
D = struct();

% ---- base case, always solved
[~, base] = solve_case(G, 120, B, kbar);
say(fid, '\nRigid vessel, 120 mm:\n');       report(fid, base.rigid);
say(fid, '\nDeformable vessel, 120 mm:\n');  report(fid, base.S);
[txt, K] = evalc('kkt_diagnostics3d(base.prob, base.x, base.out);');  say(fid, '%s', txt);
R.base = small(base.S);  R.rigid = small(base.rigid);  R.kkt = K;  D.base = base.S;

if any(parts == 'l')
    say(fid, '\nLENGTHS, each from scratch\n');
    Ls = [0 30 60 90 120 150 180];  R.length = struct([]);
    for q = 1:numel(Ls)
        try
            [~, c1] = solve_case(G, Ls(q), B, kbar);
            say(fid, '\n%d mm of wire added:\n', Ls(q));  report(fid, c1.S);
            [txt, K1] = evalc('kkt_diagnostics3d(c1.prob, c1.x, c1.out);');  say(fid, '%s', txt);
            s1 = small(c1.S);  s1.added = Ls(q);  s1.min_eig = K1.min_eig_strong;
            s1.max_diff_from_120 = max(abs(c1.S.U - base.S.U));
            s1.max_vecdiff_from_120 = max(sqrt(sum((c1.S.Uv - base.S.Uv).^2, 2)));
            say(fid, '  largest difference of the vessel displacement from the 120 mm case: %.2e mm\n', s1.max_vecdiff_from_120);
            if isempty(R.length), R.length = s1; else, R.length(end+1) = s1; end
            D.(sprintf('add%d', Ls(q))) = c1.S;
        catch ME
            say(fid, '\n%d mm of wire added: NOT SOLVED (%s)\n', Ls(q), ME.message);
        end
        save(fullfile(resdir, 'planar_beam.mat'), 'R', 'D', '-v7');
    end
end

if any(parts == 's')
    say(fid, '\nOTHER STARTS, 120 mm, final parameters from the first solve\n');
    rs = RandStream('mt19937ar', 'Seed', 1);
    prob = base.prob;  Pr = resample(G.P, prob.ell, prob.M);  s = linspace(0, 1, prob.M)';
    R.starts = struct('E', {}, 'flag', {}, 'F_kkt', {}, 'peak', {}, 'dist', {}, 'tail', {});
    for q = 1:20
        a = randn(rs, 6, 3);  d = zeros(prob.M, 3);
        for m = 1:6, d = d + sin(m*pi*s/2).*a(m,:)/m; end
        d = d - d(1,:);  d = 5*d/max(sqrt(sum(d.^2, 2)));                % at most 5 mm, inside the 5.56 mm clearance
        x0 = pack_nodes3d(prob, G.P, Pr + d);
        [x, o] = solve_equilibrium3d(prob, x0, false, 3000);
        Sq = postprocess3d(prob, x, o);
        dw = max(sqrt(sum((Sq.Pw - base.S.Pw).^2, 2)));
        R.starts(q) = struct('E', Sq.E, 'flag', o.flag, 'F_kkt', Sq.F_kkt, 'peak', Sq.peak, 'dist', dw, 'tail', Sq.Pw(end,3));
        say(fid, '  start %2d: flag %d  E = %.6f  wall reaction %.4f N  peak %.4f mm  largest wire distance from the base solution %.2e mm\n', q, o.flag, Sq.E, Sq.F_kkt, Sq.peak, dw);
    end
end

if any(parts == 'i')
    say(fid, '\nINSERTION by length, each step from the previous equilibrium\n');
    ells = [20:10:300, base.prob.ell];  Pw = [];  Pv = G.P;  R.insertion = struct('ell', {}, 'E', {}, 'flag', {}, 'F_kkt', {}, 'tip', {}, 'H', {});
    for q = 1:numel(ells)
        prob = build_problem3d(G, ells(q), B, kbar*G.hv, [], false);
        if isempty(Pw), W0 = resample(G.P, prob.ell, prob.M);
        else
            t = Pw(end,:) - Pw(end-1,:);  t = t/norm(t);  m0 = size(Pw,1);  mm = min(m0, prob.M);
            W0 = [Pw(1:mm,:); Pw(end,:) + (1:prob.M-mm)'*prob.h0.*t];
        end
        [x, o] = solve_equilibrium3d(prob, pack_nodes3d(prob, Pv, W0), false, 3000);
        if o.flag ~= 1, say(fid, '  length %.1f mm: flag %d, optimality %.1e\n', prob.ell, o.flag, o.firstorderopt); end
        Sq = postprocess3d(prob, x, o);  Pw = Sq.Pw;  Pv = Sq.Pv;
        R.insertion(q) = struct('ell', prob.ell, 'E', Sq.E, 'flag', o.flag, 'F_kkt', Sq.F_kkt, 'tip', Sq.tip_force, 'H', median(Sq.He(2:end)));
        say(fid, '  length %6.1f mm: flag %d  E = %.6f  wall reaction %.4f N  tip force %.4f N  median H %.4f N\n', prob.ell, o.flag, Sq.E, Sq.F_kkt, Sq.tip_force, median(Sq.He(2:end)));
    end
    R.insertion_wire_distance = max(sqrt(sum((Sq.Pw - base.S.Pw).^2, 2)));
    say(fid, '  end of the insertion against the base solution: E %.6f and %.6f, largest wire distance %.2e mm\n', Sq.E, base.S.E, R.insertion_wire_distance);
end
save(fullfile(resdir, 'planar_beam.mat'), 'R', 'D', '-v7');
write_json(resdir, R);

if any(parts == 'r')
    say(fid, '\nREFINEMENT, 120 mm\n');  R.mesh = small(base.S);
    for h = [0.8 0.4]
        Gh = geometry3d(h, 0, Rl);  tic;
        [~, ch] = solve_case(Gh, 120, B, kbar);
        say(fid, '\nnode spacing %.4f mm, %.0f s:\n', Gh.hv, toc);  report(fid, ch.S);
        R.mesh(end+1) = small(ch.S);
        D.(sprintf('mesh%d', round(100*h))) = ch.S;
        save(fullfile(resdir, 'planar_beam.mat'), 'R', 'D', '-v7');  write_json(resdir, R);
    end
end
say(fid, '\ndone\n');
end

function [x, c] = solve_case(G, added, B, kbar)
[~, x, out, prob, ~, rig] = evalc('continuation_solve3d(G, G.S_il + added, B, kbar);');
c = struct('x', x, 'out', out, 'prob', prob);
c.S = extra(postprocess3d(prob, x, out), prob, out);
c.rigid = extra(postprocess3d(rig.prob, rig.x, rig.out), rig.prob, rig.out);
end

function S = extra(S, prob, ~)
% Vessel strain, displacement components, tip balance, end of the free straight part.
L1 = sqrt(sum(diff(S.P).^2, 2));  L2 = sqrt(sum(diff(S.Pv).^2, 2));  e = L2./L1 - 1;
S.strain = e;  S.strain_min = min(e);  S.strain_max = max(e);  S.strain_jump = max(abs(diff(e)));
S.shortening = sum(L1) - sum(L2);
T = [S.P(2,:) - S.P(1,:); S.P(3:end,:) - S.P(1:end-2,:); S.P(end,:) - S.P(end-1,:)];
T = T./sqrt(sum(T.^2, 2));  ut = sum(S.Uv.*T, 2);
S.u_tangential = ut;  S.u_normal = sqrt(max(S.U.^2 - ut.^2, 0));
S.peak_normal = max(S.u_normal);  S.peak_tangential = max(abs(ut));
t = S.Pw(end,:) - S.Pw(end-1,:);  t = t/norm(t);
S.H_from_tip = dot(S.fvec(end,:), t);              % -mu({l}) t.n, Theorem 5.4
S.H_last_edge = S.He(end);
% How far the straight continuation from the last contact stays in the region (5).
j = round(S.s_last_contact/S.h) + 1;  S.s_free_until = NaN;
if j < size(S.Pw,1)
    y = S.Pw(j,:);  d = S.Pw(min(j+1, end),:) - y;  d = d/norm(d);  r = 0;
    while r < 400
        z = y + r*d;
        if dist_poly(z, S.Pv) > prob.R(1) - prob.rw + 1e-6 + 1e-3*(r == 0)*prob.R(1), break; end
        r = r + 0.1;
    end
    S.s_free_until = S.s_last_contact + r;
end
% State 1 label of the vessel point nearest the tip.
[~, ~, lab] = dist_poly(S.Pw(end,:), S.Pv);  S.tip_into_aorta = lab*prob.hv - prob.S_il;
lw = zeros(size(S.Pw,1), 1);
for q = 1:numel(lw), [~, ~, lw(q)] = dist_poly(S.Pw(q,:), S.Pv); end
lw = lw*prob.hv;  q = find(lw >= prob.S_il, 1);
if isempty(q) || q == 1, S.s_leaves_iliac = NaN; else
    S.s_leaves_iliac = S.s_w(q-1) + (prob.S_il - lw(q-1))/(lw(q) - lw(q-1))*S.h; end
end

function [d, foot, lab] = dist_poly(z, V)
A = V(1:end-1,:);  E = diff(V);  t = min(max(sum((z - A).*E, 2)./sum(E.^2, 2), 0), 1);
F = A + t.*E;  [d, i] = min(sqrt(sum((z - F).^2, 2)));  foot = F(i,:);  lab = i - 1 + t(i);
end

function report(fid, S)
say(fid, '  flag %d, first-order optimality %.1e, h = %.4f mm, wire %.2f mm\n', S.flag, S.firstorderopt, S.h, S.ell);
say(fid, '  E = %.6f N mm (wire %.4f, vessel bending %.4f, foundation %.4f)\n', S.E, S.E_wire, S.E_vessel, S.E_foundation);
say(fid, '  wall reaction %.4f N from the multipliers, %.4f N from the line load with H = 0, tip force %.4f N\n', S.F_kkt, S.F_line_vec, S.tip_force);
for q = 1:numel(S.arcs)
    say(fid, '    s = %6.1f to %6.1f mm (%d nodes), %s, %.4f N\n', S.arcs(q).s0, S.arcs(q).s1, S.arcs(q).nodes, S.arcs(q).side, S.arcs(q).force);
end
say(fid, '  peak displacement %.4f mm at sigma = %.1f mm (normal part at most %.4f, tangential part at most %.4f), first bend %.4f, aorta %.4f mm\n', ...
    S.peak, S.peak_at_s, S.peak_normal, S.peak_tangential, S.peak_first_bend, S.aorta_shift);
say(fid, '  vessel edge strain %.4f to %.4f, largest change between neighbouring edges %.4f, net shortening %.3f mm\n', S.strain_min, S.strain_max, S.strain_jump, S.shortening);
say(fid, '  |H| after the first edge at most %.4f N, first edge %.4f N, max B kappa^2/2 %.4f N, at the sheath %.4f N\n', S.H_absmax_after_first_edge, S.H_first_edge, S.halfBk2_max, S.halfBk2_exit);
say(fid, '  H on the last edge %.3e N, -mu({l}) t.n %.3e N\n', S.H_last_edge, S.H_from_tip);
say(fid, '  last contact s = %.1f mm, straight continuation in the lumen to s = %.1f mm, tip %.1f mm into the aorta, wire leaves iliac at s = %.1f mm\n', S.s_last_contact, S.s_free_until, S.tip_into_aorta, S.s_leaves_iliac);
end

function s = small(S)
f = fieldnames(S);  s = struct();
for q = 1:numel(f)
    v = S.(f{q});
    if isscalar(v) && (isnumeric(v) || islogical(v)) || strcmp(f{q}, 'arcs'), s.(f{q}) = v; end
end
if ~isfield(s, 'arcs'), s.arcs = S.arcs; end
end

function Q = resample(V, ell, M)
s = [0; cumsum(sqrt(sum(diff(V).^2, 2)))];  Q = interp1(s, V, linspace(0, ell, M)', 'linear', 'extrap');
end

function write_json(resdir, R)
f = fopen(fullfile(resdir, 'planar_beam_summary.json'), 'w');  fprintf(f, '%s', jsonencode(R, 'PrettyPrint', true));  fclose(f);
end

function say(fid, varargin)
fprintf(varargin{:});  fprintf(fid, varargin{:});
end
