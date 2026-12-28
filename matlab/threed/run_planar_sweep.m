function R = run_planar_sweep()
%RUN_PLANAR_SWEEP  How the planar example depends on the vessel parameters.
%
%   The vessel bending stiffness B_v and the foundation modulus k of the
%   planar example are illustrative values, not measurements. This function
%   solves the 120 mm case of RUN_PLANAR_BEAM for B_v = 200, 2000 and 20000
%   N mm^2 and for k = 1/3, 1 and 3 times 0.0158 N/mm^2, each from scratch.
%   Output: results/planar_sweep.json and planar_sweep.log.
here = fileparts(mfilename('fullpath'));  res = fullfile(here, 'results');
fid = fopen(fullfile(res, 'planar_sweep.log'), 'w');  c = onCleanup(@() fclose(fid));
B = 158.4e3*pi*0.889^4/64;  R = struct([]);
fprintf(fid, '%s   MATLAB %s\n B_v (N mm^2)  k (N/mm^2)  flag  wall reaction (N)  peak (mm)  max |H| after first edge (N)  max B kappa^2/2 (N)  last contact (mm)  tip force (N)  edge strain\n', char(datetime('now')), version);
for Bv = [200 2000 20000]
    for f = [1/3 1 3]
        G = geometry3d(1.6, 0, 6);  G.Bv = Bv;
        try
            [~, x, out, prob] = evalc('continuation_solve3d(G, G.S_il + 120, B, 0.0158*f);');
            S = postprocess3d(prob, x, out);
            e = sqrt(sum(diff(S.Pv).^2, 2))./sqrt(sum(diff(S.P).^2, 2)) - 1;
            r = struct('Bv', Bv, 'k', 0.0158*f, 'flag', S.flag, 'F', S.F_kkt, 'peak', S.peak, 'H', S.H_absmax_after_first_edge, ...
                'halfBk2', S.halfBk2_max, 'last', S.s_last_contact, 'tip', S.tip_force, 'emin', min(e), 'emax', max(e), 'box', min([x - (prob.x_ref - 25); prob.x_ref + 25 - x]));
        catch ME
            r = struct('Bv', Bv, 'k', 0.0158*f, 'flag', -9, 'F', NaN, 'peak', NaN, 'H', NaN, 'halfBk2', NaN, 'last', NaN, 'tip', NaN, 'emin', NaN, 'emax', NaN, 'box', NaN);
            fprintf(fid, '%s\n', ME.message);
        end
        if isempty(R), R = r; else, R(end+1) = r; end %#ok<AGROW>
        fprintf(fid, '%8.0f  %10.5f  %4d  %10.4f  %10.4f  %10.4f  %10.4f  %10.1f  %10.4f  %8.4f to %8.4f  box margin %.1f mm\n', r.Bv, r.k, r.flag, r.F, r.peak, r.H, r.halfBk2, r.last, r.tip, r.emin, r.emax, r.box);
    end
end
f = fopen(fullfile(res, 'planar_sweep.json'), 'w');  fprintf(f, '%s', jsonencode(R, 'PrettyPrint', true));  fclose(f);
end
