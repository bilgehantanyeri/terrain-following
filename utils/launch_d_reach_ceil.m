function [kp, kn] = launch_d_reach_ceil(R, s)
% LAUNCH_D_REACH_CEIL  Curvature ceilings evaluated over the reachable speed band.
%
%  A fixed "v0 +/- 5%" band assumes the aircraft holds v0 throughout the entry
%  window. The launch tube is a straight line, though: over a distance s the
%  aircraft can accelerate at full thrust, or decelerate at idle with the speed
%  brake. This routine evaluates the ceilings at the speed extremes that are
%  actually REACHABLE at that distance, which is the correct semantics because
%  FBGA chooses the speed profile itself; the question is whether a workable
%  speed can be placed there at all.
%
%    - structural ceiling, at the reliable SLOWEST speed: vL = 1.05 * v_min_reach(s)
%    - stall ceiling, at the reliable FASTEST speed:      vH = v_max_reach(s) / 1.05
%
%  The 1.05 factors are the same margins as in the fixed band: the last 5% of
%  what the brake or the throttle promises is not trusted, and the stall margin
%  is preserved. At s = 0 we have v_min_reach = v_max_reach = v0, so the
%  ceilings collapse exactly onto the fixed-band values; the fixed band is the
%  zero-distance special case of this construction.
%
%  Closed forms (the dynamics are linear in v^2):
%    brake    : v_min^2(s) = veqB2 + (v0^2 - veqB2) * exp(-2*aB*s)
%    throttle : v_max^2(s) = KA    - (KA    - v0^2) * exp(-2*aT*s)   (if KA > v0^2)
%  In a dive the brake cannot hold the speed down (veqB2 may exceed v0^2), and
%  the formula then correctly returns a rising speed. The slow end is never
%  taken below the stall speed (floored at v_stall).
%
%  Inputs:
%    R : struct of constants set up by decoupled_optimizer (veqB2, v0, aB,
%        vstall, KA, aT, vmax, g, nmax, nmin, cgam, rho, S, CLp, CLn, m)
%    s : distance vector along the tube (m)
%
%  Outputs:
%    kp, kn : pull-up and push-over curvature ceilings (1/m), same size as s

    vmin_r = sqrt(max(R.veqB2 + (R.v0^2 - R.veqB2) .* exp(-2*R.aB*s), R.vstall^2));
    if R.KA > R.v0^2
        vmax_r = sqrt(min(R.KA - (R.KA - R.v0^2) .* exp(-2*R.aT*s), R.vmax^2));
    else
        vmax_r = R.v0 * ones(size(s));         % no acceleration available on this slope
    end

    % --- pull-up ceiling: structural at the slowest, stall at the fastest ---
    vL = 1.05 * vmin_r;                        % reliable slowest
    vH = vmax_r / 1.05;                        % reliable fastest
    k_nw = R.g * (R.nmax - R.cgam) ./ vL.^2;
    k_cl = 0.5 * R.rho * R.S * R.CLp / R.m - R.g * R.cgam ./ vH.^2;
    kp = max(1e-9, min(k_nw, k_cl));

    % --- push-over ceiling: same formula, evaluated at the reliable slowest ---
    %  (at s = 0 this is 1.05*v0; if the aircraft can brake, the ceiling widens)
    q_h  = 0.5 * R.rho * vL.^2;
    nz_n = max(R.nmin, q_h * R.S * R.CLn / (R.m * R.g));
    kn = max(1e-9, abs(R.g * (nz_n - R.cgam) ./ vL.^2));
end
