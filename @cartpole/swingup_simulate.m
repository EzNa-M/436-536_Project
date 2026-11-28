function [t, Z, V, Acmd, mode] = swingup_simulate(sys, z0, T, dt, par, K, zt, hand)
% SWINGUP_SIMULATE  Fixed-step RK4 simulation of the swing-up (and optional LQR catch).
%   The controller is discontinuous (sign switching, clipping), so a fixed step
%   is used instead of ode45.
%   K, zt : LQR gain (1x4, u = -K*(z-zt)) and upright set-point; pass [] for swing-up only.
%   hand  : struct with fields thc, thdc, xdc, xwin (hand-off region).

if nargin < 6, K = []; end
if nargin < 8 || isempty(hand)
    hand = struct('thc',0.15,'thdc',1.5,'xdc',0.2,'xwin',0.15);
end
wrap = @(a) mod(a + pi, 2*pi) - pi;
N = round(T/dt);
t = (0:N)'*dt;  Z = zeros(N+1,4);  V = zeros(N+1,1);  Acmd = zeros(N+1,1);  mode = zeros(N+1,1);
z = z0(:);  Z(1,:) = z';  lqr_on = false;
for i = 1:N
    if ~isempty(K) && ~lqr_on
        e = z - zt(:);  e(2) = wrap(z(2) - zt(2));
        if abs(e(2)) < hand.thc && abs(z(4)) < hand.thdc && abs(z(3)) < hand.xdc && abs(e(1)) < hand.xwin
            lqr_on = true;
        end
    end
    if lqr_on
        e = z - zt(:);  e(2) = wrap(z(2) - zt(2));
        v = min(max(-K*e, -par.Vmax), par.Vmax);  a = 0;
    else
        [v, a] = swingup(sys, z, par);
    end
    V(i) = v;  Acmd(i) = a;  mode(i) = lqr_on;
    k1 = dynamics(sys, z,            v);
    k2 = dynamics(sys, z + 0.5*dt*k1, v);
    k3 = dynamics(sys, z + 0.5*dt*k2, v);
    k4 = dynamics(sys, z +     dt*k3, v);
    z  = z + dt/6*(k1 + 2*k2 + 2*k3 + k4);
    Z(i+1,:) = z';
end
V(end) = V(end-1);  Acmd(end) = Acmd(end-1);  mode(end) = mode(end-1);
end
