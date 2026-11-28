function [x] = static_state_feedback(sys,t,x0,K,xtilde,utilde)
% Energy-based swing-up (Astrom & Furuta, Automatica 2000) with a hand-off to
% the LQR law  v = utilde - K*(x - xtilde)  near the upright equilibrium.
% State order (dynamics.m): x = [cart position; theta; cart velocity; theta dot]
% theta = 0 pole horizontal-left, theta = pi/2 upright, theta = -pi/2 hanging.
% K = [] gives the swing-up law only.

Vmax = 6; %is it 6, nominal is 6, but max is what (maybe 8.6) 

% design constants (tuned/derived in the swing-up write-up)
par.xmin  = 0;      % track limits [m]
par.xmax  = 0.9;
par.margin = 0.02;  % keep-out band at each end [m]
par.Vmax  = Vmax;
par.k     = 20;     % energy gain, paper Eq. (8), on E/(m*g*l)
par.E0    = 0;      % reference energy [J], 0 = upright
par.kp    = 5;      % cart centering stiffness [1/s^2]
par.kd    = 3;      % cart centering damping [1/s]
par.alpha = 8;      % track-barrier decay rate [1/s]
par.thdmax = 11;    % assumed bound on |theta dot| [rad/s]
par.hand  = [0.15 1.5 0.2 0.15];  % LQR hand-off: |dtheta|,|thetadot|,|xdot|,|dx|
par.xc    = 0.5*(par.xmin + par.xmax);
par.xlo   = par.xmin + par.margin;
par.xhi   = par.xmax - par.margin;
[par.a_cap, par.a_b] = accel_limits(sys, par);   % worst-case accel and braking

u = @(x) swingup_lqr(sys, x, K, xtilde, utilde, par);

[~,x] = ode45(@(t,x) sys.dynamics(x,u(x)),t,x0,odeset('MaxStep',0.005));

end

function v = swingup_lqr(sys,x,K,xtilde,utilde,par)
% u(x): motor voltage, |v| <= Vmax
e = x - xtilde;
e(2) = mod(x(2) - xtilde(2) + pi, 2*pi) - pi;     % wrap the pole angle error
h = par.hand;
if ~isempty(K) && abs(e(2)) < h(1) && abs(x(4)) < h(2) && abs(x(3)) < h(3) && abs(e(1)) < h(4)
    v = utilde - K*e;                             % LQR near upright
else
    v = swingup(sys,x,par);                       % energy swing-up elsewhere
end
v = max(-par.Vmax, min(par.Vmax, v));
end

function v = swingup(sys,z,par)
mp = sys.mass_pendulum;  L = sys.length_pole;  g = sys.gravity;
ml = mp*L/2;             % m*l
J  = mp*L^2/3;           % pole inertia about the pivot
x = z(1); th = z(2); xd = z(3); thd = z(4);

% pole energy, zero when upright, and normalized error (paper Eq. 2)
E  = 0.5*J*thd^2 + ml*g*(sin(th) - 1);
En = (E - par.E0)/(ml*g);
% energy law (paper Eq. 8): dE/dt = -ml*a*thd*sin(th) - bp*thd^2
if thd*sin(th) >= 0, s = 1; else, s = -1; end
aE = g*max(-par.a_cap/g, min(par.a_cap/g, par.k*En*s));
aC = -par.kp*(x - par.xc) - par.kd*xd;            % centering (not in the paper)
a  = aE + aC;

% voltage-limited acceleration range: xddot = f + gx*v
d0 = sys.dynamics(z,0);  d1 = sys.dynamics(z,1);
f = d0(3);  gx = d1(3) - d0(3);
lo = f - par.Vmax*gx;  hi = f + par.Vmax*gx;

% track barrier: stopping distance at deceleration a_b stays inside [xlo,xhi]
ab = par.a_b;  al = par.alpha;
hR = par.xhi - x - max(xd,0)^2/(2*ab);
hL = x - par.xlo - max(-xd,0)^2/(2*ab);
hi = min(hi, -ab + al*ab*hR/max( xd,0.05));
lo = max(lo,  ab - al*ab*hL/max(-xd,0.05));
if lo > hi, lo = min(lo,hi); hi = lo; end

a = min(max(a, max(lo,-par.a_cap)), min(hi,par.a_cap));
v = (a - f)/gx;                                   % cancel f, impose xddot = a
end

function [a_cap, a_b] = accel_limits(sys,par)
% Worst-case cart acceleration available at +/-Vmax over theta, thetadot
% (xdot = 0 is the worst case; back-EMF only helps braking).
a_dec = inf;  a_acc = inf;
for th = linspace(0,2*pi,121)
    for thd = linspace(-par.thdmax,par.thdmax,57)
        z  = [0; th; 0; thd];
        d0 = sys.dynamics(z,0);  d1 = sys.dynamics(z,1);
        f  = d0(3);  gx = d1(3) - d0(3);
        a_dec = min(a_dec, -(f - par.Vmax*gx));
        a_acc = min(a_acc,   f + par.Vmax*gx);
    end
end
a_cap = a_acc;
a_b   = 0.9*a_dec;
end
