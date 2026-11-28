function [v, a, info] = swingup(sys, z, par)
% SWINGUP  Energy-based swing-up voltage (Astrom & Furuta, Automatica 2000),
%          written for the dynamics.m convention, with track and voltage limits.
%
%   [v, a, info] = swingup(sys, z, par)
%   z   = [x; theta; xdot; thetadot]       par = swingup_params(sys)
%   v   = motor voltage [V]  (|v| <= par.Vmax)
%   a   = commanded cart (pivot) acceleration [m/s^2]
%
% Steps (numbering follows the paper):
%   Eq.(2)  E  = 1/2 J thd^2 + m g l (sin(th) - 1)       zero when upright
%   Eq.(5)  dE/dt = -m l a thd sin(th) - bp thd^2        (a = cart accel.)
%   Eq.(8)  a_E = g*sat_n( k*(E-E0)/(m g l) * sign(thd*sin(th)) )
%   + centring a_c = -kp (x-xc) - kd xdot                 (extension)
%   + track barrier and voltage limits clip a              (extension)
%   v = (a - f_x(z))/g_x(z)  so that xddot = a             (partial lin.)

mp = sys.mass_pendulum;  L = sys.length_pole;  g = sys.gravity;
h  = mp*L/2;             % m*l
J  = mp*L^2/3;           % pivot inertia
x = z(1); th = z(2); xd = z(3); thd = z(4);

% --- energy and energy law -------------------------------------------------
E   = 0.5*J*thd^2 + h*g*(sin(th) - 1);
En  = (E - par.E0)/(h*g);              % normalised energy error
sig = thd*sin(th);                     % = phidot*cos(phi) in the paper's angle
if sig >= 0, sgn = 1; else, sgn = -1; end      % sign(0) = +1, as in the paper
aE  = g*min(max(par.k*En*sgn, -par.n), par.n);
aC  = -par.kp*(x - par.xc) - par.kd*xd;
a   = aE + aC;

% --- voltage-limited range of cart acceleration ----------------------------
[f,gx] = cart_affine(sys,z);
lo = f - par.Vmax*gx;   hi = f + par.Vmax*gx;

% --- track barrier (braking-distance form, guaranteed deceleration a_b) -----
ab = par.a_b; al = par.alpha; xe = 0.05;
hR = par.xhi - x - max(xd,0)^2/(2*ab);
hL = x - par.xlo - max(-xd,0)^2/(2*ab);
uR = -ab + al*ab*hR/max(xd,xe);        % upper limit on a (right wall)
uL =  ab - al*ab*hL/max(-xd,xe);       % lower limit on a (left wall)
hi = min(hi,uR);   lo = max(lo,uL);
if lo > hi, lo = min(lo,hi); hi = lo; end      % only outside the safe set

a = min(max(a, max(lo,-par.a_cap)), min(hi,par.a_cap));
v = (a - f)/gx;
v = min(max(v,-par.Vmax),par.Vmax);

info = struct('E',E,'En',En,'aE',aE,'aC',aC,'lo',lo,'hi',hi,'hR',hR,'hL',hL);
end

function [f,gx] = cart_affine(sys,z)
d0 = dynamics(sys,z,0);  d1 = dynamics(sys,z,1);
f  = d0(3);  gx = d1(3) - d0(3);
end
