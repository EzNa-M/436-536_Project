function par = swingup_params(sys, varargin)
% SWINGUP_PARAMS  Design parameters for the energy-based, track-limited swing-up.
%   par = swingup_params(sys)                    % defaults
%   par = swingup_params(sys,'k',20,'kp',5,...)  % name/value overrides
%
% Convention (dynamics.m): state z = [x; theta; xdot; thetadot], theta = 0
% pole horizontal to the left, theta = pi/2 upright, theta = -pi/2 (= 3*pi/2)
% hanging, x measured from the left end of the track.

p = inputParser;
addParameter(p,'xmin',0.0);       % track limits [m]
addParameter(p,'xmax',0.9);
addParameter(p,'margin',0.02);    % keep-out band at each end [m] (design choice)
addParameter(p,'Vmax',6.0);       % motor voltage limit [V]
addParameter(p,'k',20);           % energy gain, paper Eq.(8), on E/(m g l)
addParameter(p,'E0',0.0);         % reference energy [J]; 0 = upright
addParameter(p,'kp',5.0);         % cart centring (not in the paper)
addParameter(p,'kd',3.0);
addParameter(p,'alpha',8.0);      % barrier decay rate [1/s]
addParameter(p,'thd_max',11.0);   % assumed bound on |thetadot| for braking calc [rad/s]
parse(p,varargin{:});
par = p.Results;
par.xc = 0.5*(par.xmin + par.xmax);          % centring target
par.xlo = par.xmin + par.margin;
par.xhi = par.xmax - par.margin;

% worst-case cart-acceleration capability over theta, thetadot (xdot = 0 is the
% worst case because back-EMF helps braking)
[a_dec, a_acc] = braking_capability(sys, par.Vmax, par.thd_max);
par.a_cap = a_acc;               % guaranteed |a| available both ways [m/s^2]
par.n     = a_acc/sys.gravity;   % paper's n = u_max/g
par.a_b   = 0.9*a_dec;           % braking deceleration used in the barrier
end

function [a_dec, a_acc] = braking_capability(sys, Vmax, thd_max)
a_dec = inf; a_acc = inf;
for th = linspace(0,2*pi,121)
    for thd = linspace(-thd_max,thd_max,57)
        z = [0; th; 0; thd];
        [f,gx] = cart_affine(sys,z);
        a_dec = min(a_dec, -(f - Vmax*gx));
        a_acc = min(a_acc,  (f + Vmax*gx));
    end
end
end

function [f,gx] = cart_affine(sys,z)
% xddot = f(z) + gx(z)*v   (dynamics.m is affine in the voltage)
d0 = dynamics(sys,z,0);  d1 = dynamics(sys,z,1);
f  = d0(3);  gx = d1(3) - d0(3);
end
