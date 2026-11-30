function [x] = static_state_feedback(sys,t,x0,K,xtilde,utilde)
Vmax = 6;
par.Vmax = Vmax;
par.xmin = 0;  par.xmax = 0.9;  par.margin = 0.02;
par.xc  = 0.5*(par.xmin + par.xmax);          % track centre
par.Lh  = 0.5*(par.xmax - par.xmin) - par.margin;   % 0.43 m
par.k   = 20;   par.E0 = 0;   par.n = 0.73; %how is this calculated
par.alpha = 10;  par.eps = 0.05;
par.hand = [0 1.5 0.2 0.15];

% parameters from the force relation (image), no dynamics() call
mp = sys.mass_pendulum; 
mc = sys.mass_cart; 
L = sys.length_pole; 
g = sys.gravity;
par.Kv  = (sys.eta_g*sys.kg*sys.eta_m*sys.kt)/(sys.rmp*sys.Ra);
par.Kem = (sys.eta_g*sys.kg^2*sys.eta_m*sys.kt*sys.kb)/(sys.rmp*sys.rpp*sys.Ra);
mrot    = (sys.eta_g*sys.kg^2*sys.Jm)/(sys.rpp*sys.rmp);
par.M   = mc + mp + mrot;
par.J   = mp*L^2/3;  par.ml = mp*L/2;  par.g = g;
par.a_b = 0.65*par.Kv*Vmax/par.M;     % conservative braking, not proven %how was this calculated   

u = @(x) swingup_lqr(sys,x,K,xtilde,utilde,par);
[~,x] = ode45(@(t,x) sys.dynamics(x,u(x)),t,x0,odeset('MaxStep',0.005));
end

function v = swingup_lqr(sys,x,K,xtilde,utilde,par)
e = x - xtilde;
e(2) = mod(x(2) - xtilde(2) + pi, 2*pi) - pi;
h = par.hand;
%if ~isempty(K) && abs(e(2)) < h(1) && abs(x(4)) < h(2) && abs(x(3)) < h(3) && abs(e(1)) < h(4)'
if ~isempty(K) && abs(e(2)) < h(1) && abs(x(4)) < h(2)

    v = utilde - K*e;
else
    v = swingup_volts(sys,par,x);
end
v = max(-par.Vmax, min(par.Vmax, v));
end

function v = swingup_volts(sys,par,z)
x = z(1); 
th = z(2); 
xd = z(3); 
thd = z(4);
g = par.g;
ml = par.ml;
E  = 0.5*par.J*thd^2 + ml*g*(sin(th) - 1) + 0.5*(sys.mass_pendulum + sys.mass_cart)*(xd)^2;
En = (E - par.E0)/(ml*g);   % normalized energy

if thd*sin(th) >= 0, 
    s = 1; 
else, 
    s = -1; 
end

a  = par.n*g*max(-1, min(1, par.k*En*s));       % paper Eq. (8), accel
xc = x - par.xc;
if sign(a)*xc > 0                                % pushing toward the nearer wall
    a = a*max(0, 1 - (xc/par.Lh)^2);
end

% voltage-limited accel range (approximate cart model)
aLo = (-par.Kv*par.Vmax - par.Kem*xd)/par.M;
aHi = ( par.Kv*par.Vmax - par.Kem*xd)/par.M;
% braking-distance barrier (Sec. 4.3)
ab = par.a_b; al = par.alpha;
hR = (par.xmax - par.margin) - x - max(xd,0)^2/(2*ab);
hL = x - (par.xmin + par.margin) - max(-xd,0)^2/(2*ab);
aHi = min(aHi, -ab + al*ab*hR/max( xd,par.eps));
aLo = max(aLo,  ab - al*ab*hL/max(-xd,par.eps));
if aLo > aHi, aLo = min(aLo,aHi); aHi = aLo; end
a = min(max(a,aLo),aHi);
v = (par.M*a + par.Kem*xd)/par.Kv;               % acceleration to volts
end