function dx = dynamics(sys,x,u)

if nargin < 2
    x = zeros(sys.num_states,1);
end
if nargin < 3
    u = zeros(sys.num_inputs,1);
end

% parameters
mp = sys.mass_pendulum;
mc = sys.mass_cart;
L = sys.length_pole;
g = sys.gravity;
bp = sys.bp;

Kv = (sys.eta_g*sys.kg*sys.eta_m*sys.kt)/(sys.rmp*sys.Ra);
Kem = (sys.eta_g*(sys.kg^2)*sys.eta_m*sys.kt*sys.kb)/(sys.rmp*sys.rpp*sys.Ra);
mrot = (sys.eta_g*(sys.kg^2)*sys.Jm)/(sys.rpp*sys.rmp);


% system dynamics: dx = f(x,u)
% State order:
% x(1) = cart position
% x(2) = pendulum angle
% x(3) = cart velocity
% x(4) = pendulum angular velocity

% Determinant of the mass matrix
D = (mc + mp + mrot)*(mp*L^2/3) ...
    - (mp*L/2)^2*sin(x(2))^2;

dx(1,1) = x(3);

dx(2,1) = x(4);

dx(3,1) = ( ...
      (mp*L^2/3)*(Kv*u - Kem*x(3) - (mp*L/2)*cos(x(2))*x(4)^2) ...
    + (mp*L/2)*sin(x(2))*(bp*x(4) + (mp*g*L/2)*cos(x(2))) ...
    ) / D;

dx(4,1) = ( ...
    - (mp*L/2)*sin(x(2))*(Kv*u - Kem*x(3) - (mp*L/2)*cos(x(2))*x(4)^2) ...
    - (mc + mp + mrot)*(bp*x(4) ...
                       + (mp*g*L/2)*cos(x(2))) ...
    ) / D;

end
