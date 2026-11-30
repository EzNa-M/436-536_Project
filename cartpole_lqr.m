% State order used in this file:
% z = [x; xdot; theta; thetadot]
% Input: motor voltage v

%Kind of close, needs a stronger response, smaller braking term, or
%something. 

sys = cartpole();

% % Motor and cart parameters from UnderGradProject_MME436
% Ra    = sys.Ra;          % armature resistance [ohm]
% eta_g = sys.eta_g;         % gearbox efficiency
% eta_m = sys.eta_m;         % motor efficiency
% kg    = sys.kg;         % gearbox ratio
% kf    = sys.kf;      % torque constant [N*m/A], called kt in document
% kb    = sys.kb;      % back-emf constant [V*s/rad]
% rmp   = sys.rmp;      % motor pinion radius [m]
% Jm    = sys.Jm;       % motor rotor inertia [kg*m^2]
% mc    = sys.mc;        % cart mass [kg], as listed in document
% g     = -sys.gravity;         % gravitational acceleration [m/s^2]
% 
% % Pendulum parameters: supply your measured/model values
% mp = sys.mass_pendulum;            % pendulum mass [kg]
% L  = sys.length_pole;            % full pendulum length [m]
% bp = sys.bp;            % pivot viscous damping [N*m*s/rad]

% Track and voltage limits
xmin = 0;
xmax = 1;             % idealized allowable cart-position range [m]
Vmax = 6;             % voltage limits: -6 V to +6 V

% Equilibrium: cart centered, pendulum upright
xtilde = [0.1; pi/2; 0; 0];
utilde = 0;

t = 0:0.01:20;

% Initial condition: centered cart, small angular disturbance
x0 = [0; 3*pi/2; 0; 0];

syms x_lin1 x_lin2 x_lin3 x_lin4 u_lin real

x_lin = [x_lin1; x_lin2; x_lin3; x_lin4];

% Nonlinear dynamics
f = dynamics(sys, x_lin, u_lin);

% Symbolic Jacobians
A_sym = jacobian(f, x_lin);
B_sym = jacobian(f, u_lin);

% Evaluate at the operating point
vars = [x_lin; u_lin];
vals = [xtilde; utilde];

A = double(subs(A_sym, vars, vals));
B = double(subs(B_sym, vars, vals));


% Linearized model in deviation coordinates:
% delta_z_dot = A*delta_z + B*delta_v
%
% State order: [x; xdot; theta; thetadot]


% Outputs: cart position and pendulum angle
C = [1, 0, 0, 0;
     0, 1, 0, 0];

D = zeros(2,1);

% Voltage-input linear state-space model
sys_lin = ss(A, B, C, D);

% cost matrices
Q = [1 0 0 0;   % position of the cart
    0 1 0 0;    % angle of the cart
    0 0 100 0;   % velocity of the pendulum
    0 0 0 100]; % angular velocity of the pendulum
R = 100;     % force on the cart

% static state feedback using LQR
K = lqr(A,B,Q,R);

% simulate the system
x = sys.static_state_feedback(t,x0,K,xtilde,utilde);

% visualize the dynamics
sys.draw(x);