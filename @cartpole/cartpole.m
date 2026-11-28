classdef cartpole
    % The cartpole is a 4-dimensional nonlinear system with state
    % [ x; dx; theta; dtheta ]
    % where x is the position of the cart and theta is the angle of the pole
    
    properties
        num_states      % number of states
        num_inputs      % number of inputs
        mass_pendulum   % mass of the pendulum
        mass_cart       % mass of the cart
        length_pole     % length of the pole
        gravity         % acceleration due to gravity

        Ra              % armature resistance [ohm]
        eta_g           % gearbox efficiency
        eta_m           % motor efficiency
        kg              % gearbox ratio
        kt              % torque constant [N*m/A], called kt in document
        kb              % back-emf constant [V*s/rad]
        rmp             % motor pinion radius [m]
        rpp             % Position radius
        Jm              % motor rotor inertia [kg*m^2]
        mc              % cart mass [kg], as listed in document
        g               % gravitational acceleration [m/s^2]

        % Pendulum parameters: supply your measured/model values
        mp              % pendulum mass [kg]
        L               % full pendulum length [m]
        bp              % pivot viscous damping [N*m*s/rad]


    end
    
    methods
        
        % constructor
        function obj = cartpole()
            
            obj.num_states = 4;
            obj.num_inputs = 1;
            
            % default parameters
            obj.mass_pendulum   = 0.037;
            obj.mass_cart       = 0.057;
            obj.length_pole     = 0.6;
            obj.gravity         = 9.8;

            obj.Ra    = 2.6;          % armature resistance [ohm]
            obj.eta_g = 0.69;         % gearbox efficiency
            obj.eta_m = 0.69;         % motor efficiency
            obj.kg    = 3.71;         % gearbox ratio
            obj.kt    = 7.68e-3;      % torque constant [N*m/A], called kt in document
            obj.kb    = 7.68e-3;      % back-emf constant [V*s/rad]
            obj.rmp   = 6.35e-3;      % motor pinion radius [m]
            obj.rpp   = 0.01483;       % position radius
            obj.Jm    = 4.0e-6;       % motor rotor inertia [kg*m^2]
            obj.mc    = 0.057;        % cart mass [kg], as listed in document
            obj.bp = 0;               % pivot viscous damping [N*m*s/rad]
        end
    end
end