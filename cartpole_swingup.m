% CARTPOLE_SWINGUP  Energy-based swing-up on a 0.9 m track, +/-6 V, then LQR catch.
% State order (as in dynamics.m): z = [x; theta; xdot; thetadot]
% theta = 0: pole horizontal-left, theta = pi/2: upright, theta = -pi/2: hanging.
% NOTE: this script was written to mirror a Python verification and has not been
% run in MATLAB by its author.

sys = cartpole();
par = swingup_params(sys);                 % xmin=0, xmax=0.9, margin 0.02, Vmax=6
fprintf('a_cap = %.2f m/s^2 (n = %.2f), a_b = %.2f m/s^2\n', par.a_cap, par.n, par.a_b);

% ---- LQR catch gain at the upright point, cart at track centre ------------
zt = [par.xc; pi/2; 0; 0];
A = zeros(4);  e = 1e-6;
for i = 1:4
    dz = zeros(4,1);  dz(i) = e;
    A(:,i) = (dynamics(sys, zt+dz, 0) - dynamics(sys, zt-dz, 0))/(2*e);
end
B = (dynamics(sys, zt, e) - dynamics(sys, zt, -e))/(2*e);
K = lqr(A, B, diag([10 100 1 1]), 1);

% ---- simulate: hanging start, cart at centre -------------------------------
z0 = [par.xc; -pi/2; 0; 0];
[t, Z, V, Acmd, mode] = swingup_simulate(sys, z0, 10, 1e-3, par, K, zt);

% ---- report ---------------------------------------------------------------
iH = find(mode, 1);                        % hand-off sample
fprintf('hand-off at t = %.2f s\n', t(iH));
fprintf('cart x range, swing-up phase : [%.3f, %.3f] m\n', min(Z(1:iH,1)), max(Z(1:iH,1)));
fprintf('cart x range, whole run      : [%.3f, %.3f] m\n', min(Z(:,1)), max(Z(:,1)));
fprintf('max |V| = %.2f V\n', max(abs(V)));

h = sys.mass_pendulum*sys.length_pole/2;  J = sys.mass_pendulum*sys.length_pole^2/3;
En = (0.5*J*Z(:,4).^2 + h*sys.gravity*(sin(Z(:,2)) - 1))/(h*sys.gravity);

figure;
subplot(4,1,1); plot(t, rad2deg(Z(:,2))); ylabel('\theta [deg]'); grid on
subplot(4,1,2); plot(t, En);              ylabel('E/(mgl)');      grid on
subplot(4,1,3); plot(t, Z(:,1)); hold on; yline(par.xmin,'r'); yline(par.xmax,'r'); ylabel('x [m]'); grid on
subplot(4,1,4); plot(t, V); hold on; yline(par.Vmax,'r'); yline(-par.Vmax,'r'); ylabel('V [V]'); xlabel('t [s]'); grid on
