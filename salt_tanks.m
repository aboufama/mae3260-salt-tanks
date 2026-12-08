%% After the Salt Stops - MAE 3260 Final Group Work
%  Salt transport through two mixing tanks in series vs. one large tank.
%  Andre Boufama (ab3233)
%
%  Requires the Control System Toolbox (tf, ss, lsim, step, bode).
%  Running this file prints the results table and writes fig2 ... fig8 as
%  PNG files into the folder "figures" next to this script.

clear; clc; close all;

%% Parameters
q    = 2;          % flow rate through the plant, L/min
Cin  = 1;          % inlet salt concentration during the pulse, g/L
Tp   = 5;          % pulse duration, min
V1   = 10;         % tank 1 volume (layout A), L
V2   = 10;         % tank 2 volume (layout A), L
Vs   = 20;         % single tank volume (layout B), L
tau  = V1/q;       % time constant of each 10 L tank, min  (= 5)
tauS = Vs/q;       % time constant of the 20 L tank, min   (= 10)

outDir = fullfile(fileparts(mfilename('fullpath')), 'figures');
if ~exist(outDir, 'dir'); mkdir(outDir); end

% MATLAB default colour order and default axes style
co = lines(7);
blue = co(1,:); orange = co(2,:); yellow = co(3,:); purple = co(4,:); green = co(5,:);
set(groot, 'defaultLineLineWidth', 1, 'defaultAxesBox', 'on', ...
           'defaultAxesXGrid', 'on', 'defaultAxesYGrid', 'on');

%% Models
s  = tf('s');
G1 = 1/(tau*s + 1);            % one 10 L tank
GA = G1*G1;                    % layout A: C2(s)/Cin(s) = 1/(tau*s+1)^2
GB = 1/(tauS*s + 1);           % layout B: C(s)/Cin(s)  = 1/(tauS*s+1)

% State-space model of layout A, x = [c1; c2], outputs = both states
A   = [-1/tau, 0; 1/tau, -1/tau];
B   = [1/tau; 0];
sysA = ss(A, B, eye(2), zeros(2,1));

fprintf('Layout A poles (1/min): %s\n', mat2str(pole(GA).', 4));
fprintf('Layout B pole  (1/min): %s\n', mat2str(pole(GB).', 4));
fprintf('DC gains: A = %.3f, B = %.3f\n\n', dcgain(GA), dcgain(GB));

%% Pulse input and simulation
dt = 0.001;
t  = (0:dt:60).';
u  = Cin*(t < Tp);                         % 1 g/L for 0 <= t < 5 min

xA = lsim(sysA, u, t, [0; 0], 'zoh');      % columns: c1, c2
c1 = xA(:,1);  c2 = xA(:,2);
cB = lsim(GB, u, t, 'zoh');

% Closed-form solutions (pulse = step - delayed step)
stepA = @(tt) (tt > 0).*(1 - (1 + max(tt,0)/tau).*exp(-max(tt,0)/tau));
stepB = @(tt) (tt > 0).*(1 - exp(-max(tt,0)/tauS));
c2_exact = Cin*(stepA(t) - stepA(t - Tp));
cB_exact = Cin*(stepB(t) - stepB(t - Tp));

% Independent numerical check with ode45
opts = odeset('RelTol', 1e-9, 'AbsTol', 1e-11, 'MaxStep', 0.05);
[~, xo] = ode45(@(tt, x) A*x + B*Cin*(tt < Tp), t, [0; 0], opts);

%% Peaks
[cpkA, iA] = max(c2);   tpkA = t(iA);
[cpkB, iB] = max(cB);   tpkB = t(iB);
tpkA_exact = Tp*exp(Tp/tau)/(exp(Tp/tau) - 1);     % from dc2/dt = 0
c2_end     = interp1(t, c2, Tp);                    % outlet when the pulse ends
iBack      = find(t > tpkA & c2 <= c2_end, 1);      % falls back to that value

%% Salt accounting (g)
mIn      = q*Cin*min(t, Tp);
outA     = q*cumtrapz(t, c2);      storedA = V1*c1 + V2*c2;
outB     = q*cumtrapz(t, cB);      storedB = Vs*cB;

%% Results table
fprintf('%-46s %12s %12s\n', 'Quantity', 'Two 10 L', 'One 20 L');
fprintf('%-46s %12.3f %12.3f\n', 'Outlet when pulse ends, t = 5 min (g/L)', c2_end, interp1(t, cB, Tp));
fprintf('%-46s %12.3f %12.3f\n', 'Peak outlet concentration (g/L)', cpkA, cpkB);
fprintf('%-46s %12.2f %12.2f\n', 'Time of peak (min)', tpkA, tpkB);
fprintf('%-46s %12.2f %12.2f\n', 'Peak delay after pulse ends (min)', tpkA - Tp, tpkB - Tp);
fprintf('%-46s %12.1f %12.1f\n', 'Rise after pulse ends (%)', 100*(cpkA/c2_end - 1), 0);
fprintf('%-46s %12.2f %12.2f\n', 'Salt discharged by t = 5 min (g)', interp1(t, outA, Tp), interp1(t, outB, Tp));
fprintf('%-46s %12.2f %12.2f\n', 'Time to fall below 0.05 g/L (min)', ...
        t(find(t > tpkA & c2 < 0.05, 1)), t(find(t > tpkB & cB < 0.05, 1)));
fprintf('\nClosed-form peak time, layout A: %.4f min\n', tpkA_exact);
fprintf('Outlet back down to its pulse-end value at t = %.2f min\n', t(iBack));
fprintf('Max |lsim - closed form|:  A = %.2e, B = %.2e g/L\n', max(abs(c2 - c2_exact)), max(abs(cB - cB_exact)));
fprintf('Max |ode45 - closed form|: A = %.2e g/L\n', max(abs(xo(:,2) - c2_exact)));
fprintf('Max salt balance error:    A = %.2e, B = %.2e g\n', ...
        max(abs(outA + storedA - mIn)), max(abs(outB + storedB - mIn)));

%% Fig. 2 - inlet and both outlets, peaks labeled
f = newfig(6.5, 3.6); hold on;
plot([0 0 Tp Tp 40], [0 Cin Cin 0 0], 'k:');
plot(t, cB, '--', 'Color', orange);
plot(t, c2, '-',  'Color', blue);
plot(tpkB, cpkB, 'o', 'Color', orange);
plot(tpkA, cpkA, 'o', 'Color', blue);
text(tpkB + 1.5, cpkB + 0.12, sprintf('Peak: %.3f g/L\nat t = %.2f min', cpkB, tpkB));
text(tpkA + 4.0, cpkA + 0.06, sprintf('Peak: %.3f g/L\nat t = %.2f min', cpkA, tpkA));
xlim([0 40]); ylim([0 1.12]);
xlabel('Time (min)'); ylabel('Salt concentration (g/L)');
legend({'Inlet c_{in}', 'Outlet, one 20 L tank', 'Outlet, two 10 L tanks in series'}, ...
       'Location', 'northeast');
savefig_png(f, outDir, 'fig2_pulse_response.png');

%% Fig. 3 - inside the two-tank layout
f = newfig(6.5, 3.3); hold on;
plot(t, c1, '-.', 'Color', purple);
plot(t, c2, '-',  'Color', blue);
xline(Tp, 'k:'); xline(tpkA, 'k:');
plot(tpkA, cpkA, 'ko');
plot(Tp, c2_end, 's', 'Color', blue);
text(tpkA + 3.5, cpkA + 0.14, sprintf('c_1 = c_2 = %.3f g/L at t = %.2f min\n(outlet peak)', cpkA, tpkA));
text(Tp + 0.7, 0.13, sprintf('outlet when pulse\nends: %.3f g/L', c2_end));
xlim([0 30]); ylim([0 0.76]);
xlabel('Time (min)'); ylabel('Salt concentration (g/L)');
legend({'Tank 1, c_1', 'Tank 2 (outlet), c_2'}, 'Location', 'northeast');
savefig_png(f, outDir, 'fig3_two_tank_states.png');

%% Fig. 4 - salt accounting
f = newfig(6.5, 3.0);
names  = {'Two 10 L tanks in series', 'One 20 L tank'};
stored = {storedA, storedB};  out = {outA, outB};
idx = 1:round(2.5/dt):numel(t);
for k = 1:2
    subplot(1, 2, k); hold on;
    plot(t, mIn, 'k:');
    plot(t, stored{k}, '--', 'Color', purple);
    plot(t, out{k}, '-.', 'Color', green);
    plot(t(idx), stored{k}(idx) + out{k}(idx), 'ko', 'MarkerSize', 4);
    xlim([0 50]); ylim([0 11]); title(names{k}); xlabel('Time (min)');
    if k == 1; ylabel('Salt mass (g)'); end
end
legend({'Salt introduced', 'Stored in tank(s)', 'Discharged', 'Stored + discharged'}, ...
       'Location', 'east');
savefig_png(f, outDir, 'fig4_salt_balance.png');

%% Fig. 5 - step responses and superposition
[sA, ts] = step(GA, 0:0.01:40);
sB       = step(GB, 0:0.01:40);
f = newfig(6.5, 3.0);
subplot(1, 2, 1); hold on;
plot(ts, sB, '--', 'Color', orange); plot(ts, sA, '-', 'Color', blue);
plot(tauS, 1 - exp(-1), 'o', 'Color', orange);
text(tauS + 3, 0.45, '63.2% at \tau_s = 10 min');
xlim([0 40]); ylim([0 1.1]); title('Unit step response');
xlabel('Time (min)'); ylabel('Outlet concentration (g/L)');
legend({'One 20 L tank', 'Two 10 L tanks'}, 'Location', 'southeast');
subplot(1, 2, 2); hold on;
plot(t,  stepA(t),      'k--');
plot(t, -stepA(t - Tp), 'k:');
plot(t, c2, '-', 'Color', blue);
text(17, 0.68, 'step at t = 0'); text(17, -0.55, '-step at t = 5 min'); text(13, 0.34, 'sum = pulse response');
xlim([0 40]); ylim([-1.1 1.1]); title('Pulse = step - delayed step');
xlabel('Time (min)'); ylabel('Outlet concentration (g/L)');
savefig_png(f, outDir, 'fig5_step_superposition.png');

%% Fig. 6 - Bode plots
w = logspace(-3, log10(20), 800);
[mA, pA] = bode(GA, w);  mA = squeeze(mA);  pA = squeeze(pA);
[mB, pB] = bode(GB, w);  mB = squeeze(mB);  pB = squeeze(pB);
wEq = sqrt((tauS^2 - 2*tau^2)/tau^4);              % |GA| = |GB|
f = newfig(6.5, 4.4);
subplot(2, 1, 1);
semilogx(w, 20*log10(mB), '--', 'Color', orange); hold on;
semilogx(w, 20*log10(mA), '-',  'Color', blue);
semilogx(wEq, -10*log10(1 + (wEq*tauS)^2), 'ko');
text(wEq*1.3, -4, sprintf('equal gain at %.3f rad/min', wEq));
ylim([-60 5]); xlim([1e-3 20]); ylabel('Magnitude (dB)'); grid on; title('Bode Diagram');
legend({'One 20 L tank: 1/(10s + 1)', 'Two 10 L tanks: 1/(5s + 1)^2'}, 'Location', 'southwest');
subplot(2, 1, 2);
semilogx(w, pB, '--', 'Color', orange); hold on;
semilogx(w, pA, '-',  'Color', blue);
ylim([-190 5]); xlim([1e-3 20]); yticks(-180:45:0); grid on;
xlabel('Frequency (rad/min)'); ylabel('Phase (deg)');
savefig_png(f, outDir, 'fig6_bode.png');
fprintf('Equal-gain frequency: %.4f rad/min (%.2f dB)\n', wEq, -10*log10(1 + (wEq*tauS)^2));

%% Fig. 7 - effect of pulse duration
Ts   = linspace(0.25, 40, 400).';
pkB  = Cin*(1 - exp(-Ts/tauS));                         % single tank peaks at pulse end
tpk  = Ts.*exp(Ts/tau)./(exp(Ts/tau) - 1);              % two-tank peak time
pkA  = Cin*(stepA(tpk) - stepA(tpk - Ts));
lagA = tpk - Ts;                                        % = Ts./(exp(Ts/tau) - 1)
iEq  = find(pkA >= pkB & Ts > 1, 1);
f = newfig(6.5, 3.0);
subplot(1, 2, 1); hold on;
plot(Ts, pkB, '--', 'Color', orange); plot(Ts, pkA, '-', 'Color', blue);
xline(Tp, 'k:');
plot(Ts(iEq), pkA(iEq), 'ko');
text(Ts(iEq) + 6, pkA(iEq) - 0.12, sprintf('equal peaks at\n%.1f min pulse', Ts(iEq)));
xlim([0 40]); ylim([0 1.05]); title('Peak outlet concentration');
xlabel('Pulse duration (min)'); ylabel('Peak concentration (g/L)');
legend({'One 20 L tank', 'Two 10 L tanks'}, 'Location', 'southeast');
subplot(1, 2, 2); hold on;
plot(Ts, zeros(size(Ts)), '--', 'Color', orange); plot(Ts, lagA, '-', 'Color', blue);
xline(Tp, 'k:');
plot(Tp, tpkA_exact - Tp, 'o', 'Color', blue);
text(Tp + 3, tpkA_exact - Tp + 0.6, sprintf('%.2f min', tpkA_exact - Tp));
xlim([0 40]); ylim([-0.3 5.3]); title('Peak delay after the pulse ends');
xlabel('Pulse duration (min)'); ylabel('Delay (min)');
savefig_png(f, outDir, 'fig7_pulse_duration.png');
fprintf('Peaks are equal for a pulse of about %.2f min\n', Ts(iEq));

%% Fig. 8 - N equal tanks in series, 20 L total
Ns   = [1 2 3 5 10];
cols = {orange, blue, yellow, purple, green};
f = newfig(6.5, 3.3); hold on; leg = cell(size(Ns)); h = gobjects(size(Ns));
for k = 1:numel(Ns)
    N  = Ns(k);
    GN = 1/((Vs/N/q)*s + 1)^N;
    yN = lsim(GN, u, t, 'zoh');
    [pk, ik] = max(yN);
    ls = '-'; if N == 1; ls = '--'; end
    h(k) = plot(t, yN, ls, 'Color', cols{k});
    plot(t(ik), pk, 'o', 'Color', cols{k});
    leg{k} = sprintf('N = %d: peak %.3f g/L at %.1f min', N, pk, t(ik));
    fprintf('N = %2d tanks: peak %.3f g/L at t = %.2f min\n', N, pk, t(ik));
end
xlim([0 40]); ylim([0 0.75]);
xlabel('Time (min)'); ylabel('Outlet concentration (g/L)');
lg = legend(h, leg, 'Location', 'northeast');
title(lg, 'Equal tanks in series (20 L total)');
savefig_png(f, outDir, 'fig8_n_tanks.png');

%% Local functions
function f = newfig(wIn, hIn)
    f = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 wIn hIn]);
end

function savefig_png(f, outDir, name)
    exportgraphics(f, fullfile(outDir, name), 'Resolution', 300);
end
