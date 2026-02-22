function HodgkinHuxley_V2
clear; clc; close all;


Vrest = -65;
dt = 0.01;

C = 1;

E_Na = 50;
E_K = -77;
E_L = -54.4;

gNa = 120;
gK  = 36;
gL  = 0.3;

mods.gNa_scale = 1.0;     % change for modifications
mods.gK_scale  = 0.5;    % example: 0.50 is K reduced 50%

stimStep.type = "step";
stimStep.totalTime = 70;
stimStep.t_on = 10;
stimStep.t_off = 60;
stimStep.Iamp = 10;      

stimPulse.type = "pulse";
stimPulse.totalTime = 70;
stimPulse.t_on = 10;
stimPulse.width = 0.7;    
stimPulse.Iamp = 25;     

stimRamp.type = "ramp";
stimRamp.totalTime = 70;
stimRamp.t_on = 10;
stimRamp.t_off = 60;
stimRamp.Iamp = 14;       % ramp often needs a bit more than step

stimList = {stimStep, stimPulse, stimRamp};

for s = 1:numel(stimList)
    stim = stimList{s};

    t = 0:dt:stim.totalTime;
    I = make_current(t, stim);

    base.gNa = gNa; base.gK = gK; base.gL = gL;
    base.ENa = E_Na; base.EK = E_K; base.EL = E_L;
    base.C = C; base.Vrest = Vrest; base.dt = dt;

    outCtrl = hh_sim(base, t, I, 1.0, 1.0);
    outMod  = hh_sim(base, t, I, mods.gNa_scale, mods.gK_scale);

    plot_compare(t, I, outCtrl, outMod, stim, mods);

    plot_details(t, I, outCtrl, stim, "Control");

    if s == 1
        plot_gating(t, outCtrl, stim, "Control gating (step preset)");
    end
end

% Long firing rate block (700 ms, inject 100-600 ms)
stimLong.type = "step";
stimLong.totalTime = 700;
stimLong.t_on = 100;
stimLong.t_off = 600;
stimLong.Iamp = 10;

tL = 0:dt:stimLong.totalTime;
IL = make_current(tL, stimLong);

outLong = hh_sim(struct('gNa',gNa,'gK',gK,'gL',gL,'ENa',E_Na,'EK',E_K,'EL',E_L,'C',C,'Vrest',Vrest,'dt',dt), ...
                tL, IL, 1.0, 1.0);

spikeTimes = detect_spikes_ms(tL, outLong.V, 0, 2);
nsp = sum(spikeTimes >= stimLong.t_on & spikeTimes <= stimLong.t_off);
rateHz = nsp / ((stimLong.t_off - stimLong.t_on)/1000);

fprintf('Firing rate (%.0f to %.0f ms): %.2f Hz (%d spikes)\n', stimLong.t_on, stimLong.t_off, rateHz, nsp);

figure('Name','Long step firing rate');
tiledlayout(2,1);
nexttile;
plot(tL, outLong.V, 'LineWidth', 1.5);
grid on; xlabel('Time (ms)'); ylabel('V (mV)');
title(sprintf('Long step response, rate = %.2f Hz', rateHz));
nexttile;
plot(tL, IL, 'LineWidth', 1.5);
grid on; xlabel('Time (ms)'); ylabel('I (uA/cm^2)');
title('Input current (100-600 ms)');

% Equilibrium curves x_inf(V)
voltage = -100:0.1:50;
mInf = zeros(size(voltage));
hInf = zeros(size(voltage));
nInf = zeros(size(voltage));
for k = 1:numel(voltage)
    [aM,bM,aH,bH,aN,bN] = rates(voltage(k));
    mInf(k) = aM/(aM+bM);
    hInf(k) = aH/(aH+bH);
    nInf(k) = aN/(aN+bN);
end

figure('Name','Equilibrium functions');
plot(voltage, mInf, voltage, nInf, voltage, hInf, 'LineWidth', 2);
grid on;
xlabel('Voltage (mV)'); ylabel('x_\infty(V)');
title('Equilibrium functions');
legend('m_\infty','n_\infty','h_\infty','Location','best');

end

function out = hh_sim(p, t, I, gNa_scale, gK_scale)
N = numel(t);
dt = p.dt;

V = zeros(1,N);
m = zeros(1,N);
h = zeros(1,N);
n = zeros(1,N);

V(1) = p.Vrest;
[m(1), h(1), n(1)] = init_gates(V(1));

gNa_t = zeros(1,N);
gK_t  = zeros(1,N);

for i = 1:N-1
    gNa_t(i) = (p.gNa * gNa_scale) * (m(i)^3) * h(i);
    gK_t(i)  = (p.gK  * gK_scale)  * (n(i)^4);

    INa = gNa_t(i) * (V(i) - p.ENa);
    IK  = gK_t(i)  * (V(i) - p.EK);
    IL  = p.gL     * (V(i) - p.EL);

    V(i+1) = V(i) + dt*(I(i) - (INa + IK + IL))/p.C;

    [aM,bM,aH,bH,aN,bN] = rates(V(i));

    m(i+1) = clamp01(m(i) + dt*(aM*(1-m(i)) - bM*m(i)));
    h(i+1) = clamp01(h(i) + dt*(aH*(1-h(i)) - bH*h(i)));
    n(i+1) = clamp01(n(i) + dt*(aN*(1-n(i)) - bN*n(i)));
end

gNa_t(end) = (p.gNa * gNa_scale) * (m(end)^3) * h(end);
gK_t(end)  = (p.gK  * gK_scale)  * (n(end)^4);

out.V = V;
out.m = m; out.h = h; out.n = n;
out.gNa = gNa_t;
out.gK  = gK_t;
end

function I = make_current(t, stim)
I = zeros(1, numel(t));
switch stim.type
    case "step"
        I(t >= stim.t_on & t <= stim.t_off) = stim.Iamp;

    case "pulse"
        t_off = stim.t_on + stim.width;
        I(t >= stim.t_on & t <= t_off) = stim.Iamp;

    case "ramp"
        mask = (t >= stim.t_on & t <= stim.t_off);
        frac = (t(mask) - stim.t_on) / max(eps, (stim.t_off - stim.t_on));
        I(mask) = stim.Iamp * frac;

    otherwise
        error('Unknown stim.type');
end
end

function plot_compare(t, I, ctrl, mod, stim, mods)
figure('Name', sprintf('Control vs Modified: %s', stim.type));
tiledlayout(2,1);

nexttile;
plot(t, ctrl.V, 'LineWidth', 2); hold on;
plot(t, mod.V,  'LineWidth', 2);
grid on;
xlabel('Time (ms)'); ylabel('V (mV)');
title(sprintf('%s input | gNa scale %.2f, gK scale %.2f', stim.type, mods.gNa_scale, mods.gK_scale));
legend('Control','Modified','Location','best');

nexttile;
plot(t, I, 'LineWidth', 2);
grid on;
xlabel('Time (ms)'); ylabel('I (uA/cm^2)');
title('Stimulus current');
end

function plot_details(t, I, out, stim, tag)
figure('Name', sprintf('Details: %s (%s)', stim.type, tag));
tiledlayout(3,1);

nexttile;
plot(t, out.V, 'LineWidth', 2);
grid on; xlabel('Time (ms)'); ylabel('V (mV)');
title(sprintf('%s: membrane potential', stim.type));

nexttile;
plot(t, I, 'LineWidth', 2);
grid on; xlabel('Time (ms)'); ylabel('I (uA/cm^2)');
title('Input current');

nexttile;
plot(t, out.gNa, 'LineWidth', 2); hold on;
plot(t, out.gK,  'LineWidth', 2);
grid on; xlabel('Time (ms)'); ylabel('Conductance (mS/cm^2)');
title('gNa(t) and gK(t)');
legend('gNa','gK','Location','best');
end

function plot_gating(t, out, stim, ttl)
figure('Name', ttl);
plot(t, out.m, 'LineWidth', 2); hold on;
plot(t, out.h, 'LineWidth', 2);
plot(t, out.n, 'LineWidth', 2);
grid on;
xlabel('Time (ms)'); ylabel('Probability');
title(sprintf('%s | %s', ttl, stim.type));
legend('m','h','n','Location','best');
end

function [m0, h0, n0] = init_gates(V)
[aM,bM,aH,bH,aN,bN] = rates(V);
m0 = aM/(aM+bM);
h0 = aH/(aH+bH);
n0 = aN/(aN+bN);
end

function [aM,bM,aH,bH,aN,bN] = rates(V)
aM = 0.1 * vtrap(V + 40, 10);
bM = 4.0 * exp(-(V + 65)/18);

aH = 0.07 * exp(-(V + 65)/20);
bH = 1.0 / (1.0 + exp(-(V + 35)/10));

aN = 0.01 * vtrap(V + 55, 10);
bN = 0.125 * exp(-(V + 65)/80);
end

function y = vtrap(x, yscale)
den = 1 - exp(-x/yscale);
if abs(den) < 1e-9
    y = yscale;
else
    y = x / den;
end
end

function x = clamp01(x)
x = min(1, max(0, x));
end

function spikes = detect_spikes_ms(t, V, thresh, refrac_ms)
above = V >= thresh;
idx = find(diff(above) == 1) + 1;
if isempty(idx)
    spikes = [];
    return;
end
raw = t(idx);
spikes = raw(1);
for k = 2:numel(raw)
    if raw(k) - spikes(end) >= refrac_ms
        spikes(end+1) = raw(k); 
    end
end
end
