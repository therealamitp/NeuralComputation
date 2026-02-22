%https://docs.google.com/document/d/14J8tHuBT0bRWUaT9TBEqcga4S90knCHZ80vo1RcHLR0/edit?tab=t.htclofv6k7ke
function HodgkinHuxley
    %% Parameters
    Vrest = -65; % Resting potential (mV), can change to -65
    dt = 0.01; % ms
    totalTime = 70; % ms
    tstart = 10;
    tstop = 60;
    C = 1; % uF/cm^2

    % Reversal potentials (V)
    E_Na = 0.050;
    E_K = -0.077;
    E_Leak = -0.0544;

    % Maximal conductances (S/cm^2)
    g_Na = 1200;
    g_K = 360;
    g_Leak = 3;

    % Time vector
    t = 0:dt:totalTime;

    %% Input current
    I_current = zeros(1,length(t));
    I_current(tstart/dt:tstop/dt) = 2; % Step input at 10-60 ms

   

    %% To test conductance differences
    V1(1) = Vrest; %Control
    V2(1) = Vrest; %Modified

    [alphaM1, betaM1] = m_equations(V1(1), Vrest);
    [alphaN1, betaN1] = n_equations(V1(1), Vrest);
    [alphaH1, betaH1] = h_equations(V1(1), Vrest);
    m1(1) = alphaM1 / (alphaM1 + betaM1);
    n1(1) = alphaN1 / (alphaN1 + betaN1);
    h1(1) = alphaH1 / (alphaH1 + betaH1);

    [alphaM2, betaM2] = m_equations(V2(1), Vrest);
    [alphaN2, betaN2] = n_equations(V2(1), Vrest);
    [alphaH2, betaH2] = h_equations(V2(1), Vrest);
    m2(1) = alphaM2 / (alphaM2 + betaM2);
    n2(1) = alphaN2 / (alphaN2 + betaN2);
    h2(1) = alphaH2 / (alphaH2 + betaH2);
    
    for i = 1:length(t) %Control
        [alphaM1, betaM1] = m_equations(V1(i), Vrest);
        [alphaN1, betaN1] = n_equations(V1(i), Vrest);
        [alphaH1, betaH1] = h_equations(V1(i), Vrest);

        conductance_Na(i) = (g_Na/10) * m1(i)^3 * h1(i);
        conductance_K(i) = (g_K/10) * n1(i)^4;

        I_Na(i) = conductance_Na(i) * (V1(i) - (E_Na*1000));
        I_K(i) = conductance_K(i) * (V1(i) - (E_K*1000));
        I_Leak(i) = (g_Leak/10) * (V1(i) - (E_Leak*1000));

        % Update membrane potential
        V1(i+1) = V1(i) + dt*(I_current(i) - (I_Na(i) + I_K(i) + I_Leak(i)))/C;

        % Update gating variables
        m1(i+1) = m1(i) + dt*(alphaM1*(1-m1(i)) - betaM1*m1(i));
        n1(i+1) = n1(i) + dt*(alphaN1*(1-n1(i)) - betaN1*n1(i));
        h1(i+1) = h1(i) + dt*(alphaH1*(1-h1(i)) - betaH1*h1(i));
    end

    for j = 1:length(t) %Modified
        [alphaM2, betaM2] = m_equations(V2(j), Vrest);
        [alphaN2, betaN2] = n_equations(V2(j), Vrest);
        [alphaH2, betaH2] = h_equations(V2(j), Vrest);

        conductance_Na(j) = (g_Na/10) * m2(j)^3 * h2(j);
        conductance_K(j) = 0.5*(g_K/10) * n2(j)^4;

        I_Na(j) = conductance_Na(j) * (V2(j) - (E_Na*1000));
        I_K(j) = conductance_K(j) * (V2(j) - (E_K*1000));
        I_Leak(j) = (g_Leak/10) * (V2(j) - (E_Leak*1000));

        % Update membrane potential
        V2(j+1) = V2(j) + dt*(I_current(j) - (I_Na(j) + I_K(j) + I_Leak(j)))/C;

        % Update gating variables
        m2(j+1) = m2(j) + dt*(alphaM2*(1-m2(j)) - betaM2*m2(j));
        n2(j+1) = n2(j) + dt*(alphaN2*(1-n2(j)) - betaN2*n2(j));
        h2(j+1) = h2(j) + dt*(alphaH2*(1-h2(j)) - betaH2*h2(j));
    end

    V1 = V1(1:end-1);
    V2 = V2(1:end-1);
    
    startIndex = 1;
    figure('Name', 'Membrane Potentials')
    plot(t(startIndex:end),V1(startIndex:end), 'r', 'LineWidth', 2)
    hold on;
    plot(t(startIndex:end), V2(startIndex:end), 'b', 'LineWidth', 2)
    xlabel('Time (ms)')
    ylabel('Voltage (mV)')
    legend('Control','Modified');
    title('Action Potentials')
    











    %% Initialize variables
    V(1) = Vrest;

    % Initial gating variables
    [alphaM, betaM] = m_equations(V(1), Vrest);
    [alphaN, betaN] = n_equations(V(1), Vrest);
    [alphaH, betaH] = h_equations(V(1), Vrest);
    m(1) = alphaM / (alphaM + betaM);
    n(1) = alphaN / (alphaN + betaN);
    h(1) = alphaH / (alphaH + betaH);

    %% Simulation loop
    for i = 1:length(t)
        [alphaM, betaM] = m_equations(V(i), Vrest);
        [alphaN, betaN] = n_equations(V(i), Vrest);
        [alphaH, betaH] = h_equations(V(i), Vrest);

        conductance_Na(i) = g_Na * m(i)^3 * h(i);
        conductance_K(i) = (g_K/10) * n(i)^4;

        I_Na(i) = conductance_Na(i) * (V(i) - (E_Na*1000));
        I_K(i) = conductance_K(i) * (V(i) - (E_K*1000));
        I_Leak(i) = (g_Leak/10) * (V(i) - (E_Leak*1000));

        % Update membrane potential
        V(i+1) = V(i) + dt*(I_current(i) - (I_Na(i) + I_K(i) + I_Leak(i)))/C;

        % Update gating variables
        m(i+1) = m(i) + dt*(alphaM*(1-m(i)) - betaM*m(i));
        n(i+1) = n(i) + dt*(alphaN*(1-n(i)) - betaN*n(i));
        h(i+1) = h(i) + dt*(alphaH*(1-h(i)) - betaH*h(i));
    end

    %% Trim V to match t length
    V = V(1:end-1);

    %% Plotting
    
    startIndex = 1; % Plot from 1-15 ms
    figure('Name','Hodgkin-Huxley Simulation','NumberTitle','off');
    plot(t(startIndex:end), V(startIndex:end), 'r', 'LineWidth', 2);
    hold on
    plot(t(startIndex:end), conductance_Na(startIndex:end), 'b', 'LineWidth', 2);
    plot(t(startIndex:end), conductance_K(startIndex:end), 'g', 'LineWidth', 2);
    hold off
    legend('Action Potential (V)','Na^+ Conductance','K^+ Conductance');
    xlabel('Time (ms)');
    ylabel('Voltage (mV) / Conductance (mS/cm^2)');
    title('Hodgkin-Huxley Action Potential and Ion Conductances');
    grid on
    drawnow; % ensure figure renders
    

    m = m(1:end-1);
    n = n(1:end-1);
    h = h(1:end-1);
    startIndex = 1;
    figure('Name', 'Gating Parameters');
    plot(t(startIndex:end), m(startIndex:end), 'r', 'LineWidth', 2);
    hold on
    plot(t(startIndex:end), n(startIndex:end), 'b', 'LineWidth', 2);
    plot(t(startIndex:end), h(startIndex:end), 'g', 'LineWidth', 2);
    hold off
    legend('m', 'n', 'h');
    xlabel('Time (ms)');
    ylabel('');
    title('Gating Parameters');
    grid on
    drawnow;
    
    figure('Name', 'Membrane Potential vs input')
    subplot(2,1,1)
    plot(t(startIndex:end),V(startIndex:end), 'LineWidth', 2)
    xlabel('Time (ms)')
    ylabel('Voltage (mV)')
    title('Action Potential')
    subplot(2,1,2)
    plot(t(startIndex:end),I_current(startIndex:end), 'r', 'LineWidth', 2)
    xlabel('Time (ms)')
    ylabel('Voltage (mV)')
    title('Input') 

    R = 1; 
    tau = 1; 
    ILif = 3; 
    dtLif = 0.1;
    tLif = 0:dtLif:5;
    vEuler = zeros(size(tLif));
    vEuler(1) = 0;
    for i = 2:length(tLif)
        dv = (R*ILif - vEuler(i-1))/tau;
        vEuler(i) = vEuler(i-1) + dv*dtLif;
    end
    vAnalytic = R*ILif*(1 - exp(-tLif / tau));

    figure('Name','Euler vs LIF','NumberTitle','off');
    plot(tLif, vAnalytic, 'b+','MarkerSize',8,'LineStyle','none');
    hold on
    plot(tLif, vEuler, 'ro','MarkerSize',6,'LineStyle','none');
    legend("Integrated Function","Euler's Method",'Location','southeast');
    xlabel('Time (ms)');
    ylabel('mV');
    title("Comparison between Euler's Method and the Integrated LIF Function");
    grid('on');

    figure('Name','Hodgkin-Huxley Simulation','NumberTitle','off');
    plot(t(startIndex:end), V(startIndex:end), 'r', 'LineWidth', 2);
    hold on
    plot(t(startIndex:end), conductance_Na(startIndex:end), 'b', 'LineWidth', 2);
    plot(t(startIndex:end), conductance_K(startIndex:end), 'g', 'LineWidth', 2);
    hold off
    legend('Action Potential (V)','Na^+ Conductance','K^+ Conductance');
    xlabel('Time (ms)');
    ylabel('Voltage (mV) / Conductance (mS/cm^2)');
    title('Hodgkin-Huxley Action Potential and Ion Conductances');
    grid on

    

    figure('Name', 'Equilibrium Function');
    plot(voltage, xm, voltage, xn, voltage, xh, 'LineWidth', 2);
    legend('m', 'n', 'h');
    title('Equilibrium Function');
    xlabel('mV');
    ylabel('x(u)');

    drawnow; % ensure figure renders
end

%% Gating variable functions
function [alpha_m, beta_m] = m_equations(V, Vrest)
    alpha_m = (2.5-0.1*(V-Vrest)) / (exp(2.5-0.1*(V-Vrest)) - 1);
    beta_m = 4*exp((Vrest-V)/18);
end

function [alpha_n, beta_n] = n_equations(V, Vrest)
    alpha_n = (0.1-0.01*(V-Vrest)) / (exp(1-0.1*(V-Vrest)) - 1);
    beta_n = 0.125*exp((Vrest-V)/80);
end

function [alpha_h, beta_h] = h_equations(V, Vrest)
    alpha_h = 0.07*exp((Vrest-V)/20);
    beta_h = 1/(1+exp(3-0.1*(V-Vrest)));
end

%{
figure('Name', 'Gating Parameters')
plot(t(45/dt:end), m(45/dt:end-1), 'r', t(45/dt:end), n(45/dt:end-1), 'b', t(45/dt:end), h(45/dt:end-1), 'g', 'LineWidth', 2);
legend('m', 'n', 'h')
xlabel('Time (ms)')
ylabel('')
title('Gating Parameters')

figure('Name', 'Membrane Potential vs input')
subplot(2,1,1)
plot(t(45/dt:end),V(45/dt:end-1), 'LineWidth', 2)
xlabel('Time (ms)')
ylabel('Voltage (mV)')
title('Action Potential')
subplot(2,1,2)
plot(t(45/dt:end),I_current(45/dt:end), 'r', 'LineWidth', 2)
xlabel('Time (ms)')
ylabel('Voltage (mV)')
title('Input') 
}