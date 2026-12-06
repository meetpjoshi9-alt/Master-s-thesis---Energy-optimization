# Sensitivity forecast analysis
% === sensitivity_forecast_analysis.m (linked ID noise) ===
clear; clc; rng(42);
fprintf('\n=== Forecast Error Sensitivity Analysis ===\n');

sigmas  = [0 0.1 0.2 0.3 0.4 0.5 0.6];   % relative RES uncertainty levels
N_scn   = 50;                             % scenario count (balance speed vs stability)
MIPGAP  = 1e-3;                           % Gurobi tolerance
VERBOSE = 0;                              % solver log level

profits  = zeros(size(sigmas));
outputs  = cell(size(sigmas));

for k = 1:numel(sigmas)
    sigma = sigmas(k);
    fprintf('\n----------------------------------------------\n');
    fprintf('Running stochastic model with σ_RES_rel = %.2f ...\n', sigma);

    % Dynamic link between RES and ID uncertainty
    sigma_ID_abs = 50 * sigma / 0.4;  

    [profits(k), outputs{k}] = run_stochastic_model(sigma, N_scn, MIPGAP, VERBOSE, sigma_ID_abs);

    fprintf('-> Expected profit: %.2f €\n', profits(k));
    fprintf('-> Curtailment: %.2f MWh | Throughput: %.2f MWh | Switches E[ID]: %.2f\n', ...
        outputs{k}.curt_MWh, outputs{k}.throughput_MWh, outputs{k}.switches_ID_exp);
end

% === Plot results ===
figure('Name','Profit vs Forecast Error'); grid on; box on;
plot(sigmas, profits, '-o','LineWidth',1.8, 'MarkerSize',6);
xlabel('σ_{RES} / -');
ylabel('Π / €');

function [EP_val, out] = run_stochastic_model(sigma_RES_rel, N, MIPGAP, VERBOSE, sigma_ID_abs)


    yalmip('clear');
    fprintf('\n-- Two-stage Stochastic (Forecast-Aware) Model --\n');

    %% === Load Data ===
    DA0  = load_vec('C:\Users\ASUS\Dropbox\PC\Downloads\MATLAB_files_and_Master_thesis\MSc_Thesis_MATLAB_Code_and_Data_Meet_Joshi\Code_and_Data\Data\DA_clean.mat',  {'DA_vec','DA'});
    ID0  = load_vec('C:\Users\ASUS\Dropbox\PC\Downloads\MATLAB_files_and_Master_thesis\MSc_Thesis_MATLAB_Code_and_Data_Meet_Joshi\Code_and_Data\Data\ID_clean.mat',  {'ID_vec','ID'});
    RESf = load_vec('C:\Users\ASUS\Dropbox\PC\Downloads\MATLAB_files_and_Master_thesis\MSc_Thesis_MATLAB_Code_and_Data_Meet_Joshi\Code_and_Data\Data\RESf_clean.mat', {'RESf_vec','RESf'});
    RESa_mean = load_vec('C:\Users\ASUS\Dropbox\PC\Downloads\MATLAB_files_and_Master_thesis\MSc_Thesis_MATLAB_Code_and_Data_Meet_Joshi\Code_and_Data\Data\RESa_clean.mat',{'RESa_vec','RESa','RESa_mean'});

    T = min([numel(DA0), numel(ID0), numel(RESf), numel(RESa_mean)]);
    DA0 = DA0(1:T); ID0 = ID0(1:T); RESf = RESf(1:T); RESa_mean = RESa_mean(1:T);
    dt  = 0.25;  fprintf('Horizon: T=%d, dt=%.2fh\n', T, dt);

    %% === Parameters ===
    cap  = 10;                        % MW capacity
    RESf = RESf / max(abs(RESf)) * cap;
    eta_ch = 0.95;  eta_dis = 0.95;
    E_max  = 20;                      % MWh
    P_ch_max  = 0.2 * E_max;          % 4 MW
    P_dis_max = 0.2 * E_max;          % 4 MW
    P_mkt_max = 15;                   % MW
    E0 = 0.5 * E_max;  Ef = E0;

    gamma_t = 1e-3;                   % €/ (MW·h) degradation
    C_curt  = 300;                    % €/MWh curtailment
    P_ramp  = 1.0;                    % MW ramp
    lambda_switch = 3;                % €/switch
   
    p  = ones(N,1) / N;
    rng(42);

    % === Scenarios ===
    mu_RES = max(RESa_mean, 0);
    if max(abs(mu_RES)) > 0
        mu_RES = mu_RES / max(abs(mu_RES)) * cap;
    end
    RESa = repmat(mu_RES,1,N) .* (1 + sigma_RES_rel * randn(T,N));
    RESa = min(max(0, RESa), cap);  % limit to [0, cap]
    ID   = repmat(ID0,1,N) + sigma_ID_abs * randn(T,N);

    ops = sdpsettings('solver','gurobi','verbose',VERBOSE,'gurobi.MIPGap',MIPGAP);

    %% === Stage 1 (DA) ===
    m_DA   = sdpvar(T,1);
    P_ch1  = sdpvar(T,1);
    P_dis1 = sdpvar(T,1);
    P_curt1= sdpvar(T,1);
    E1     = sdpvar(T+1,1);
    y_ch1  = binvar(T,1);
    y_dis1 = binvar(T,1);
    z1     = binvar(T,1);

    C = [];
    C = [C, E1(1)==E0, E1(T+1)==Ef, 0<=E1; E1<=E_max];
    C = [C, 0<=P_curt1; P_curt1<=RESf, -P_mkt_max<=m_DA; m_DA<=P_mkt_max];
    C = [C, 0<=P_ch1; P_ch1<=y_ch1*P_ch_max, 0<=P_dis1; P_dis1<=y_dis1*P_dis_max, y_ch1+y_dis1<=1];

    % Ramps
    for t=2:T
        C = [C, -P_ramp <= (P_dis1(t)-P_ch1(t)) - (P_dis1(t-1)-P_ch1(t-1)); (P_dis1(t)-P_ch1(t)) - (P_dis1(t-1)-P_ch1(t-1)) <= P_ramp];
    end

    % Switches
    C = [C, z1(1)==0];
    for t=2:T
        C = [C, z1(t)>=abs((y_ch1(t)-y_dis1(t))-(y_ch1(t-1)-y_dis1(t-1)))];
    end

    % Energy balance
    for t=1:T
        C = [C, ...
            m_DA(t)==RESf(t)+P_dis1(t)-P_ch1(t)-P_curt1(t), ...
            E1(t+1)==E1(t)+eta_ch*P_ch1(t)*dt-(1/eta_dis)*P_dis1(t)*dt];
    end

    switch_penalty1 = lambda_switch * sum(z1);
    rev_DA  = dt * sum(m_DA .* DA0);
    deg_DA  = gamma_t * dt * sum(P_ch1 + P_dis1);
    curt_DA = C_curt * dt * sum(P_curt1);

    %% === Stage 2 (ID, stochastic recourse) ===
    m_ID=sdpvar(T,N); P_ch2=sdpvar(T,N); P_dis2=sdpvar(T,N);
    P_curt2=sdpvar(T,N); E2=sdpvar(T+1,N);
    y_ch2=binvar(T,N); y_dis2=binvar(T,N); z2=binvar(T,N);

    for s=1:N
        C=[C, E2(1,s)==E0, E2(T+1,s)==Ef, 0<=E2(:,s); E2(:,s)<=E_max];
        C=[C, 0<=P_curt2(:,s); P_curt2(:,s)<=RESa(:,s), -P_mkt_max<=m_ID(:,s); m_ID(:,s)<=P_mkt_max];
        C=[C, 0<=P_ch2(:,s); P_ch2(:,s)<=y_ch2(:,s)*P_ch_max, 0<=P_dis2(:,s); P_dis2(:,s)<=y_dis2(:,s)*P_dis_max, ...
              y_ch2(:,s)+y_dis2(:,s)<=1];
        for t=2:T
            C=[C, -P_ramp <= (P_dis2(t,s)-P_ch2(t,s))-(P_dis2(t-1,s)-P_ch2(t-1,s)); 
                (P_dis2(t,s)-P_ch2(t,s))-(P_dis2(t-1,s)-P_ch2(t-1,s)) <= P_ramp];
        end
        for t=1:T
            C=[C, ...
                m_DA(t)+m_ID(t,s)==RESa(t,s)+P_dis2(t,s)-P_ch2(t,s)-P_curt2(t,s), ...
                E2(t+1,s)==E2(t,s)+eta_ch*P_ch2(t,s)*dt-(1/eta_dis)*P_dis2(t,s)*dt];
        end
    end

    % Switch penalties
    for s=1:N
        C=[C, z2(1,s)==0];
        for t=2:T
            C=[C, z2(t,s)>= ((y_ch2(t,s)-y_dis2(t,s))-(y_ch2(t-1,s)-y_dis2(t-1,s)))];
        end
    end

    switch_penalty2 = lambda_switch * sum(sum(z2 .* repmat(p',T,1)));

    rev_ID  = dt * (p' * sum(m_ID .* ID, 1)');
    deg_ID  = gamma_t * dt * (p' * sum((P_ch2 + P_dis2),1)');
    curt_ID = C_curt * dt * (p' * sum(P_curt2,1)');

    profit = (rev_DA + rev_ID) - (deg_DA + deg_ID) - (curt_DA + curt_ID) ...
             - switch_penalty1 - switch_penalty2;

    %% === Solve ===
    optimize(C, -profit, ops);
    EP_val = value(profit);

    % KPIs
    Pcurt2v = value(P_curt2);
    Pch2v   = value(P_ch2);  Pdis2v = value(P_dis2);
    Pch1v   = value(P_ch1);  Pdis1v = value(P_dis1);  Pcurt1v = value(P_curt1);
    z1v     = value(z1);     z2v    = value(z2);

    out.curt_MWh       = dt * (sum(Pcurt1v) + mean(sum(Pcurt2v,1)));
    out.throughput_MWh = dt * (sum(Pch1v+Pdis1v) + mean(sum(Pch2v+Pdis2v,1)));
    out.switches_DA    = sum(z1v);
    out.switches_ID_exp= sum(mean(z2v,2));
end

%% === Loader helper ===
function v = load_vec(filepath, possible_names)
    S = load(filepath);
    fields = fieldnames(S);
    found = '';
    for k=1:numel(possible_names)
        if isfield(S, possible_names{k}), found = possible_names{k}; break; end
    end
    if isempty(found), found = fields{1}; end
    x = S.(found);
    if istable(x)
        v = table2array(x(:,end));
    elseif iscell(x)
        v = str2double(strrep(string(x),',','.'));
    else
        v = x;
    end
    v = v(:);
    v = fillmissing(v,'previous','EndValues','nearest');
    v(isnan(v)) = 0;
end
