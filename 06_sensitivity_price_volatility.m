# Sensitivity Price volatility
% === sensitivity_price_volatility_v2.m ===
clear; clc; rng(42); yalmip('clear');
fprintf('\n=== Sensitivity: Intraday Price Volatility ===\n');

%% ---------- Load data ----------
DA0  = load_vec('C:\Users\ASUS\Dropbox\PC\Downloads\MATLAB_files_and_Master_thesis\MSc_Thesis_MATLAB_Code_and_Data_Meet_Joshi\Code_and_Data\Data\DA_clean.mat',  {'DA_vec','DA'});
ID0  = load_vec('C:\Users\ASUS\Dropbox\PC\Downloads\MATLAB_files_and_Master_thesis\MSc_Thesis_MATLAB_Code_and_Data_Meet_Joshi\Code_and_Data\Data\ID_clean.mat',  {'ID_vec','ID'});
RESf = load_vec('C:\Users\ASUS\Dropbox\PC\Downloads\MATLAB_files_and_Master_thesis\MSc_Thesis_MATLAB_Code_and_Data_Meet_Joshi\Code_and_Data\Data\RESf_clean.mat', {'RESf_vec','RESf'});
RESa_mean = load_vec('C:\Users\ASUS\Dropbox\PC\Downloads\MATLAB_files_and_Master_thesis\MSc_Thesis_MATLAB_Code_and_Data_Meet_Joshi\Code_and_Data\Data\RESf_clean.mat',{'RESa_vec','RESa','RESa_mean'});

T = min([numel(DA0), numel(ID0), numel(RESf), numel(RESa_mean)]);
DA0 = DA0(1:T); ID0 = ID0(1:T); RESf = RESf(1:T); RESa_mean = RESa_mean(1:T);
dt  = 0.25;  fprintf('Horizon: T=%d, dt=%.2fh\n', T, dt);

%% ---------- Parameters ----------
cap  = 10;                        % MW
RESf = RESf / max(abs(RESf)) * cap;
eta_ch = 0.95;  eta_dis = 0.95;
E_max  = 20;                      % MWh
P_ch_max  = 0.2 * E_max;          % 4 MW
P_dis_max = 0.2 * E_max;          % 4 MW
P_mkt_max = 15;                   % MW
E0 = 0.5 * E_max;  Ef = E0;

gamma_t = 1e-3;                   % €/ (MW·h)
C_curt  = 300;                    % €/MWh
P_ramp  = 1.0;                    % MW/15 min
lambda_switch = 3;                % €/switch

N  = 40;                          % scenarios
p  = ones(N,1)/N;
sigma_RES_rel = 0.40;             % fixed RES noise

% Sweep absolute intraday volatility (€/MWh)
volatility_levels = [0 10 20 30 40];

profits = zeros(size(volatility_levels));
curt_MWh = zeros(size(volatility_levels));
throughput_MWh = zeros(size(volatility_levels));
for k = 1:numel(volatility_levels)
    sigma_ID_abs = volatility_levels(k);
    fprintf('\n-- σ_ID = %2.0f €/MWh --\n', sigma_ID_abs);

    % === Scenario generation ===
    mu_RES = max(RESa_mean,0);
    mu_RES = mu_RES / max(abs(mu_RES)) * cap;
    RESa = repmat(mu_RES,1,N) .* (1 + sigma_RES_rel * randn(T,N));
    RESa = max(0, RESa);
    ID = repmat(ID0,1,N) + sigma_ID_abs * randn(T,N);

    %% === Stage 1 (DA) ===
    m_DA   = sdpvar(T,1);
    P_ch1  = sdpvar(T,1);
    P_dis1 = sdpvar(T,1);
    P_curt1= sdpvar(T,1);
    E1     = sdpvar(T+1,1);
    y_ch1  = binvar(T,1);
    y_dis1 = binvar(T,1);
    z1     = binvar(T,1);  % switching flag

    C = [];
    C = [C, E1(1)==E0, E1(T+1)==Ef];
    C = [C, 0<=E1; E1<=E_max];
    C = [C, 0<=P_curt1; P_curt1<=RESf];
    C = [C, -P_mkt_max<=m_DA; m_DA<=P_mkt_max];
    C = [C, 0<=P_ch1; P_ch1<=y_ch1*P_ch_max];
    C = [C, 0<=P_dis1; P_dis1<=y_dis1*P_dis_max];
    C = [C, y_ch1 + y_dis1 <= 1];

    % Ramp limits
    for t = 2:T
        P_batt_t   = P_dis1(t) - P_ch1(t);
        P_batt_t_1 = P_dis1(t-1) - P_ch1(t-1);
        C = [C, -P_ramp <= P_batt_t - P_batt_t_1;  P_batt_t - P_batt_t_1 <= P_ramp];
    end

    % Switching transitions
    for t = 2:T
        C = [C, z1(t) >= (y_ch1(t) - y_dis1(t)) - (y_ch1(t-1) - y_dis1(t-1))];
        C = [C, z1(t) >= (y_ch1(t-1) - y_dis1(t-1)) - (y_ch1(t) - y_dis1(t))];
    end

    % Energy balance
    for t = 1:T
        C = [C, ...
            m_DA(t) == RESf(t) + P_dis1(t) - P_ch1(t) - P_curt1(t), ...
            E1(t+1) == E1(t) + eta_ch*P_ch1(t)*dt - (1/eta_dis)*P_dis1(t)*dt];
    end

    rev_DA  = dt * sum(m_DA .* DA0);
    deg_DA  = gamma_t * dt * sum(P_ch1 + P_dis1);
    curt_DA = C_curt * dt * sum(P_curt1);
    sw_pen1 = lambda_switch * sum(z1);

    %% === Stage 2 (ID per scenario) ===
    m_ID   = sdpvar(T,N,'full');
    P_ch2  = sdpvar(T,N,'full');
    P_dis2 = sdpvar(T,N,'full');
    P_curt2= sdpvar(T,N,'full');
    E2     = sdpvar(T+1,N,'full');
    y_ch2  = binvar(T,N,'full');
    y_dis2 = binvar(T,N,'full');
    z2     = binvar(T,N,'full');

    for s = 1:N
        C = [C, E2(1,s)==E0, E2(T+1,s)==Ef];
        C = [C, 0<=E2(:,s); E2(:,s)<=E_max];
        C = [C, 0<=P_curt2(:,s); P_curt2(:,s)<=RESa(:,s)];
        C = [C, -P_mkt_max<=m_ID(:,s); m_ID(:,s)<=P_mkt_max];
        C = [C, 0<=P_ch2(:,s); P_ch2(:,s)<=y_ch2(:,s)*P_ch_max];
        C = [C, 0<=P_dis2(:,s); P_dis2(:,s)<=y_dis2(:,s)*P_dis_max];
        C = [C, y_ch2(:,s) + y_dis2(:,s) <= 1];

        % Ramp
        for t = 2:T
            P_batt_t   = P_dis2(t,s) - P_ch2(t,s);
            P_batt_t_1 = P_dis2(t-1,s) - P_ch2(t-1,s);
            C = [C, -P_ramp <= P_batt_t - P_batt_t_1;  P_batt_t - P_batt_t_1  <= P_ramp];
        end

        % Energy
        for t = 1:T
            C = [C, ...
                m_DA(t) + m_ID(t,s) == RESa(t,s) + P_dis2(t,s) - P_ch2(t,s) - P_curt2(t,s), ...
                E2(t+1,s) == E2(t,s) + eta_ch*P_ch2(t,s)*dt - (1/eta_dis)*P_dis2(t,s)*dt];
        end

        % Switching
        C = [C, z2(1,s)==0];
        for t = 2:T
            C = [C, z2(t,s) >= (y_ch2(t,s) - y_dis2(t,s)) - (y_ch2(t-1,s) - y_dis2(t-1,s))];
            C = [C, z2(t,s) >= (y_ch2(t-1,s) - y_dis2(t-1,s)) - (y_ch2(t,s) - y_dis2(t,s))];
        end
    end

    rev_ID  = dt * (p' * sum(m_ID .* ID, 1)');
    deg_ID  = gamma_t * dt * (p' * sum((P_ch2 + P_dis2),1)');
    curt_ID = C_curt * dt * (p' * sum(P_curt2,1)');
    sw_pen2 = lambda_switch * sum(sum(z2 .* repmat(p',T,1)));

    profit = (rev_DA + rev_ID) - (deg_DA + deg_ID) - (curt_DA + curt_ID) ...
             - sw_pen1 - sw_pen2;

    %% === Solve ===
    ops = sdpsettings('solver','gurobi','verbose',0,'gurobi.MIPGap',1e-4);
    optimize(C, -profit, ops);

    profits(k) = value(profit);

    % KPIs
    Pch1v = value(P_ch1); Pdis1v = value(P_dis1); Pcurt1v = value(P_curt1);
    Pch2v = value(P_ch2); Pdis2v = value(P_dis2); Pcurt2v = value(P_curt2);

    curt_MWh(k) = dt * (sum(Pcurt1v) + mean(sum(Pcurt2v,1)));
    throughput_MWh(k) = dt * (sum(Pch1v+Pdis1v) + mean(sum(Pch2v+Pdis2v,1)));

    fprintf('  Expected Profit: %.2f € | Curtailment: %.2f MWh | Throughput: %.2f MWh\n', ...
        profits(k), curt_MWh(k), throughput_MWh(k));
end

%% ---------- Plots ----------
figure('Name','Profit vs Intraday Price Volatility','Color','w');
plot(volatility_levels, profits, '-o', 'LineWidth', 1.8);
xlabel('σ_{ID} / € / MWh');
ylabel('Π / €');
grid on;

%% ---------- Helper ----------
function v = load_vec(filepath, possible_names)
    S = load(filepath);
    fields = fieldnames(S);
    found = '';
    for k = 1:numel(possible_names)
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
