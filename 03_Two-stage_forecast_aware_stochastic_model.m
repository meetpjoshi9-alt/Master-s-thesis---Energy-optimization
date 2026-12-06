# Two-stage forecast aware stochastic model
%% === Two-Stage Stochastic (Forecast-Aware) Model ===
clear; clc;
yalmip('clear');
fprintf('\n-- Two-stage Stochastic (Forecast-Aware) Model --\n');

%% === Load Data ===
DA0  = load_vec('C:\Users\ASUS\Dropbox\PC\Downloads\MATLAB_files_and_Master_thesis\MSc_Thesis_MATLAB_Code_and_Data_Meet_Joshi\Code_and_Data\Data\DA_clean.mat',  {'DA_vec','DA'});
ID0  = load_vec('C:\Users\ASUS\Dropbox\PC\Downloads\MATLAB_files_and_Master_thesis\MSc_Thesis_MATLAB_Code_and_Data_Meet_Joshi\Code_and_Data\Data\ID_clean.mat',  {'ID_vec','ID'});
RESf = load_vec('C:\Users\ASUS\Dropbox\PC\Downloads\MATLAB_files_and_Master_thesis\MSc_Thesis_MATLAB_Code_and_Data_Meet_Joshi\Code_and_Data\Data\RESf_clean.mat', {'RESf_vec','RESf'});
RESa_mean = load_vec('C:\Users\ASUS\Dropbox\PC\Downloads\MATLAB_files_and_Master_thesis\MSc_Thesis_MATLAB_Code_and_Data_Meet_Joshi\Code_and_Data\Data\RESa_clean.mat', {'RESa_vec','RESa','RESa_mean'});

T = min([numel(DA0), numel(ID0), numel(RESf), numel(RESa_mean)]);
DA0 = DA0(1:T);
ID0 = ID0(1:T);
RESf = RESf(1:T);
RESa_mean = RESa_mean(1:T);
dt = 0.25;
fprintf('Horizon: T=%d, dt=%.2fh\n', T, dt);

%% === Parameters ===
cap  = 10;                        % MW plant capacity
RESf = RESf / max(abs(RESf)) * cap;
eta_ch = 0.95;  eta_dis = 0.95;
E_max  = 20;                      % MWh
P_ch_max  = 0.2 * E_max;          % 4 MW
P_dis_max = 0.2 * E_max;          % 4 MW
P_mkt_max = 15;                   % MW
E0 = 0.5 * E_max;  Ef = E0;

gamma_t = 1e-3;                   % €/ (MW·h) throughput cost
C_curt  = 300;                    % €/MWh curtailment penalty
P_ramp  = 1;                      % MW per 15 min ramp
lambda_switch = 3;                % €/switch penalty

N  = 50;                          % number of stochastic scenarios
p  = ones(N,1) / N;               % equal scenario probability
rng(42);

sigma_RES_rel = 0.40;             % RES relative std
sigma_ID_abs  = 20;               % €/MWh absolute ID noise

mu_RES = max(RESa_mean, 0);
mu_RES = mu_RES / max(abs(mu_RES)) * cap;
RESa = repmat(mu_RES,1,N) .* (1 + sigma_RES_rel * randn(T,N));
RESa = max(0, RESa);
ID = repmat(ID0,1,N) + sigma_ID_abs * randn(T,N);

ops = sdpsettings('solver','gurobi','verbose',1,'gurobi.MIPGap',1e-4);

%% === Stage 1 (Day-Ahead) ===
m_DA   = sdpvar(T,1);
P_ch1  = sdpvar(T,1);
P_dis1 = sdpvar(T,1);
P_curt1= sdpvar(T,1);
E1     = sdpvar(T+1,1);
y_ch1  = binvar(T,1);
y_dis1 = binvar(T,1);
z1     = binvar(T,1);    % switching indicator for DA stage

C = [];
C = [C, E1(1)==E0, E1(T+1)==Ef];
C = [C, 0<=E1; E1<=E_max];
C = [C, 0<=P_curt1; P_curt1<=RESf];
C = [C, -P_mkt_max<=m_DA; m_DA<=P_mkt_max];
C = [C, 0<=P_ch1; P_ch1<=y_ch1*P_ch_max, 0<=P_dis1; P_dis1<=y_dis1*P_dis_max];
C = [C, y_ch1 + y_dis1 <= 1];

% --- Ramp limits ---
for t = 2:T
    P_batt_t   = P_dis1(t) - P_ch1(t);
    P_batt_t_1 = P_dis1(t-1) - P_ch1(t-1);
    C = [C, -P_ramp <= P_batt_t - P_batt_t_1; P_batt_t - P_batt_t_1 <= P_ramp];
end

% --- Switching logic ---
for t = 2:T
    C = [C, z1(t) >= (y_ch1(t) - y_dis1(t)) - (y_ch1(t-1) - y_dis1(t-1))];
    C = [C, z1(t) >= (y_ch1(t-1) - y_dis1(t-1)) - (y_ch1(t) - y_dis1(t))];
end

% --- Energy balance ---
for t = 1:T
    C = [C, ...
        m_DA(t) == RESf(t) + P_dis1(t) - P_ch1(t) - P_curt1(t), ...
        E1(t+1) == E1(t) + eta_ch*P_ch1(t)*dt - (1/eta_dis)*P_dis1(t)*dt];
end

switch_penalty1 = lambda_switch * sum(z1);
rev_DA  = dt * sum(m_DA .* DA0);
deg_DA  = gamma_t * dt * sum(P_ch1 + P_dis1);
curt_DA = C_curt * dt * sum(P_curt1);

%% === Stage 2 (Intraday, per scenario) ===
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

    % --- Ramp ---
    for t = 2:T
        P_batt_t   = P_dis2(t,s) - P_ch2(t,s);
        P_batt_t_1 = P_dis2(t-1,s) - P_ch2(t-1,s);
        C = [C, -P_ramp <= P_batt_t - P_batt_t_1; P_batt_t - P_batt_t_1 <= P_ramp];
    end

    % --- Energy balance ---
    for t = 1:T
        C = [C, ...
            m_DA(t) + m_ID(t,s) == RESa(t,s) + P_dis2(t,s) - P_ch2(t,s) - P_curt2(t,s), ...
            E2(t+1,s) == E2(t,s) + eta_ch*P_ch2(t,s)*dt - (1/eta_dis)*P_dis2(t,s)*dt];
    end
end

for s = 1:N
    C = [C, z2(1,s) == 0];
    for t = 2:T
        C = [C, z2(t,s) >= (y_ch2(t,s) - y_dis2(t,s)) - (y_ch2(t-1,s) - y_dis2(t-1,s))];
        C = [C, z2(t,s) >= (y_ch2(t-1,s) - y_dis2(t-1,s)) - (y_ch2(t,s) - y_dis2(t,s))];
    end
end

switch_penalty2 = lambda_switch * sum(sum(z2 .* repmat(p',T,1)));

rev_ID  = dt * (p' * sum(m_ID .* ID, 1)');
deg_ID  = gamma_t * dt * (p' * sum((P_ch2 + P_dis2),1)');
curt_ID = C_curt * dt * (p' * sum(P_curt2,1)');

profit = (rev_DA + rev_ID) - (deg_DA + deg_ID) - (curt_DA + curt_ID) ...
         - switch_penalty1 - switch_penalty2;

%% === Optimization ===
optimize(C, -profit, ops);

EP_val = value(profit);
fprintf('Expected Profit = %.2f EUR\n', EP_val);

mDA_val   = value(m_DA);
mID_val   = value(m_ID);
E1_val    = value(E1);
E2_val    = value(E2);
Pch2_val  = value(P_ch2);
Pdis2_val = value(P_dis2);

%% === Battery Power Statistics ===
Pch_mean = mean(Pch2_val, 2);
Pdis_mean = mean(Pdis2_val, 2);
Pch_lo = min(Pch2_val, [], 2);
Pch_hi = max(Pch2_val, [], 2);
Pdis_lo = min(Pdis2_val, [], 2);
Pdis_hi = max(Pdis2_val, [], 2);

%% === Plots ===
t = (1:T)';

% ----- DA & ID trades -----
mID_mean = mean(mID_val,2);
figure('Name','DA vs ID (Stochastic)'); hold on; box on; grid on;
hSell = area(t, max(mID_mean,0), 'FaceColor',[0.8 1.0 0.8], 'EdgeColor','none', 'DisplayName','Export to Market (+)');
hBuy  = area(t, min(mID_mean,0), 'FaceColor',[1.0 0.8 0.8], 'EdgeColor','none', 'DisplayName','Import from Market (-)');
hDA = plot(t, mDA_val,'r','LineWidth',2.5,'DisplayName','Day-Ahead Commitment');
hID = plot(t, mID_mean,'b','LineWidth',2.5,'DisplayName','Intraday Mean');
legend([hSell hBuy hDA hID], {'Positive ID trades (Sell)','Negative ID trades (Buy)','Day-ahead commitments','ID market adjustments (mean)'}, 'Location','best');
xlabel('t / h'); ylabel('P / MW');
xticks(0:24);


% ----- RES forecast vs scenarios -----
RES_mean = mean(RESa,2);
RES_lo   = min(RESa,[],2);
RES_hi   = max(RESa,[],2);
figure('Name','RES Forecast vs Scenarios'); 
hold on; box on; grid on;
bandColor = [0.80 0.90 1.00];    
meanColor = [0.00 0.28 0.67];    
fcstColor = [0.80 0.00 0.00];     
fill([t; flipud(t)], [RES_lo; flipud(RES_hi)], bandColor, 'EdgeColor','none');
plot(t, RES_mean, 'Color', meanColor, 'LineWidth', 2.5);
plot(t, RESf,     'Color', fcstColor, 'LineWidth', 2.5, 'LineStyle','--');
xlabel('t / h');
ylabel('P / MW');
xticks(0:24);
legend('Scenario band','RES mean','RES forecast','Location','best');


% ----- Battery Power (FIXED BANDS) -----
figure('Name','Battery Power: Stochastic Model'); 
hold on; box on; grid on;

% Discharge band: below zero
fill([t; flipud(t)], [-Pdis_hi; flipud(-Pdis_lo)], ...
     [1 0.85 0.85], 'EdgeColor','none', 'DisplayName','Discharge band');

% Charge band: above zero
fill([t; flipud(t)], [Pch_lo; flipud(Pch_hi)], ...
     [0.85 0.9 1], 'EdgeColor','none', 'DisplayName','Charge band');

plot(t,  Pch_mean,  'b', 'LineWidth', 2.5, 'DisplayName','Mean P_{ch}');
plot(t, -Pdis_mean, 'r', 'LineWidth', 2.5, 'DisplayName','Mean -P_{dis}');
xlabel('t / h'); ylabel('P / MW');
xticks(0:24);
legend('Location','best');


% ----- SoC -----
E2_mid = mean(E2_val(2:end,:),2);
E2_lo = min(E2_val(2:end,:),[],2);
E2_hi = max(E2_val(2:end,:),[],2);
figure('Name','SoC: DA vs Stochastic'); hold on; box on; grid on;
fill([t;flipud(t)], [E2_lo; flipud(E2_hi)], [0.95 0.9 1], 'EdgeColor','none');
plot(0:T, E1_val,'r','LineWidth',2.5);
plot(t, E2_mid,'b','LineWidth',2.5);
xlabel('t / h'); ylabel('E / MWh');
xticks(0:24); ylim([0 E_max]);
legend('SoC band (ID scenarios)','SoC (DA plan)','SoC mean','Location','best');


%% === Helper ===
function v = load_vec(filepath, possible_names)
    S = load(filepath);
    fields = fieldnames(S);
    found = '';
    for k = 1:numel(possible_names)
        if isfield(S, possible_names{k})
            found = possible_names{k};
            break;
        end
    end
    if isempty(found)
        found = fields{1};
    end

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
