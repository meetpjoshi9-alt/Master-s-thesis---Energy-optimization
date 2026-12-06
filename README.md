# deterministic baseline_model.m
clear; clc;
yalmip('clear');

fprintf('\n-- Deterministic Baseline Model --\n');

%% === Load Data ===
load('C:\Users\ASUS\Dropbox\PC\Downloads\MATLAB_files_and_Master_thesis\MSc_Thesis_MATLAB_Code_and_Data_Meet_Joshi\Code_and_Data\Data\DA_clean.mat');
load('C:\Users\ASUS\Dropbox\PC\Downloads\MATLAB_files_and_Master_thesis\MSc_Thesis_MATLAB_Code_and_Data_Meet_Joshi\Code_and_Data\Data\ID_clean.mat');
load('C:\Users\ASUS\Dropbox\PC\Downloads\MATLAB_files_and_Master_thesis\MSc_Thesis_MATLAB_Code_and_Data_Meet_Joshi\Code_and_Data\Data\RESf_clean.mat');

DA   = DA_vec(:);
ID   = ID(:);
RESf = RESf_vec(:);

T  = min([length(DA), length(ID), length(RESf)]);
DA   = DA(1:T);
ID   = ID(1:T);
RESf = RESf(1:T);
dt = 0.25;   % 15-minute resolution [h]

%% === Parameters ===
cap  = 10;                                % MW base capacity
RESf = RESf / max(abs(RESf)) * cap;       % normalize forecast to 0–10 MW
eta_ch  = 0.95;
eta_dis = 0.95;
E_max    = 20;                            % MWh
P_ch_max = 0.2 * E_max;                   % 4 MW
P_dis_max= 0.2 * E_max;                   % 4 MW
P_mkt_max = 15;                           % MW DA/ID trade limit
E0 = 0.5 * E_max;
Ef = 0.5 * E_max;
gamma_t  = 1e-3;                          % € per (MW·h) throughput
C_curt   = 300;                           % €/MWh curtailment penalty
P_ramp   = 1;                             % MW ramping limit per 15-min step
lambda_sw = 3;                            % €/switch


%% === Decision Variables ===
m_DA   = sdpvar(T,1);     % DA trades
m_ID   = sdpvar(T,1);     % ID trades
P_ch   = sdpvar(T,1);     % battery charging
P_dis  = sdpvar(T,1);     % battery discharging
P_curt = sdpvar(T,1);     % curtailed RES
E      = sdpvar(T+1,1);   % energy (SoC)

y_ch   = binvar(T,1);     % charging mode
y_dis  = binvar(T,1);     % discharging mode
z      = binvar(T,1);     % switching indicator

%% === Constraints ===
C = [];

% SoC bounds + initial/final
C = [C, E(1) == E0, E(T+1) == Ef];
C = [C, 0 <= E, E <= E_max];

% Curtailment bounds
C = [C, 0 <= P_curt, P_curt <= RESf];

% Market bounds
C = [C, -P_mkt_max <= m_DA, m_DA <= P_mkt_max];
C = [C, -P_mkt_max <= m_ID, m_ID <= P_mkt_max];

% Power limits + mode selection
C = [C, 0 <= P_ch,  P_ch  <= y_ch  * P_ch_max];
C = [C, 0 <= P_dis, P_dis <= y_dis * P_dis_max];
C = [C, y_ch + y_dis <= 1];              % no simultaneous charge/discharge
C = [C, 0 <= y_ch; y_ch <= 1, 0 <= y_dis; y_dis <= 1];


% Nodal balance + SoC dynamics
for t = 1:T
    C = [C, ...
        m_DA(t) + m_ID(t) == RESf(t) + P_dis(t) - P_ch(t) - P_curt(t), ...
        E(t+1) == E(t) + eta_ch*P_ch(t)*dt - (1/eta_dis)*P_dis(t)*dt];
end

% Net battery ramping on P_dis - P_ch
for t = 2:T
    P_batt_t   = P_dis(t)   - P_ch(t);
    P_batt_t_1 = P_dis(t-1) - P_ch(t-1);
    C = [C, -P_ramp <= P_batt_t - P_batt_t_1;
        P_batt_t - P_batt_t_1<= P_ramp];
end


% Switching logic
C = [C, z(1) == y_ch(1) + y_dis(1)];     
for t = 2:T
    C = [C, z(t) >= (y_ch(t) - y_dis(t))   - (y_ch(t-1) - y_dis(t-1))];
    C = [C, z(t) >= (y_ch(t-1) - y_dis(t-1)) - (y_ch(t) - y_dis(t))];
end

%% === Objective Function ===
revenue       = (m_DA .* DA + m_ID .* ID) * dt;
degradation   = gamma_t * (P_ch + P_dis) * dt;
curtail_cost  = C_curt * P_curt * dt;
switch_penalty= lambda_sw * sum(z);
Net_traded_power = m_DA + m_ID;
profit = sum(revenue) - sum(degradation) - sum(curtail_cost) - switch_penalty;
%% === Solve ===
ops = sdpsettings('solver','gurobi','verbose',1, ...
                  'gurobi.MIPGap',1e-6, ...
                  'gurobi.IntFeasTol',1e-9, ...
                  'gurobi.FeasibilityTol',1e-9, ...
                  'gurobi.OptimalityTol',1e-9);

optimize(C, -profit, ops);

%% === Extract Results ===
mDA   = value(m_DA);
mID   = value(m_ID);
Pch   = value(P_ch);
Pdis  = value(P_dis);
Pcurt = value(P_curt);
Esoc  = value(E);
profit_val = value(profit);

fprintf('\nScaled profit ≈ %.2f EUR\n', profit_val);

tol = 1e-3;
Pch(abs(Pch)  < tol) = 0;
Pdis(abs(Pdis) < tol) = 0;
Pcurt(abs(Pcurt) < tol) = 0;

%% === Plots ===
t     = (1:T)';   % index as "hours" for plotting, as you already did

% --- Market Trades ---
figure('Name','Market Trades');
hold on; box on; grid on;

area(t, max(mID,0), 'FaceColor',[0.8 1.0 0.8], ...
                     'EdgeColor','none', ...
                     'DisplayName','Positive ID trades (sell)');
area(t, min(mID,0), 'FaceColor',[1.0 0.8 0.8], ...
                     'EdgeColor','none', ...
                     'DisplayName','Negative ID trades (buy)');

plot(t, mDA, 'r','LineWidth',2.5, 'DisplayName','Day-Ahead market commitments');
plot(t, mID, 'b','LineWidth',2.8, 'DisplayName','Intraday market position');

xlabel('t / h');
ylabel('P / MW');
xticks(0:24);
legend('Location','best');


% --- RES and Battery Power ---
figure('Name','RES and battery power');
hold on; box on; grid on;

plot(t, RESf, 'k','LineWidth',2.5,'DisplayName','RES forecast');
plot(t, Pch,  'b','LineWidth',2.5,'DisplayName','P_{ch}');
plot(t, Pdis, 'r','LineWidth',2.5,'DisplayName','P_{dis}');
plot(t, Pcurt,'g--','LineWidth',2.5,'DisplayName','P_{curt}');

xlabel('t / h');
ylabel('P / MW');
xticks(0:24);
legend('Location','best');


% --- State of Charge ---
figure('Name','State of Charge');
hold on; box on; grid on;

plot(0:T, Esoc, 'm','LineWidth',2.5);

xlabel('t / h');
ylabel('E / MWh');
xticks(0:24);
ylim([0 E_max]);


