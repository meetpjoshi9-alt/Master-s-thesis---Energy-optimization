# Two stage forecast aware deterministic model

clear; clc;
yalmip('clear');

fprintf('\n-- Two-stage Deterministic (Forecast-Aware) Model: 20/10/2025 --\n');

DA  = load_vec('C:\Users\ASUS\Dropbox\PC\Downloads\MATLAB_files_and_Master_thesis\MSc_Thesis_MATLAB_Code_and_Data_Meet_Joshi\Code_and_Data\Data\DA_clean.mat', {'DA_vec','DA'});
ID   = load_vec('C:\Users\ASUS\Dropbox\PC\Downloads\MATLAB_files_and_Master_thesis\MSc_Thesis_MATLAB_Code_and_Data_Meet_Joshi\Code_and_Data\Data\ID_clean.mat', {'ID_vec','ID'});
RESf = load_vec('C:\Users\ASUS\Dropbox\PC\Downloads\MATLAB_files_and_Master_thesis\MSc_Thesis_MATLAB_Code_and_Data_Meet_Joshi\Code_and_Data\Data\RESf_clean.mat', {'RESf_vec','RESf','RES'});
RESa = load_vec('C:\Users\ASUS\Dropbox\PC\Downloads\MATLAB_files_and_Master_thesis\MSc_Thesis_MATLAB_Code_and_Data_Meet_Joshi\Code_and_Data\Data\RESa_clean.mat', {'RESa_vec','RESa'});

T = min([numel(DA), numel(ID), numel(RESf), numel(RESa)]);
DA   = DA(1:T);  ID   = ID(1:T);
RESf = RESf(1:T); RESa = RESa(1:T);
DA(isnan(DA))=0; ID(isnan(ID))=0; RESf(isnan(RESf))=0; RESa(isnan(RESa))=0;

dt = 0.25;
fprintf('Horizon T = %d (dt = %.2f h)\n', T, dt);

cap = 10; % MW base capacity
RESf = RESf / max(abs(RESf)) * cap;
RESa = RESa / max(abs(RESa)) * cap;

eta_ch = 0.95;  eta_dis = 0.95;
E_max = 20;  P_ch_max = 0.2 * E_max;  P_dis_max = 0.2 * E_max;
P_mkt_max = 15;  E0 = 0.5 * E_max;  Ef = 0.5 * E_max;
gamma_t = 1e-3;  C_curt = 300;  P_ramp = 1;   % MW per 15 min
lambda_switch = 3;  % €/switch penalty

ops = sdpsettings('solver','gurobi','verbose',1,'gurobi.MIPGap',1e-4);

%% -------------STAGE 1: DAY-AHEAD (Forecast-based)---------------
m_DA   = sdpvar(T,1);
P_ch1  = sdpvar(T,1);
P_dis1 = sdpvar(T,1);
P_curt1= sdpvar(T,1);
E1     = sdpvar(T+1,1);
y_ch1  = binvar(T,1);
y_dis1 = binvar(T,1);
z1 = binvar(T,1);   % binary indicator for switching


cons1 = [];
cons1 = [cons1, E1(1)==E0, E1(T+1)==Ef];
cons1 = [cons1, 0<=E1; E1<=E_max];
cons1 = [cons1, 0<=P_curt1; P_curt1<=RESf];
cons1 = [cons1, -P_mkt_max<=m_DA; m_DA<=P_mkt_max];
cons1 = [cons1, 0<=P_ch1; P_ch1<=y_ch1*P_ch_max];
cons1 = [cons1, 0<=P_dis1; P_dis1<=y_dis1*P_dis_max];
cons1 = [cons1, y_ch1 + y_dis1 <= 1];           % no simultaneous charging/discharging




% --- Ramping on net battery power ---
for t = 2:T
    P_batt_t   = P_dis1(t) - P_ch1(t);
    P_batt_t_1 = P_dis1(t-1) - P_ch1(t-1);
    cons1 = [cons1, -P_ramp <= P_batt_t - P_batt_t_1;  P_batt_t - P_batt_t_1  <= P_ramp];
end

% --- Energy balance ---
for t = 1:T
    cons1 = [cons1, ...
        m_DA(t) == RESf(t) + P_dis1(t) - P_ch1(t) - P_curt1(t), ...
        E1(t+1) == E1(t) + eta_ch*P_ch1(t)*dt - (1/eta_dis)*P_dis1(t)*dt];
end
cons1 = [cons1, z1(1) == 0];  %
for t = 2:T
    cons1 = [cons1, z1(t) >= (y_ch1(t)-y_dis1(t)) - (y_ch1(t-1)-y_dis1(t-1))];
    cons1 = [cons1, z1(t) >= (y_ch1(t-1)-y_dis1(t-1)) - (y_ch1(t)-y_dis1(t))];
end

% --- Mode-switch penalty ---
%switch_penalty1 = lambda_switch * sum(abs(diff(y_ch1 - y_dis1)));
switch_penalty1 = lambda_switch * sum(z1);

% --- Objective ---
revenue_DA = sum(m_DA .* DA) * dt;
degradation_DA = dt * gamma_t * sum(P_ch1 + P_dis1); 
curt_cost_DA = C_curt * sum(P_curt1) * dt;
obj1 = -(revenue_DA - degradation_DA - curt_cost_DA) + switch_penalty1;

diagnostics1 = optimize(cons1,obj1,ops);
assert(diagnostics1.problem==0,'Stage 1 infeasible: %s', diagnostics1.info);

mDA_plan   = value(m_DA);
E1_val     = value(E1);
Pch1_val   = value(P_ch1);
Pdis1_val  = value(P_dis1);
Pcurt1_val = value(P_curt1);

fprintf('Stage 1: DA revenue = %.2f EUR | Degradation = %.2f EUR | Curt.cost = %.2f EUR\n',...
    value(revenue_DA), value(degradation_DA), value(curt_cost_DA));

%% ---------------STAGE 2: INTRADAY (Actual RES)--------------
m_ID   = sdpvar(T,1);
P_ch2  = sdpvar(T,1);
P_dis2 = sdpvar(T,1);
P_curt2= sdpvar(T,1);
E2     = sdpvar(T+1,1);
y_ch2  = binvar(T,1);
y_dis2 = binvar(T,1);
z2 = binvar(T,1);



cons2 = [];
cons2 = [cons2, E2(1)==E1_val(end), E2(T+1)==Ef];
cons2 = [cons2, 0<=E2; E2<=E_max];
cons2 = [cons2, 0<=P_curt2; P_curt2<=RESa];
cons2 = [cons2, -P_mkt_max<=m_ID; m_ID<=P_mkt_max];
cons2 = [cons2, 0<=P_ch2; P_ch2 <=y_ch2*P_ch_max];
cons2 = [cons2, 0<=P_dis2; P_dis2<=y_dis2*P_dis_max];
cons2 = [cons2, y_ch2 + y_dis2 <= 1];

% --- Net ramping ---
for t = 2:T
    P_batt_t   = P_dis2(t) - P_ch2(t);
    P_batt_t_1 = P_dis2(t-1) - P_ch2(t-1);
    cons2 = [cons2, -P_ramp <= P_batt_t - P_batt_t_1; P_batt_t - P_batt_t_1  <= P_ramp];
end

% --- Energy balance ---
for t = 1:T
    cons2 = [cons2, ...
        mDA_plan(t) + m_ID(t) == RESa(t) + P_dis2(t) - P_ch2(t) - P_curt2(t), ...
        E2(t+1) == E2(t) + eta_ch*P_ch2(t)*dt - (1/eta_dis)*P_dis2(t)*dt];
end

cons2 = [cons2, z2(1) == 0];
for t = 2:T
    cons2 = [cons2, z2(t) >= (y_ch2(t)-y_dis2(t)) - (y_ch2(t-1)-y_dis2(t-1))];
    cons2 = [cons2, z2(t) >= (y_ch2(t-1)-y_dis2(t-1)) - (y_ch2(t)-y_dis2(t))];
end
%switch_penalty2 = lambda_switch * sum(abs(diff(y_ch2 - y_dis2)));
switch_penalty2 = lambda_switch * sum(z2);


% --- Objective ---
rev_DA_const = sum(mDA_plan .* DA) * dt;
rev_ID = sum(m_ID .* ID) * dt;
deg_real = gamma_t * dt *sum(P_ch2 + P_dis2);
curt_cost_real = C_curt * sum(P_curt2) * dt;
obj2 = -(rev_DA_const + rev_ID - deg_real - curt_cost_real) + switch_penalty2;

diagnostics2 = optimize(cons2,obj2,ops);
assert(diagnostics2.problem==0,'Stage 2 infeasible: %s', diagnostics2.info);

mID_val    = value(m_ID);
E2_val     = value(E2);
Pch2_val   = value(P_ch2);
Pdis2_val  = value(P_dis2);
Pcurt2_val = value(P_curt2);

profit_total = value(rev_DA_const + rev_ID - deg_real - curt_cost_real);
fprintf('Stage 2: ID revenue = %.2f EUR | Degradation = %.2f EUR | Curt.cost = %.2f EUR\n',...
    value(rev_ID), value(deg_real), value(curt_cost_real));
fprintf('--- Total Realized Profit = %.2f EUR ---\n', profit_total);

%% --- PLOTS ---
t = (1:T)';
figure('Name','DA vs ID Trades'); hold on; box on; grid on;
area(t, max(mID_val,0), 'FaceColor',[0.8 1 0.8],'EdgeColor','none','DisplayName','Positive ID trades (sell)');
area(t, min(mID_val,0), 'FaceColor',[1 0.8 0.8],'EdgeColor','none','DisplayName','Negative ID trades (buy)');
plot(t, mDA_plan,'r','LineWidth',2.5,'DisplayName','Day-Ahead commitments');
plot(t, mID_val,'b','LineWidth',2.8,'DisplayName','Intraday adjustments');
xlabel('t / h'); xticks(0:24); ylabel('P / MW');
legend('Location','best');


figure('Name','RES and Battery Power (Actual)'); hold on; box on; grid on;
plot(t, RESa,'k','LineWidth',2.3,'DisplayName','P_{RESa}');
plot(t, Pch2_val,'b','LineWidth',2.3,'DisplayName','P_{ch}');
plot(t, Pdis2_val,'r','LineWidth',2.3,'DisplayName','P_{dis}');
plot(t, Pcurt2_val,'g--','LineWidth',2.3,'DisplayName','P_{curt}');
xlabel('t / h'); xticks(0:24); ylabel('P / MW');
legend('Location','best');

figure('Name','State of Charge (DA vs ID)'); hold on; box on; grid on;
plot(0:T,E1_val,'r-','LineWidth',2.4,'DisplayName','SoC (DA plan)');
plot(0:T,E2_val,'b-','LineWidth',2.4,'DisplayName','SoC (realized)');
xlabel('t / h'); xticks(0:24); ylabel('E / MWh'); ylim([0 E_max]);
legend('Location','best');


%% --- Helper Function ---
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
        v = str2double(strrep(x,',','.'));
    else
        v = x;
    end
    v = v(:);
    v = fillmissing(v,'previous','EndValues','nearest');
    v(isnan(v)) = 0;
end
