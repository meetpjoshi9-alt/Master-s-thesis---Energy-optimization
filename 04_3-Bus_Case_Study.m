# 3-Bus Case Study 

%% === Two-Stage Stochastic (Forecast-Aware) Model with negative price episodes ===
clear; clc;
yalmip('clear');
fprintf('\n-- Two-stage Stochastic (Forecast-Aware) Model with negative price episodes --\n');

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
cap  = 10;
RESf = RESf / max(abs(RESf)) * cap;
eta_ch = 0.95;  eta_dis = 0.95;
E_max  = 40;
P_ch_max  = 0.5 * E_max;
P_dis_max = 0.5 * E_max;
P_grid_max = 15;
E0 = 0.5 * E_max;  Ef = E0;
gamma_t = 1e-3;
C_curt  = 100;
P_ramp  = 10;
lambda_switch = 3;
X12 = 0.10;
X23 = 0.10;
X13 = 0.15;
Fmax12 = 8;
Fmax23 = 10;
Fmax13 = 15;
N  = 50;
p  = ones(N,1) / N;
rng(42);
sigma_RES_rel = 0.10;
sigma_ID_abs  = 10;

%% === Base stochastic scenarios ===
mu_RES = max(RESa_mean, 0);
mu_RES = mu_RES / max(abs(mu_RES)) * cap;
RESa = repmat(mu_RES,1,N) .* (1 + sigma_RES_rel * randn(T,N));
RESa = max(0, RESa);
ID = repmat(ID0,1,N) + sigma_ID_abs * randn(T,N);

%% === Inject negative prices ===
neg_hours = [6:9 12:14];

DA0(neg_hours) = min(DA0(neg_hours)-80, -20);

for s = 1:N
    ID(neg_hours, s) = ID0(neg_hours) - (30 + 40*rand);
end

%% === High RES ===
for s = 1:round(0.3*N)
    RESa(:, s) = RESa(:, s) .* (1.30 + 0.40*rand);
end

%% === Low RES ===
for s = round(0.3*N)+1 : round(0.6*N)
    RESa(:, s) = RESa(:, s) .* (0.30 + 0.40*rand);
end
ops = sdpsettings('solver','gurobi','verbose',1,'gurobi.MIPGap',1e-4);

%% === Stage 1 (DA) ===
m_DA   = sdpvar(T,1);
P_ch1  = sdpvar(T,1);
P_dis1 = sdpvar(T,1);
P_curt1= sdpvar(T,1);
E1     = sdpvar(T+1,1);
y_ch1  = binvar(T,1);
y_dis1 = binvar(T,1);
z1     = binvar(T,1);
F12_DA = sdpvar(T,1);
F23_DA = sdpvar(T,1);
F13_DA = sdpvar(T,1);
theta1_DA = sdpvar(T,1);
theta2_DA = sdpvar(T,1);
theta3_DA = sdpvar(T,1);

C = [];
C = [C, E1(1)==E0, E1(T+1)==Ef];
C = [C, 0<=E1; E1<=E_max];
C = [C, 0<=P_curt1; P_curt1<=RESf];
C = [C, -P_grid_max<=m_DA; m_DA<=P_grid_max];
C = [C, 0<=P_ch1; P_ch1<=y_ch1*P_ch_max];
C = [C, 0<=P_dis1; P_dis1<=y_dis1*P_dis_max];
C = [C, y_ch1 + y_dis1 <= 1];

for t = 2:T
    C = [C, -P_ramp <= (P_dis1(t)-P_ch1(t)) - (P_dis1(t-1)-P_ch1(t-1));
        (P_dis1(t)-P_ch1(t)) - (P_dis1(t-1)-P_ch1(t-1)) <= P_ramp];
end

for t = 2:T
    C = [C, z1(t) >= ((y_ch1(t)-y_dis1(t)) - (y_ch1(t-1)-y_dis1(t-1)))];
    C = [C, z1(t) >= (y_ch1(t-1)-y_dis1(t-1)) - (y_ch1(t)-y_dis1(t))];
end


for t = 1:T

    % SoC
    C = [C, E1(t+1) == E1(t) + eta_ch*P_ch1(t)*dt - (1/eta_dis)*P_dis1(t)*dt];

    % DC flows
    C = [C, ...
        F12_DA(t) == (theta1_DA(t) - theta2_DA(t))/X12, ...
        F23_DA(t) == (theta2_DA(t) - theta3_DA(t))/X23, ...
        F13_DA(t) == (theta1_DA(t) - theta3_DA(t))/X13];

    % Line limits
    C = [C, ...
        -Fmax12 <= F12_DA(t);  F12_DA(t) <= Fmax12, ...
        -Fmax23 <= F23_DA(t); F23_DA(t) <= Fmax23, ...
        -Fmax13 <= F13_DA(t); F13_DA(t) <= Fmax13];

    % Nodal balances
    C = [C, -m_DA(t)  == F12_DA(t) + F13_DA(t), RESf(t) - P_curt1(t)== -F12_DA(t) + F23_DA(t), ...
         P_dis1(t) - P_ch1(t)== -F13_DA(t) - F23_DA(t)];
end
for t = 1:T
    C = [C, theta1_DA(t) == 0];  
end
switch_penalty1 = lambda_switch * sum(z1);
rev_DA  = dt * sum(m_DA .* DA0);
deg_DA  = gamma_t * dt * sum(P_ch1 + P_dis1);
curt_DA = C_curt * dt * sum(P_curt1);

%% === Stage 2 (ID) ===
m_ID   = sdpvar(T,N,'full');
P_ch2  = sdpvar(T,N,'full');
P_dis2 = sdpvar(T,N,'full');
P_curt2= sdpvar(T,N,'full');
E2     = sdpvar(T+1,N,'full');
y_ch2  = binvar(T,N,'full');
y_dis2 = binvar(T,N,'full');
z2     = binvar(T,N,'full');
theta1_ID = sdpvar(T,N,'full');
theta2_ID = sdpvar(T,N,'full');
theta3_ID = sdpvar(T,N,'full');

F12_ID = sdpvar(T,N,'full');
F23_ID = sdpvar(T,N,'full');
F13_ID = sdpvar(T,N,'full');

for s = 1:N
    C = [C, E2(1,s)==E0, E2(T+1,s)==Ef];
    C = [C, 0<=E2(:,s); E2(:,s)<=E_max];
    C = [C, 0<=P_curt2(:,s); P_curt2(:,s)<=RESa(:,s)];
    C = [C, -P_grid_max<=m_ID(:,s); m_ID(:,s)<=P_grid_max];
    C = [C, 0<=P_ch2(:,s); P_ch2(:,s)<=y_ch2(:,s)*P_ch_max];
    C = [C, 0<=P_dis2(:,s); P_dis2(:,s)<=y_dis2(:,s)*P_dis_max];
    C = [C, y_ch2(:,s) + y_dis2(:,s) <= 1];

    for t = 2:T
        C = [C, -P_ramp <= (P_dis2(t,s)-P_ch2(t,s)) - (P_dis2(t-1,s)-P_ch2(t-1,s)); 
            (P_dis2(t,s)-P_ch2(t,s)) - (P_dis2(t-1,s)-P_ch2(t-1,s))<= P_ramp];
    end
C = [C, z2(1,s) == 0];

for t = 2:T
    C = [C, z2(t,s) >= (y_ch2(t,s) - y_dis2(t,s)) - (y_ch2(t-1,s) - y_dis2(t-1,s))];
    C = [C, z2(t,s) >= (y_ch2(t-1,s) - y_dis2(t-1,s)) - (y_ch2(t,s) - y_dis2(t,s))];
end


for t = 1:T
    C = [C, ...
            E2(t+1,s) == E2(t,s) + eta_ch*P_ch2(t,s)*dt - (1/eta_dis)*P_dis2(t,s)*dt];
       
        C = [C, ...
            F12_ID(t,s) == (theta1_ID(t,s) - theta2_ID(t,s))/X12, ...
            F23_ID(t,s) == (theta2_ID(t,s) - theta3_ID(t,s))/X23, ...
            F13_ID(t,s) == (theta1_ID(t,s) - theta3_ID(t,s))/X13];
       
        C = [C, -Fmax12 <= F12_ID(t,s); F12_ID(t,s) <= Fmax12];
        C = [C, -Fmax23 <= F23_ID(t,s); F23_ID(t,s) <= Fmax23];
        C = [C, -Fmax13 <= F13_ID(t,s); F13_ID(t,s) <= Fmax13];
        
        C = [C, -(m_DA(t) + m_ID(t,s))    == F12_ID(t,s) + F13_ID(t,s), ...
             RESa(t,s) - P_curt2(t,s) == -F12_ID(t,s) + F23_ID(t,s), ...
             P_dis2(t,s) - P_ch2(t,s) == -F13_ID(t,s) - F23_ID(t,s)];
end
    
    % Scenario-specific slack bus:
    C = [C, theta1_ID(:,s) == 0];
end

switch_penalty2 = lambda_switch * sum(sum(z2 .* repmat(p',T,1)));

rev_ID  = dt * (p' * sum(m_ID .* ID, 1)');
deg_ID  = gamma_t * dt * (p' * sum(P_ch2 + P_dis2,1)');
curt_ID = C_curt * dt * (p' * sum(P_curt2,1)');

profit = (rev_DA + rev_ID) - (deg_DA + deg_ID) - (curt_DA + curt_ID) ...
         - switch_penalty1 - switch_penalty2;

%% === Optimization ===
optimize(C, -profit, ops);

EP_val = value(profit);
fprintf('Expected Profit = %.2f EUR\n', EP_val);

mDA_val    = value(m_DA);
mID_val    = value(m_ID);
E1_val     = value(E1);
E2_val     = value(E2);
Pch2_val   = value(P_ch2);
Pdis2_val  = value(P_dis2);
Pcurt1_val = value(P_curt1);
Pcurt2_val = value(P_curt2);

%% === Stats ===
Pch_mean   = mean(Pch2_val, 2);
Pdis_mean  = mean(Pdis2_val, 2);
Pcurt_mean = mean(Pcurt2_val, 2);

Pch_lo   = min(Pch2_val, [], 2);
Pch_hi   = max(Pch2_val, [], 2);
Pdis_lo  = min(Pdis2_val, [], 2);
Pdis_hi  = max(Pdis2_val, [], 2);
Pcurt_lo = min(Pcurt2_val, [], 2);
Pcurt_hi = max(Pcurt2_val, [], 2);

%Compute mean ID flows and DA flows
F12_DA_val = value(F12_DA);
F23_DA_val = value(F23_DA);
F13_DA_val = value(F13_DA);

F12_ID_val = value(F12_ID);
F23_ID_val = value(F23_ID);
F13_ID_val = value(F13_ID);

F12_mean = mean(F12_ID_val,2);
F23_mean = mean(F23_ID_val,2);
F13_mean = mean(F13_ID_val,2);

t = (1:T)';

%% === FIGURE 1: DA & ID Trades ===
figure; hold on; box on; grid on;
area(t, max(mean(mID_val,2),0), 'FaceColor',[0.8 1 0.8], 'EdgeColor','none','DisplayName','Positive ID trades (sell)');
area(t, min(mean(mID_val,2),0), 'FaceColor',[1 0.8 0.8], 'EdgeColor','none','DisplayName','Negative ID trades (buy)');
plot(t, mDA_val,'r','LineWidth',2.0,'DisplayName','DA commitments');
plot(t, mean(mID_val,2),'b','LineWidth',2.0,'DisplayName','ID adjustments (mean)');
legend('Location','best');
xlabel('t / h'); ylabel('P / MW');
xticks(0:24);


%% === FIGURE 2: RES Forecast vs Scenario Band ===
figure; hold on; box on; grid on;
fill([t;flipud(t)], [min(RESa,[],2); flipud(max(RESa,[],2))], [0.80 0.90 1.00], 'EdgeColor','none','DisplayName','Scenario band');
plot(t, mean(RESa,2),'b','LineWidth',1.8,'DisplayName','RES mean');
plot(t, RESf,'r--','LineWidth',1.8,'DisplayName','RES forecast');
legend('Location','best');
xlabel('t / h'); ylabel('P / MW');
xticks(0:24);


%% === FIGURE: Battery Charging / Discharging (Correct Bands) ===
figure; hold on; box on; grid on;
set(gcf,'Renderer','opengl');

% Compute negative discharge band properly
dis_lo_plot = -Pdis_hi;
dis_hi_plot = -Pdis_lo;

% Discharge band (below zero)
fill([t; flipud(t)], ...
     [dis_lo_plot; flipud(dis_hi_plot)], ...
     [1.0 0.75 0.75], ...
     'EdgeColor','none','FaceAlpha',0.65,...
     'DisplayName','Discharge band');

% Charge band (above zero)
fill([t; flipud(t)], ...
     [Pch_lo; flipud(Pch_hi)], ...
     [0.75 0.85 1.0], ...
     'EdgeColor','none','FaceAlpha',0.55,...
     'DisplayName','Charge band');

% Mean curves
plot(t, Pch_mean,'b','LineWidth',1.8,'DisplayName','Mean charge');
plot(t, -Pdis_mean,'r','LineWidth',1.8,'DisplayName','Mean discharge');

xlabel('t / h');
ylabel('P / MW');
xticks(0:24);
legend('Location','best');



%% === FIGURE 4: SoC Evolution ===
figure; hold on; box on; grid on;
fill([t;flipud(t)], [min(E2_val(2:end,:),[],2); flipud(max(E2_val(2:end,:),[],2))], ...
    [0.95 0.9 1], 'EdgeColor','none','DisplayName','ID SoC band');
plot(0:T, E1_val,'r','LineWidth',1.6,'DisplayName','DA SoC');
plot(t, mean(E2_val(2:end,:),2),'b','LineWidth',1.8,'DisplayName','Mean SoC');
legend('Location','best');
xlabel('t / h');
ylabel('E / MWh');
xticks(0:24);
ylim([0 E_max]);


%% === FIGURE 5: Curtailment ===
figure; hold on; box on; grid on;
fill([t;flipud(t)], [Pcurt_lo;flipud(Pcurt_hi)], [1.0 0.93 0.8], 'EdgeColor','none','DisplayName','Curtailment band');
plot(t, Pcurt_mean,'Color',[0.85 0.45 0.0],'LineWidth',1.8,'DisplayName','Mean curtailment');
plot(t, Pcurt1_val,'k--','LineWidth',1.4,'DisplayName','DA curtailment');
legend('Location','best');
xlabel('t / h');
ylabel('P_{curt} / MW');
xticks(0:24);


%========== Congestion =======
%% === FIGURE: Transmission Line Flows & Congestion (Thesis Version) ===
figure; hold on; box on; grid on;

h12 = plot(t, F12_mean,'r','LineWidth',1.9,'DisplayName','F_{12} mean');
h23 = plot(t, F23_mean,'b','LineWidth',1.9,'DisplayName','F_{23} mean');
h13 = plot(t, F13_mean,'k','LineWidth',1.9,'DisplayName','F_{13} mean');
yline(Fmax12,'r--','LineWidth',1.1,'DisplayName','F_{12} limits');
yline(Fmax23,'b--','LineWidth',1.1,'DisplayName','F_{23} limits');
yline(Fmax13,'k--','LineWidth',1.1,'DisplayName','F_{13} limits');
yline(-Fmax12,'r--','LineWidth',1.1,'DisplayName','F{12} max limits');
yline(-Fmax23,'b--','LineWidth',1.1,'DisplayName','F{23} max limits');
yline(-Fmax13,'k--','LineWidth',1.1,'DisplayName','F{13} max limits');
xlabel('t / h');
ylabel('F / MW');
xticks(0:24);
legend('Location','best');
set(gca,'FontSize',12);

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

