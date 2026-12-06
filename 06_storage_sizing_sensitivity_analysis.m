# storage sizing sensitivity analysis
clear; clc;
fprintf('\n=== Running storage sizing sensitivity analysis ===\n');


DA0  = load_vec('C:\Users\ASUS\Dropbox\PC\Downloads\MATLAB_files_and_Master_thesis\MSc_Thesis_MATLAB_Code_and_Data_Meet_Joshi\Code_and_Data\Data\DA_clean.mat',  {'DA_vec','DA'});
ID0  = load_vec('C:\Users\ASUS\Dropbox\PC\Downloads\MATLAB_files_and_Master_thesis\MSc_Thesis_MATLAB_Code_and_Data_Meet_Joshi\Code_and_Data\Data\ID_clean.mat',  {'ID_vec','ID'});
RESf = load_vec('C:\Users\ASUS\Dropbox\PC\Downloads\MATLAB_files_and_Master_thesis\MSc_Thesis_MATLAB_Code_and_Data_Meet_Joshi\Code_and_Data\Data\RESf_clean.mat', {'RESf_vec','RESf'});
RESa_mean = load_vec('C:\Users\ASUS\Dropbox\PC\Downloads\MATLAB_files_and_Master_thesis\MSc_Thesis_MATLAB_Code_and_Data_Meet_Joshi\Code_and_Data\Data\RESa_clean.mat',{'RESa_vec','RESa','RESa_mean'});

T = min([numel(DA0),numel(ID0),numel(RESf)]);
DA0 = DA0(1:T); ID0 = ID0(1:T); RESf = RESf(1:T);
dt = 0.25; fprintf('T=%d intervals, dt=%.2fh\n',T,dt);

%% --- Plant & Market Parameters (base values) ---
cap = 10;                           % MW scale
RESf = RESf / max(abs(RESf)) * cap; % normalize
eta = 0.95; gamma_t = 1e-3; c_curt = 300;
E0_frac = 0.5; Ef_frac = 0.5;
P_mkt = 1.5*cap;
N = 40; rng(42);

%% --- Uncertainty Settings ---
sigma = 0.6;     % Forecast error
alpha = 60;      % Price volatility [€/MWh]
fprintf('σ = %.2f , α = %.0f €/MWh\n', sigma, alpha);

%% --- Storage size scaling ---
scales = [0.5 1.0 1.5 2.0];         % scaling factors for battery capacity
profits = zeros(length(scales),1);

for k = 1:length(scales)
    scale = scales(k);
    fprintf('\nRunning with storage scaling factor = %.1f\n', scale);

    % Scaled parameters
    Emax = 4*cap*scale;
    Pch = 0.5*cap*scale;
    Pdis = 0.5*cap*scale;
    E0 = E0_frac*Emax;
    Ef = Ef_frac*Emax;

    % Scenario generation
    RESa = RESf .* (1 + sigma*randn(T,N)); RESa = max(0, RESa);
    ID   = ID0 + alpha*randn(T,N); ID = min(max(ID, -500), 1000);

    % Decision variables
    mDA = sdpvar(T,1);  Pch1=sdpvar(T,1);  Pdis1=sdpvar(T,1);
    Pcurt1=sdpvar(T,1); E1=sdpvar(T+1,1);
    mID = sdpvar(T,N,'full'); Pch2=sdpvar(T,N,'full');
    Pdis2=sdpvar(T,N,'full'); Pcurt2=sdpvar(T,N,'full'); E2=sdpvar(T+1,N,'full');

    % Constraints
    C = [E1(1)==E0, E1(T+1)==Ef, ...
         0<=E1; E1<=Emax, 0<=Pch1; Pch1<=Pch, 0<=Pdis1; Pdis1<=Pdis, ...
         0<=Pcurt1; Pcurt1<=RESf, -P_mkt<=mDA; mDA<=P_mkt];
    for t=1:T
        C = [C, mDA(t)==RESf(t)+Pdis1(t)-Pch1(t)-Pcurt1(t), ...
                 E1(t+1)==E1(t)+eta*Pch1(t)*dt-(1/eta)*Pdis1(t)*dt];
    end

    C = [C, E2(1,:)==E0, E2(T+1,:)==Ef, ...
         0<=E2; E2<=Emax, 0<=Pch2; Pch2<=Pch, 0<=Pdis2; Pdis2<=Pdis, ...
         0<=Pcurt2, Pcurt2<=repmat(RESf,1,N), -P_mkt<=mID; mID<=P_mkt];
    for s=1:N
        C = [C, Pcurt2(:,s)<=RESa(:,s)];
        for t=1:T
            C = [C, mDA(t)+mID(t,s)==RESa(t,s)+Pdis2(t,s)-Pch2(t,s)-Pcurt2(t,s), ...
                     E2(t+1,s)==E2(t,s)+eta*Pch2(t,s)*dt-(1/eta)*Pdis2(t,s)*dt];
        end
    end

    % Objective
    revDA = sum(mDA.*DA0)*dt;
    revID = mean(sum(mID.*ID,1))*dt;
    deg   = gamma_t*dt*(sum(Pch1+Pdis1)+mean(sum(Pch2+Pdis2,1)));
    curt  = c_curt*dt*(sum(Pcurt1)+mean(sum(Pcurt2,1)));
    profit = revDA + revID - (deg + curt);

    % Solve
    opt = sdpsettings('solver','gurobi','verbose',0);
    optimize(C,-profit,opt);
    profits(k) = value(profit);
end

%% --- Plot Results ---
figure('Color','w');
plot(scales, profits, '-o', 'LineWidth', 1.8);
grid on; box on;
xlabel('Storage Capacity Scaling Factor / -');
ylabel('Π / €');
set(gca,'FontSize',12);

%% --- Display Table ---
fprintf('\n=== Storage Sizing Sensitivity ===\n');
T = table(scales', profits, 'VariableNames', {'ScalingFactor','ExpectedProfit_EUR'});
disp(T);

%% --- Helper Function ---
function v = load_vec(filepath, possible_names)
    S = load(filepath);
    fields = fieldnames(S);
    found = '';
    for k = 1:numel(possible_names)
        if isfield(S, possible_names{k})
            found = possible_names{k}; break;
        end
    end
    if isempty(found), found = fields{1}; end
    x = S.(found);
    if istable(x)
        vars = x.Properties.VariableNames;
        idx = find(contains(lower(vars),{'mw','price','value'}),1);
        col = x.(vars{idx});
    else
        col = x;
    end
    v = double(col(:));
end
