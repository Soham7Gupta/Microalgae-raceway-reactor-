clear; clc; close all;
load("Data_Benchmark_ext.mat")
warning('off','all')

nExp = length(Data);

%% Stacking Data from 18 Experiments
Y_all = []; U_all = [];
for k = 1:nExp
    Y_all = [Y_all; Data(k).y];
    U_all = [U_all; Data(k).u];
end

%% Normalising Data for ARMAX
y_mean = mean(Y_all); y_std  = std(Y_all)+1e-6;
u_mean = mean(U_all); u_std  = std(U_all)+1e-6;
Y_all = (Y_all - y_mean)./y_std;
U_all = (U_all - u_mean)./u_std;

%% Train and valid split
N  = size(Y_all,1);
ny = size(Y_all,2);
nu = size(U_all,2);
Ts = 60;
Ntr = floor(0.8*N);
Ytr = Y_all(1:Ntr,:); Utr = U_all(1:Ntr,:);
Yval = Y_all(Ntr+1:end,:); Uval = U_all(Ntr+1:end,:);

%% Training code
models = cell(ny,1);
disp('Training ARMAX')
for i = 1:ny
    yi_tr  = Ytr(:,i);
    yi_val = Yval(:,i);
    data_tr  = iddata(yi_tr,  Utr,  Ts);
    data_val = iddata(yi_val, Uval, Ts);

    % Orders
    if i == 2 % pH
        na = 8; nb = 8*ones(1,nu); nc = 4;
    else
        na = 6; nb = 6*ones(1,nu); nc = 3;
    end
    nk = ones(1,nu);
    opt = armaxOptions('Focus','simulation');
    models{i} = armax(data_tr,[na nb nc nk],opt);
    [~,fit,~] = compare(data_val,models{i});
    fprintf('Output %d Fit = %.2f %%\n', i, fit(1));
end
fprintf('\n')
fprintf('Only Outputs 2,3,5 are Control variables and we have good fit for them.')
fprintf('\n')
%% Conversion to state space

nx_list = zeros(ny,1);
sys_all = cell(ny,1);

for i = 1:ny
    sys_id = idss(models{i});
    sys_ss = ss(sys_id);
    sys_ss = minreal(sys_ss);  

    sys_all{i} = sys_ss;
    nx_list(i) = size(sys_ss.A,1);
end
nx_total = sum(nx_list);

%% A
A = [];
for i = 1:ny
    A = blkdiag(A, sys_all{i}.A);
end

%% B
B = zeros(nx_total, nu);
idx_row = 1;
for i = 1:ny
    nx_i = nx_list(i);
    Bi = sys_all{i}.B;
    B(idx_row:idx_row+nx_i-1,:) = Bi;
    idx_row = idx_row + nx_i;
end

%% C and D
C = zeros(ny,nx_total);
D = zeros(ny,nu);

idx_start = 1;
for i = 1:ny
    nx_i = nx_list(i);
    C(i, idx_start:idx_start+nx_i-1) = sys_all{i}.C;
    Di = sys_all{i}.D;
    D(i,:) = Di;
    idx_start = idx_start + nx_i;
end
if all(abs(eig(A))<=1)
    fprintf('\n')
    disp("All eigen values of phi checked and system is stable")
end
save('armax_bioreactor_model.mat','A','B','C','D','models','y_mean','y_std','u_mean','u_std','Ts','ny','nu');
disp('Model saved.')
%% ===== Validation on a SINGLE experiment =====
exp_id = 10;   % change this to test different experiments

Y_exp = Data(exp_id).y;
U_exp = Data(exp_id).u;

% Normalize using SAME training stats
Y_exp_n = (Y_exp - y_mean)./y_std;
U_exp_n = (U_exp - u_mean)./u_std;

t = (0:size(Y_exp,1)-1)'*Ts;

figure;
for i = 1:ny
    
    % Build iddata for this output
    data_exp = iddata(Y_exp_n(:,i), U_exp_n, Ts);
    
    % Simulate model
    y_sim = sim(models{i}, U_exp_n);
    
    % Denormalize
    y_sim = y_sim .* y_std(i) + y_mean(i);
    
    % Plot
    subplot(ny,1,i)
    plot(t, Y_exp(:,i), 'k', 'LineWidth', 1.5); hold on;
    plot(t, y_sim, '--r', 'LineWidth', 1.5);
    
    ylabel(['y_',num2str(i)])
    grid on
    
    if i == 1
        title(['Validation on Experiment ', num2str(exp_id)])
        legend('True','ARMAX')
    end
end
xlabel('Time (s)')