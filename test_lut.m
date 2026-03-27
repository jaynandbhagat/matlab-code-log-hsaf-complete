% Test script to understand LUT dimensions
log_lut12 = load('data/LUT/log_mitchell_lut_Q4_12_no_rnd.mat');
log_lut12 = [0, log_lut12.log_mitchell_lut];
anti log_lut12 = load("data/LUT/antilog_mitchell_lut_Q6_12.mat");
antilog_lut12 = antilog_lut12.antilog_lut12;
log_acc_lut12 = log_lut12;

% Test a single index
test_index = 1000;
result = log_acc_lut12(test_index);
disp(['Size of result: ' num2str(size(result))]);
disp(['Result value: ' num2str(result)]);
