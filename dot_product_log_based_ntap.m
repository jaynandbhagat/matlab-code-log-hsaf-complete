function y = dot_product_log_based_ntap(A, B, log_lut, antilog_lut, fraclen, wrdlen)
% General log-based dot-product for n-tap FIR
% A : n x k
% B : k x 1
% y : n x 1

    % Convert to double
    A = double(A);
    B = double(B);

    [n, k] = size(A);

    % Dimension check
    if length(B) ~= k
        error('Length of B must match number of columns of A');
    end

    % -------------------------------
    % Fixed-point scaling
    % -------------------------------
    A_fi = round(A * 2^fraclen);
    B_fi = round(B * 2^fraclen);

    % -------------------------------
    % LUT index generation
    % -------------------------------
    A_idx = abs(A_fi) + 1;
    B_idx = abs(B_fi) + 1;

    % Clip indices
    A_idx = max(1, min(length(log_lut), A_idx));
    B_idx = max(1, min(length(log_lut), B_idx));

    % -------------------------------
    % Log-domain values
    % -------------------------------
    log_A = reshape(log_lut(A_idx(:)), size(A_idx)); % n x k
    log_B = reshape(log_lut(B_idx(:)), size(B_idx)); % k x 1

    % -------------------------------
    % Sign handling
    % -------------------------------
    sign_A = sign(A_fi);   % n x k
    sign_B = sign(B_fi);   % k x 1

    % -------------------------------
    % Log-domain multiplication
    % -------------------------------
    log_sum = log_A + log_B.';    % n x k

    % Fixed-point log sum
    log_sum_fi = round(log_sum * 2^fraclen);

    % LUT index for antilog
    offset = 131073;
    log_sum_idx = log_sum_fi + offset;

    % Clip antilog LUT indices
    log_sum_idx = max(1, min(length(antilog_lut), log_sum_idx));

    % -------------------------------
    % Antilog lookup
    % -------------------------------
    antilog_sum = reshape(antilog_lut(log_sum_idx(:)), size(log_sum_idx));

    % -------------------------------
    % Apply sign and accumulate
    % -------------------------------
    sign_matrix = sign_A .* sign_B.';   % n x k
    antilog_sign = antilog_sum .* sign_matrix;

    % Final FIR output
    y = sum(antilog_sign, 2);           % n x 1

end