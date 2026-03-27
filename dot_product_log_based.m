function y = dot_product_log_based(A, B, log_lut, antilog_lut, fraclen, wrdlen)
% LOG-BASED DOT PRODUCT USING LUTs
% A, B: column or row vectors of equal length

    % Ensure both are column vectors
    A = A(:);
    B = B(:);

    % Check lengths
    if length(A) ~= length(B)
        error('Vector lengths must match');
    end

    % Fixed-point scaling
    A_fi = round(A * 2^fraclen);
    B_fi = round(B * 2^fraclen);

    % Clip indices to valid LUT range before accessing
    A_idx = max(1, min(length(log_lut), abs(A_fi) + 1));
    B_idx = max(1, min(length(log_lut), abs(B_fi) + 1));

    % Compute log-domain representations
    log_A = log_lut(A_idx);
    log_B = log_lut(B_idx);

    % Sign tracking
    sign_terms = sign(A_fi) .* sign(B_fi);

    % Add logs (log-domain multiplication)
    log_sum_terms = log_A + log_B;

    % Convert log-sum to fixed-point for LUT indexing
    log_sum_terms_fi = round(log_sum_terms * 2^fraclen);

    % Create LUT indices (offset for antilog LUT: add 131073)
    idx = log_sum_terms_fi + 131073;

    % Clip to valid LUT range
    idx = max(1, min(length(antilog_lut), idx));

    % Lookup from antilog LUT
    y_terms = antilog_lut(idx);

    % Handle zero cases
    zero_det = (A_fi == 0) | (B_fi == 0);
    y_terms(zero_det) = 0;

    % Apply sign
    y_terms = y_terms' .* sign_terms;

    % Final dot product (sum all terms)
    y = sum(y_terms);
end
