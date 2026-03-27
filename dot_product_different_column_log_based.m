function y = dot_product_different_column_log_based(A, B, log_lut, antilog_lut, fraclen, wrdlen)
% Explicit case-wise log-based multiplication for debugging
% Handles A of size (4x1), (4x2), (4x3), or (4x4)
% and B of size (1x1), (2x1), (3x1), or (4x1)

    % Convert A, B to double column form if needed
    A = double(A);
    B = double(B);

    [rowsA, colsA] = size(A);

    % Ensure A has 4 rows
    if rowsA ~= 4
        error('A must have 4 rows');
    end

    % Ensure B matches column count
    if length(B) ~= colsA
        error('Length of B must match number of columns of A');
    end

    % Fixed-point scaling
    A_fi = round(A * 2^fraclen);
    B_fi = round(B * 2^fraclen);

    % Clip LUT indices safely
    A_idx = max(1, min(length(log_lut), abs(A_fi) + 1));
    B_idx = max(1, min(length(log_lut), abs(B_fi) + 1));

    % Get log values
   log_A = reshape(log_lut(A_idx(:)), size(A_idx));

   log_B = reshape(log_lut(B_idx(:)), size(B_idx));


    % Sign tracking
    sign_A = sign(A_fi);
    sign_B = sign(B_fi);

    % Initialize output
    y_terms = zeros(4, 1);

    % ===== CASE 1: 4x1 =====
    if colsA == 1
      %  disp('Case: 4x1');
        log_sum = log_A' + log_B;  % element-wise addition
        idx = round(log_sum * 2^fraclen) + 131073;
        idx = max(1, min(length(antilog_lut), idx));
        y_terms = antilog_lut(idx) ;
        sign_terms = (sign_A .* sign_B) ;
        y_terms = y_terms' .* sign_terms;
        y = y_terms;

    % ===== CASE 2: 4x2 =====
    elseif colsA == 2
     %   disp('Case: 4x2');
       log_sum = log_A + log_B.';
        log_sum_fi = round(log_sum * 2^fraclen);
         log_sum_idx = max(1, min(length(antilog_lut), (log_sum_fi) + 131073));
          antilog_sum = reshape(antilog_lut(log_sum_idx(:)), size(log_sum_idx));
       sign_matrix = sign_A .* sign_B.';
       antilog_sign = antilog_sum .* sign_matrix;
      y = sum(antilog_sign, 2); % sum columns → 4x1 output



       

    % ===== CASE 3: 4x3 =====
    % ===== CASE 3: 4x3 =====
elseif colsA == 3
   % disp('Case: 4x3');

    % Log-domain addition (broadcast B across columns of A)
    log_sum = log_A + log_B.';     % log_A: 4x3, log_B.' : 1x3 → 4x3

    % Fixed-point conversion
    log_sum_fi = round(log_sum * 2^fraclen);

    % LUT index calculation
    offset = 131073;
    log_sum_idx = log_sum_fi + offset;

    % Clip indices to valid antilog LUT range
    log_sum_idx = max(1, min(length(antilog_lut), log_sum_idx));

    % Lookup antilog values elementwise
    antilog_sum = reshape(antilog_lut(log_sum_idx(:)), size(log_sum_idx));

    % Sign handling (elementwise multiply)
    sign_matrix = sign_A .* sign_B.';   % 4x3 .* 1x3 → 4x3
    antilog_sign = antilog_sum .* sign_matrix;  % 4x3

    % Column-wise sum → final 4x1 output
    y = sum(antilog_sign, 2);


    % ===== CASE 4: 4x4 =====
    elseif colsA == 4
   % disp('Case: 4x4');

    % Log-domain addition (elementwise)
    % log_A: 4x4, log_B.' : 1x4 → 4x4
    log_sum = log_A + log_B.';

    % Fixed-point conversion
    log_sum_fi = round(log_sum * 2^fraclen);

    % LUT index calculation
    offset = 131073;
    log_sum_idx = log_sum_fi + offset;

    % Clip indices to valid range of antilog LUT
    log_sum_idx = max(1, min(length(antilog_lut), log_sum_idx));

    % Lookup antilog values elementwise
    antilog_sum = reshape(antilog_lut(log_sum_idx(:)), size(log_sum_idx));

    % Sign handling
    sign_matrix = sign_A .* sign_B.';   % 4x4 .* 1x4 → 4x4
    antilog_sign = antilog_sum .* sign_matrix;  % 4x4

    % Column-wise sum → 4x1 output
    y = sum(antilog_sign, 2);


    else
        error('Only supports A of size 4x1 to 4x4');
    end
end

