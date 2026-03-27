function [error, log_s_vec,log_c_u_w_vmm_mul_vec,log_s_vec_sign,log_c_u_w_vmm_mul_vec_sign,log_s_vec_zero, log_c_u_w_vmm_mul_vec_zero,U_vec, j_vec] = ...
    log_based_hsaf_fixed(x, d, w, q, U_vec,  j_vec, log_s_vec,log_c_u_w_vmm_mul_vec, log_s_vec_sign,log_c_u_w_vmm_mul_vec_sign, log_s_vec_zero, log_c_u_w_vmm_mul_vec_zero,...
    par, fraclen, lut_fraclen, wrdlen, log_lut, antilog_lut,log_acc_lut)
    Q_t = 4 ;
    Q = par.Q;
    delX = par.delX ;
   
     C = par.C;
    P = par.P;
 u_vec = zeros(P+1,1);
  
    u_vec(P+1) = 1;

     x_fi = x .* 2^(fraclen);
    x_fi = nearest(x_fi);
    x = x_fi .* 2^(-fraclen);
    if(overflow_underflow_det(x,fraclen,wrdlen))
        x
    end
    d_fi = d .* 2^(fraclen);
    d_fi = nearest(d_fi);
    if(overflow_underflow_det(d,fraclen,wrdlen))
        d
    end
    w_fi = w .* 2^(fraclen);
    w_fi = nearest(w_fi);
    if(overflow_underflow_det(w,fraclen,wrdlen))
        w
    end

      log_s_vec_fi = log_s_vec .* 2^(fraclen);
    log_s_vec_fi = nearest(log_s_vec_fi);
    if(overflow_underflow_det(log_s_vec,fraclen,wrdlen))
        log_s_vec
    end
    %  log_c_u_w_vmm_mul_vec_fi = log_c_u_w_vmm_mul_vec .* 2^(fraclen);
    % log_c_u_w_vmm_mul_vec_fi = nearest(log_c_u_w_vmm_mul_vec_fi);
    % if(overflow_underflow_det(log_c_u_w_vmm_mul_vec,fraclen,wrdlen))
    %     log_c_u_w_vmm_mul_vec
    % end
   
%     j_vec == j
    % For log-based HSAF, w doesn't have bias term, so use w directly
    
 

    u = x/delX - floor(x/delX);
    j = floor(x/delX) + (Q-1)/2;
%     if(j<0)
%         disp(x)
%         j=0;
%         u_vec = zeros(P+1,1);
%     elseif(j > Q)
%         disp(x);
%         j = 9;
%         u_vec = zeros(P+1,1);
%     else
        j_vec = [j, j_vec(1:end-1)];

        %u_vec = [u,1]';
        u_vec(P) = u;
        for p_ind = 2:P
%             u_vec = [u^p_ind; u_vec];
            u_vec(P-p_ind+1) = u^p_ind;
        end
%     end

    U_vec = [u_vec, U_vec(:,1:end-1)];

    
    s_c = u_vec'*C; % 1*4 matrix
    log_fraclen = 12;
   w_vmm = w;
    c_U_vec = C'*U_vec(:,j_vec==j) ;
     c_U_vec_fi = c_U_vec .* 2^(fraclen);
    c_U_vec_fi = nearest(c_U_vec_fi);
    if(overflow_underflow_det(c_U_vec,fraclen,wrdlen))
        c_U_vec
    end

    % log_c_U_vec        = zeros(1,length(c_U_vec));
    %     log_c_U_vec = log_acc_lut(abs(c_U_vec_fi) + 1); 
    % log_c_U_vec(2:end) = log_acc_lut(abs(c_U_vec_fi(2:end)) + 1);
    % log_c_U_vec(1)     = log_lut(abs(c_U_vec_fi(1)) + 1);
    % log_c_U_vec_sign = sign(c_U_vec_fi);
    % log_c_U_vec_zero = (c_U_vec_fi == 0);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    % log_c_U_vec_fi = log_c_U_vec' .* 2^(fraclen);
    % log_c_U_vec_fi = nearest(log_c_U_vec_fi);
    % if(overflow_underflow_det(log_c_U_vec,fraclen,wrdlen))
    %     log_c_U_vec
    % end
    w_vmm_fi = w_vmm(j_vec==j)' .* 2^(fraclen);
     w_vmm_fi = nearest(w_vmm_fi);
      log_w_vmm = log_lut(abs(w_vmm_fi) + 1);
    log_w_vmm_fraclen = fraclen;
    log_w_vmm_fi = log_w_vmm .* 2^(log_w_vmm_fraclen);
    log_w_vmm_fi = nearest(log_w_vmm_fi);
    log_w_vmm_fraclen = fraclen;
    if(overflow_underflow_det(log_w_vmm,fraclen,wrdlen))
        log_w_vmm
    end
   
    

   %c_u_w_vmm_mul = dot_product_different_column_log_based(c_U_vec, w_vmm(j_vec==j)',log_lut,antilog_lut,fraclen,wrdlen);
   c_u_w_vmm_mul = dot_product_log_based_ntap(c_U_vec, w_vmm(j_vec==j)',log_lut,antilog_lut,fraclen,wrdlen);
      c_u_w_vmm_mul_fi = c_u_w_vmm_mul .* 2^(fraclen);
     c_u_w_vmm_mul_fi = nearest(c_u_w_vmm_mul_fi);
      c_u_w_vmm_mul_sign_det = sign(c_u_w_vmm_mul_fi);
    c_u_w_vmm_mul_zero_det = (c_u_w_vmm_mul_fi == 0);
    % log_c_u_w_vmm_mul_fraclen = fraclen;
    % log_c_u_w_vmm_mul = c_u_w_vmm_mul_fi * 2^(-log_c_u_w_vmm_mul_fraclen);
    % log_c_u_w_vmm_mul_fraclen = fraclen;
    % log_c_u_w_vmm_mul_fi = log_c_u_w_vmm_mul * 2^(log_c_u_w_vmm_mul_fraclen);
    % log_c_u_w_vmm_mul_fi = nearest(log_c_u_w_vmm_mul_fi);
    % if(overflow_underflow_det(log_c_u_w_vmm_mul,fraclen,wrdlen))
    %     log_c_u_w_vmm_mul
    % end

    % c_u_w_vmm_mul = antilog_lut(log_c_u_w_vmm_mul_fi + 131073);
   
  % log_c_u_vec_zero_horizontal = log_c_u_vec_zero' ;
  % log_c_u_vec_sign_horizontal = log_c_u_vec_sign' ;
  %   zero_det = (w_vmm_fi == 0) |   log_c_u_vec_zero_horizontal(1:length(w)-1) ;
  %   sign_det = sign(w_vmm_fi) .*  log_c_u_vec_sign_horizontal(1:length(w)-1) ;
  % 
  %    c_u_w_vmm_mul(zero_det) = 0;
  %    c_u_w_vmm_mul(sign_det == -1) = -c_u_w_vmm_mul(sign_det == -1);
  % 
  % c_u_w_vmm_mul_fraclen = fraclen;
  %   c_u_w_vmm_mul_fi = c_u_w_vmm_mul * 2^(c_u_w_vmm_mul_fraclen);
  %   c_u_w_vmm_mul_fi = sign(c_u_w_vmm_mul_fi).*floor(abs(c_u_w_vmm_mul_fi));
  % 
  %   if(overflow_underflow_det(c_u_w_vmm_mul,fraclen,wrdlen))
  %       c_u_w_vmm_mul
  %   end
  %   c_u_w_vmm_mul = c_u_w_vmm_mul_fi * 2^(-c_u_w_vmm_mul_fraclen);
  %  c_u_w_vmm_mul = c_u_w_vmm_mul(:) ;
 log_c_u_w_vmm_mul_vec = [c_u_w_vmm_mul, log_c_u_w_vmm_mul_vec(:,1:end-1)];

 log_c_u_w_vmm_mul_vec_sign = [c_u_w_vmm_mul_sign_det, log_c_u_w_vmm_mul_vec_sign(:,1:end-1)];
  log_c_u_w_vmm_mul_vec_zero = [c_u_w_vmm_mul_zero_det, log_c_u_w_vmm_mul_vec_zero(:,1:end-1)];
 % 
   % log_s_vec_fi = zeros(1, length(w) + Q_t);


   


    % Compute s using log-based dot product
    s_val = dot_product_log_based(s_c', q(j+1:j+P+1), log_lut, antilog_lut, fraclen, wrdlen);

    % Convert s to fixed-point
    s_val_fi = s_val * 2^(fraclen);
    s_val_fi = nearest(s_val_fi);
     if(overflow_det(s_val(2:end),log_fraclen,wrdlen))
        s_val
     end
    % Compute log of s (not x!)
    % log_c_u_w_vmm_mul = log_acc_lut(abs(c_u_w_vmm_mul_fi) + 1);
    % log_c_u_w_vmm_mul_sign = sign(c_u_w_vmm_mul_fi);
    % log_c_u_w_vmm_mul_zero = (c_u_w_vmm_mul_fi == 0);

    %  log_c_u_w_vmm_mul_fi = log_c_u_w_vmm_mul .* 2^(fraclen);
    % log_c_u_w_vmm_mul_fi = nearest(log_c_u_w_vmm_mul_fi);
    % if(overflow_underflow_det(log_c_u_w_vmm_mul,fraclen,wrdlen))
    %     log_c_u_w_vmm_mul
    % end

     log_s_val = log_acc_lut(abs(s_val_fi) + 1);
    log_s_val_sign = sign(s_val_fi);
    log_s_val_zero = (s_val_fi == 0);

     log_s_val_fi = log_s_val .* 2^(fraclen);
    log_s_val_fi = nearest(log_s_val_fi);
    if(overflow_underflow_det(log_s_val,fraclen,wrdlen))
        log_s_val
    end

    log_s_vec_fi = [log_s_val_fi, log_s_vec_fi(1:end-1)];
   
    log_s_vec = log_s_vec_fi .* 2^(-fraclen);
    
    log_s_vec_sign = [log_s_val_sign, log_s_vec_sign(1:end-1)];
   
    log_s_vec_zero = [log_s_val_zero, log_s_vec_zero(1:end-1)];
    

     


    log_w = log_lut(abs(w_fi) + 1);
    log_w_fraclen = fraclen;
    log_w_fi = log_w .* 2^(log_w_fraclen);
    log_w_fi = nearest(log_w_fi);
    log_w_fraclen = fraclen;
    if(overflow_underflow_det(log_w,fraclen,wrdlen))
        log_w
    end
    log_w = log_w_fi .* 2^-log_w_fraclen;

    % FIR filter: y = w(1)*s(i) + w(2)*s(i-1) + ... + w(L)*s(i-L+1)
    log_y_fi = log_w_fi + [0, log_s_vec_fi(1:length(w)-1)];
    log_y_fraclen = fraclen;
    log_y = log_y_fi * 2^(-log_y_fraclen);
    log_y_fraclen = fraclen;
    log_y_fi = log_y * 2^(log_y_fraclen);
    log_y_fi = nearest(log_y_fi);
    if(overflow_underflow_det(log_y,fraclen,wrdlen))
        log_y
    end

     y_terms = antilog_lut(log_y_fi + 131073);
%     y_terms = 2.^(log_y);

    zero_det = (w_fi == 0) | [0, log_s_vec_zero(1:length(w)-1)];
    sign_det = sign(w_fi) .* [1, log_s_vec_sign(1:length(w)-1)];

    y_terms(zero_det) = 0;
    y_terms(sign_det == -1) = -y_terms(sign_det == -1);

    y_terms_fraclen = fraclen;
    y_terms_fi = y_terms * 2^(y_terms_fraclen);
    y_terms_fi = sign(y_terms_fi).*floor(abs(y_terms_fi));
    y_terms_fraclen = fraclen;
    if(overflow_underflow_det(y_terms,fraclen,wrdlen))
        y_terms
    end
    y_terms = y_terms_fi * 2^(-y_terms_fraclen);

     y_fi = sum(y_terms_fi);        
    y_fraclen = fraclen;
    y = y_fi * 2^(-y_fraclen);
    if(overflow_underflow_det(y,fraclen,wrdlen))
        y
    end

    error_fi = d_fi - y_fi;
    error_fraclen = fraclen;
    error = error_fi * 2^(-error_fraclen);
    error_fraclen = fraclen;
    error_fi = error * 2^(error_fraclen);
    error_fi = nearest(error_fi);
    if(overflow_underflow_det(error,fraclen,wrdlen))
        error
    end

end


