

function [w_upd,q_upd] = LogHSAF_weight_update_fxd(w, error, log_s_vec,log_c_u_w_vmm_mul_vec, log_s_vec_zero, log_c_u_w_vmm_mul_vec_zero,log_s_vec_sign,log_c_u_w_vmm_mul_vec_sign,U_vec,j_vec,q, log_par, fraclen, wrdlen,  log_lut, antilog_lut,log_acc_lut)

 mu = log_par.mu_w_HSAFLMS;
    mu_q = log_par.mu_q_HSAFLMS;
     C = log_par.C;
       P = log_par.P;
      u_vec = zeros(P+1,1);
       u_vec(P+1) = 1;
  
   w_vmm = w;
    j = j_vec(1);
%     j_vec == j
    % For log-based HSAF, w doesn't have bias term, so use w directly
     q_fi = q .* 2^(fraclen);
    q_fi = nearest(q_fi);
    q_upd_fi = q_fi ;
    
     error_q_fi = error .* 2^(fraclen) * mu_q;
    error_q_fi = nearest(error_q_fi);

     % c_U_vec = C'*U_vec(:,j_vec==j) ;
     % c_U_vec_fi = c_U_vec .* 2^(fraclen);
     c_u_w_vmm_mul_ext = log_c_u_w_vmm_mul_vec(:, 1);
      c_u_w_vmm_mul_zero_det = log_c_u_w_vmm_mul_vec_zero(:, 1);
       c_u_w_vmm_mul_sign_det = log_c_u_w_vmm_mul_vec_sign(:, 1);


     % c_u_w_vmm_mul = dot_product_different_column_log_based(c_U_vec, w_vmm(j_vec==j)',log_lut,antilog_lut,fraclen,wrdlen);
      c_u_w_vmm_mul_fi = c_u_w_vmm_mul_ext .* 2^(fraclen);
     c_u_w_vmm_mul_fi = nearest(c_u_w_vmm_mul_fi);
     log_c_u_w_vmm_mul = log_lut(abs(c_u_w_vmm_mul_fi) + 1);

    %   c_u_w_vmm_mul_sign_det = sign(c_u_w_vmm_mul_fi);
    % c_u_w_vmm_mul_zero_det = (c_u_w_vmm_mul_fi == 0);
     log_c_u_w_vmm_mul_fi = log_c_u_w_vmm_mul .* 2^(fraclen);
    log_c_u_w_vmm_mul_fi = nearest(log_c_u_w_vmm_mul_fi);
    if(overflow_underflow_det(log_c_u_w_vmm_mul,fraclen,wrdlen))
        log_c_u_w_vmm_mul
    end
    %
    %  log_c_u_w_vmm_mul_vec_fi = log_c_u_w_vmm_mul_vec .* 2^(fraclen);
    % log_c_u_w_vmm_mul_vec_fi = nearest(log_c_u_w_vmm_mul_vec_fi);
 %     log_c_u_w_vmm_mul_vec = [c_u_w_vmm_mul, log_c_u_w_vmm_mul_vec(:,1:end-1)];
 % 
 % log_c_u_w_vmm_mul_vec_sign = [c_u_w_vmm_mul_sign_det, log_c_u_w_vmm_mul_vec_sign(:,1:end-1)];
 %  log_c_u_w_vmm_mul_vec_zero = [c_u_w_vmm_mul_zero_det, log_c_u_w_vmm_mul_vec_zero(:,1:end-1)];
 % 

     log_error_q = log_lut(abs(error_q_fi) + 1);
    log_error_q_fraclen = fraclen;
    log_error_q_fi = log_error_q * 2^(log_error_q_fraclen);
    log_error_q_fi = nearest(log_error_q_fi);
    log_error_q_fraclen = fraclen;
    if(overflow_underflow_det(log_error_q,fraclen,wrdlen))
        log_error_q
    end
    log_error_q = log_error_q_fi * 2^(-log_error_q_fraclen);

     % log_c_u_w_vmm_mul_ext_fi =  log_c_u_w_vmm_mul_vec_fi(:,j_vec==j);

      log_c_u_w_vmm_mul_mu_err_q_fi = log_c_u_w_vmm_mul_fi + repmat(log_error_q_fi, size(log_c_u_w_vmm_mul_fi));
    log_c_u_w_vmm_mul_mu_err_q_fraclen = fraclen;
    log_c_u_w_vmm_mul_mu_err_q = log_c_u_w_vmm_mul_mu_err_q_fi .* 2^(-log_c_u_w_vmm_mul_mu_err_q_fraclen);
    log_c_u_w_vmm_mul_mu_err_q_fraclen = fraclen;
    log_c_u_w_vmm_mul_mu_err_q_fi = log_c_u_w_vmm_mul_mu_err_q .* 2^(log_c_u_w_vmm_mul_mu_err_q_fraclen);
    log_c_u_w_vmm_mul_mu_err_q_fi = nearest(log_c_u_w_vmm_mul_mu_err_q_fi);
    log_c_u_w_vmm_mul_mu_err_q = log_c_u_w_vmm_mul_mu_err_q_fi .* 2^(-log_c_u_w_vmm_mul_mu_err_q_fraclen);
    if(overflow_underflow_det(log_c_u_w_vmm_mul_mu_err_q,fraclen,wrdlen))
        log_c_u_w_vmm_mul_mu_err_q
    end


     log_c_u_w_vmm_mul_mu_err_q_fi(log_c_u_w_vmm_mul_mu_err_q_fi<-131072) = -131072;
    c_u_w_vmm_mul_mu_err_q = antilog_lut(log_c_u_w_vmm_mul_mu_err_q_fi + 131073);
    c_u_w_vmm_mul_mu_err_q = c_u_w_vmm_mul_mu_err_q' ;
%     g_vec_mu_err(abs(log_g_vec_mu_err_fi)>131072) = 0;
%     g_vec_mu_err = 2.^(log_g_vec_mu_err);
% log_c_u_w_vmm_mul_zero_ext = log_c_u_w_vmm_mul_zero(:,j_vec==j);
%     log_c_u_w_vmm_mul_sign_ext = log_c_u_w_vmm_mul_sign(:,j_vec==j);
    

    
    zero_det = (error_q_fi == 0) |  c_u_w_vmm_mul_zero_det;
    sign_det = sign(error_q_fi) .* c_u_w_vmm_mul_sign_det;

    c_u_w_vmm_mul_mu_err_q(zero_det) = 0;
    c_u_w_vmm_mul_mu_err_q(sign_det == -1) = -c_u_w_vmm_mul_mu_err_q(sign_det == -1);

     c_u_w_vmm_mul_mu_err_q_fraclen = fraclen;
    c_u_w_vmm_mul_mu_err_q_fi = c_u_w_vmm_mul_mu_err_q * 2^(c_u_w_vmm_mul_mu_err_q_fraclen);
    c_u_w_vmm_mul_mu_err_q_fi = sign(c_u_w_vmm_mul_mu_err_q_fi).*floor(abs(c_u_w_vmm_mul_mu_err_q_fi));
    c_u_w_vmm_mul_mu_err_q_fraclen = fraclen;
    c_u_w_vmm_mul_mu_err_q = c_u_w_vmm_mul_mu_err_q_fi * 2^(-c_u_w_vmm_mul_mu_err_q_fraclen);
    if(overflow_underflow_det(c_u_w_vmm_mul_mu_err_q,fraclen,wrdlen))
        c_u_w_vmm_mul_mu_err_q
    end

      q_upd_fi(j+1:j+P+1) = q_fi(j+1:j+P+1) + c_u_w_vmm_mul_mu_err_q_fi ;
     q_upd_fraclen = fraclen;
    q_upd = q_upd_fi * 2^(-q_upd_fraclen);
    q_upd_fraclen = fraclen;
    q_upd_fi = q_upd * 2^(q_upd_fraclen);
    q_upd_fi = nearest(q_upd_fi);
    q_upd = q_upd_fi * 2^(-q_upd_fraclen);
    if(overflow_det(q_upd,fraclen,wrdlen))
        q_upd
    end
  

     
    w_fi = w .* 2^(fraclen);
    w_fi = nearest(w_fi);

    error_fi = error .* 2^(fraclen) * mu;
    error_fi = nearest(error_fi);

    log_s_vec_fi = log_s_vec .* 2^(fraclen);
    log_s_vec_fi = nearest(log_s_vec_fi);

%     error_fi

    log_error = log_lut(abs(error_fi) + 1);
    log_error_fraclen = fraclen;
    log_error_fi = log_error * 2^(log_error_fraclen);
    log_error_fi = nearest(log_error_fi);
    log_error_fraclen = fraclen;
    if(overflow_underflow_det(log_error,fraclen,wrdlen))
        log_error
    end
    log_error = log_error_fi * 2^(-log_error_fraclen);

% log_error_fi
    % Method 1: Extract L elements from log_s_vec (no prepending 0 since no bias term)
    log_s_vec_ext_fi = [0, log_s_vec_fi(1:length(w)-1)];

   
    log_s_vec_zero_ext = [0, log_s_vec_zero(1:length(w)-1)];
    log_s_vec_sign_ext = [1, log_s_vec_sign(1:length(w)-1)];


     log_s_vec_mu_err_fi = log_s_vec_ext_fi + repmat(log_error_fi, size(log_s_vec_ext_fi));
    log_s_vec_mu_err_fraclen = fraclen;
    log_s_vec_mu_err = log_s_vec_mu_err_fi .* 2^(-log_s_vec_mu_err_fraclen);
    log_s_vec_mu_err_fraclen = fraclen;
    log_s_vec_mu_err_fi = log_s_vec_mu_err .* 2^(log_s_vec_mu_err_fraclen);
    log_s_vec_mu_err_fi = nearest(log_s_vec_mu_err_fi);
    log_s_vec_mu_err = log_s_vec_mu_err_fi .* 2^(-log_s_vec_mu_err_fraclen);
    if(overflow_underflow_det(log_s_vec_mu_err,fraclen,wrdlen))
        log_s_vec_mu_err
    end

    log_s_vec_mu_err_fi(log_s_vec_mu_err_fi<-131072) = -131072;
    s_vec_mu_err = antilog_lut(log_s_vec_mu_err_fi + 131073);
%     g_vec_mu_err(abs(log_g_vec_mu_err_fi)>131072) = 0;
%     g_vec_mu_err = 2.^(log_g_vec_mu_err);
    
    zero_det = (error_fi == 0) |log_s_vec_zero_ext;
    sign_det = sign(error_fi) .* log_s_vec_sign_ext;

    s_vec_mu_err(zero_det) = 0;
    s_vec_mu_err(sign_det == -1) = -s_vec_mu_err(sign_det == -1);

    s_vec_mu_err_fraclen = fraclen;
    s_vec_mu_err_fi = s_vec_mu_err * 2^(s_vec_mu_err_fraclen);
    s_vec_mu_err_fi = sign(s_vec_mu_err_fi).*floor(abs(s_vec_mu_err_fi));
    s_vec_mu_err_fraclen = fraclen;
    s_vec_mu_err = s_vec_mu_err_fi * 2^(-s_vec_mu_err_fraclen);
    if(overflow_underflow_det(s_vec_mu_err,fraclen,wrdlen))
        s_vec_mu_err
    end

 
    w_upd_fi = w_fi + s_vec_mu_err_fi ;
    w_upd_fraclen = fraclen;
    w_upd = w_upd_fi * 2^(-w_upd_fraclen);
    w_upd_fraclen = fraclen;
    w_upd_fi = w_upd * 2^(w_upd_fraclen);
    w_upd_fi = nearest(w_upd_fi);
    if(overflow_underflow_det(w_upd,fraclen,wrdlen))
        w_upd
    end
    w_upd = w_upd_fi * 2^(-w_upd_fraclen);
%     g_vec_mu_err_fi(1:80)
end

 