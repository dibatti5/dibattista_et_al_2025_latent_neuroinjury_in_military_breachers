functions {
  vector derived_cut_points(vector p) {
    int K = num_elements(p);
    vector[K - 1] c;
    real cum_sum = 0;
    for (k in 1:(K - 1)) {
      cum_sum += p[k];
      c[k] = logit(cum_sum);
    }
    return c;
  }
}

data {
  int<lower=1> N;
  int K_bio;
  int K_rpq;
  int<lower=1> B; // number of biomarkers
  int<lower=1> Q; // number of questions in RPQ
  int<lower=1> NB; // number of nback tests
  vector[N] age;
  array[N, B] int<lower=1, upper=K_bio> bio; 
  array[N, Q] int<lower=1, upper=K_rpq> rpq; 
  array[N, NB] real nback_prime;
  array[N] int group;
}

transformed data {
  real base_age = 33;  // hard-coded reference age
}


parameters {
  //biomarkers
  array[B] simplex[K_bio] p_bio; // category probs
  vector[B] beta_bio_nd; // nd effects
  vector[B] beta_age_bio;
  
  //rpq
  array[Q] simplex[K_rpq] p_rpq; // category probs
  vector<lower = 0>[Q] beta_rpq_nd; // nd effects
  vector[Q] beta_age_rpq;
  
  //memory
  vector[NB] alpha_nb_intercept;
  vector[NB] beta_age_mem;
  vector<upper = 0>[NB] beta_nb_nd;
  vector<lower = 0>[NB] sig_nb;
  cholesky_factor_corr[NB] Lcorr;
  
  //nd
  vector[N] nd;
  real alpha_intercept;
  real beta_group;
}

transformed parameters {
  
  //nd
  vector[N] mu_nd;
  for (i in 1:N){
    mu_nd[i] = alpha_intercept;
    if (group[i] == 1)
    mu_nd[i] += beta_group;
  }
  
 //biomarkers
  array[B] ordered[K_bio - 1] cut_points_bio;
  
  for (b in 1:B) {
   cut_points_bio[b] = derived_cut_points(p_bio[b]);
   }
   
 matrix[N, B] mu_bio;
 for (i in 1:N) {
  for (b in 1:B) {
    mu_bio[i, b] = beta_bio_nd[b] * nd[i] 
                   + beta_age_bio[b] * (age[i] - base_age);  
    }
   }    

 //rpq 
  array[Q] ordered[K_rpq - 1] cut_points_rpq;
  
  for (q in 1:Q) {
   cut_points_rpq[q] = derived_cut_points(p_rpq[q]);
   }

 matrix[N, Q] mu_rpq;
 for (i in 1:N) {
  for (q in 1:Q) {
    mu_rpq[i, q] =  beta_rpq_nd[q] * nd[i]
                    + beta_age_rpq[q] * (age[i] - base_age); 
    }
   }    
}

model {
  // priors //
  
   //biomarkers 
   for (b in 1:B) {
   p_bio[b] ~ dirichlet(rep_vector(2, K_bio));
   beta_bio_nd[b] ~ normal(0, 1/2.57);
   beta_age_bio[b] ~ normal(0, 1/2.32);
   }
   
   //rpq
    for (q in 1:Q) {
   p_rpq[q] ~ dirichlet(rep_vector(2, K_rpq));
   beta_rpq_nd[q] ~ normal(0, 1/2.57);
   beta_age_rpq[q] ~ normal(0, 1/2.32);
   }
   
   //memory
   alpha_nb_intercept[1] ~ normal(4, 1/2.32);
   alpha_nb_intercept[2] ~ normal(3, 1/2.32);
   alpha_nb_intercept[3] ~ normal(1.5, 1/2.32);
   beta_age_mem ~ normal(0, 1/2.32);
   beta_nb_nd ~ normal(0, 1/2.57);
   sig_nb ~ exponential(1);
   Lcorr ~ lkj_corr_cholesky(2);
   
   //nd
  alpha_intercept ~ normal(0, 0.3/2.32); 
  beta_group ~ normal(0, 1/2.32);
  
  // likelihood //
  //nd
  nd ~ normal(mu_nd, 1);

  //biomarkers
   for (b in 1:B) {
    for (i in 1:N) {
     bio[i, b] ~ ordered_logistic(mu_bio[i, b], cut_points_bio[b]);
      }
     }

  //rpq
    for (q in 1:Q) {
     for (i in 1:N) {
      rpq[i, q] ~ ordered_logistic(mu_rpq[i, q], cut_points_rpq[q]);
       }
      }
   
   //memory
   for (i in 1:N) {
    vector[NB] mu_i = alpha_nb_intercept 
                      + nd[i] * beta_nb_nd
                      + (age[i] - base_age) * beta_age_mem;
    vector[NB] y_i;
    for (n in 1:NB) y_i[n] = nback_prime[i, n];                 
    y_i ~ multi_normal_cholesky(mu_i, diag_pre_multiply(sig_nb, Lcorr));
}
}

generated quantities {
  array[N, B] int y_pred_bio;

  for (b in 1:B) {
    for (i in 1:N) {
      y_pred_bio[i, b] = ordered_logistic_rng(mu_bio[i, b], cut_points_bio[b]);
      }
    }
    
  array[N, Q] int y_pred_rpq;

  for (q in 1:Q) {
    for (i in 1:N) {
      y_pred_rpq[i, q] = ordered_logistic_rng(mu_rpq[i, q], cut_points_rpq[q]);
      }
    }
    
   matrix[N, NB] y_pred_mem;
   matrix[NB, NB] L_Sigma = diag_pre_multiply(sig_nb, Lcorr);
   for (i in 1:N) {
     vector[NB] mu_i = alpha_nb_intercept 
                      + nd[i] * beta_nb_nd
                      + (age[i] - base_age) * beta_age_mem;
    y_pred_mem[i] = to_row_vector(multi_normal_cholesky_rng(mu_i, L_Sigma));
  }
  corr_matrix[NB] R_nb = multiply_lower_tri_self_transpose(Lcorr);

 // Marginalized group probabilities for Biomarkers and RPQ
 int R_pop = 500;                     // MC reps per group per draw
  array[B, 2, 3] real P_bio_grp = rep_array(0.0, B, 2, K_bio);  // [b,g,category]
  array[Q, 2, 3] real P_rpq_grp = rep_array(0.0, Q, 2, K_rpq);

  // set at avg age.
  real age_shift_pop = 0;             

  for (b in 1:B) {
    for (g in 0:1) {
      int gi = g + 1;                  // index 1 or 2
      vector[3] acc = [0,0,0]';
      for (r in 1:R_pop) {
        real NDg = normal_rng(alpha_intercept + beta_group * g, 1);  // ND ~ N(mu_g, 1)
        real eta = beta_bio_nd[b] * NDg + beta_age_bio[b] * age_shift_pop;
        // one draw → tabulate (MC approximates category probs)
        int y = ordered_logistic_rng(eta, cut_points_bio[b]);  // 1..3
        acc[y] += 1;
      }
      for (k in 1:3) P_bio_grp[b, gi, k] = acc[k] / R_pop;
    }
  }

  for (q in 1:Q) {
    for (g in 0:1) {
      int gi = g + 1;
      vector[3] acc = [0,0,0]';
      for (r in 1:R_pop) {
        real NDg = normal_rng(alpha_intercept + beta_group * g, 1);
        real eta = beta_rpq_nd[q] * NDg + beta_age_rpq[q] * age_shift_pop;
        int y = ordered_logistic_rng(eta, cut_points_rpq[q]);
        acc[y] += 1;
      }
      for (k in 1:3) P_rpq_grp[q, gi, k] = acc[k] / R_pop;
    }
  }
}
  

