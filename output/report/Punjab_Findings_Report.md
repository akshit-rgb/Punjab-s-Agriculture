# Punjab Paddy-Subsidy, Groundwater Depletion & Industrial Stagnation Report (2014–2026)

## 1. Hypotheses Scorecard
| hypothesis | test | n_obs | df | statistic | std_err | ci95_low | ci95_high | p_value | p_formatted | stars | verdict |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| H1: Anthropogenic Depletion | Partial Corr (GWL vs Paddy | CHIRPS) | 141 | 138 | 0.1799 | — | 0.01439 | 0.3358 | 0.03282 | 0.0328 | ** | Supported |
| H2: Seasonal Grid Crowding-Out | Two-Way Panel FE (Dry x AP Load) | 1833 | 1,677 | -0.01932 | 0.02259 | -0.06359 | 0.02495 | 0.3925 | 0.3925 | ns | Partially Supported |
| H3: Structural De-industrialization | SLM Low-VIF Beta (AP Subsidy -> NTL CAGR) | 141 | 131 | 0.02933 | 0.006244 | 0.01709 | 0.04157 | 2.632e-06 | <0.0001 | *** | Not Supported |
| H4: Fiscal Repurposing Viability | ICRIER 50:50 Net State Gain (Rs Cr @ 30%/35k) | 36 | — | 496.8 | — | 290.3 | 825.8 | — | Deterministic | nan | Supported |

## 2. Agro-Climatic Zonal & Mann-Kendall Trends
| series | n | trend | tau | p_value | sens_slope | df | ci95_low | ci95_high | bh_fdr_q | stars |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| CGWB_Mean_GWL_m | 30 | increasing | 0.9402 | 3.36e-13 | 0.5374 | — | — | — | 1.176e-12 | *** |
| CHIRPS_Monsoon_Anomaly_pct | 13 | no trend | 0.2051 | 0.3601 | 1.099 | — | — | — | 0.4201 | ns |
| GRACE_LWE_Thickness_cm | 106 | decreasing | -0.6579 | 0 | -0.4067 | — | — | — | 0 | *** |
| VIIRS_FebMar_Baseline | 13 | increasing | 0.8205 | 0.0001213 | 0.912 | — | — | — | 0.0002122 | *** |
| VIIRS_JunJul_Peak | 13 | increasing | 0.8718 | 4.359e-05 | 1.01 | — | — | — | 0.0001017 | *** |
| PartialCorr_mean_gwl_m_vs_paddy_share_ctrl_CHIRPS | 141 | positive | 0.1799 | 0.03282 | — | 138 | 0.01439 | 0.3358 | 0.04595 | ** |
| PartialCorr_depletion_slope_m_yr_vs_paddy_share_ctrl_CHIRPS | 141 | positive | 0.02821 | 0.7398 | — | 138 | -0.1383 | 0.1932 | 0.7398 | ns |

## 3. Industrial Hub Multi-Buffer Diagnostics (0–2, 2–5, 5–10 km)
| hub_name | ring | ring_area_km2 | paddy_share_pct | mean_gwl_m | ap_subsidy_rs_per_paddy_ha | substation_count | substation_density_per_100km2 | viirs_junjul_anom | viirs_ntl_cagr_pct |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Ludhiana | 0-2 km | 12.55 | 96.19 | 21.72 | 4.096e+04 | 0 | 0 | -3.419 | 5.905 |
| Ludhiana | 2-5 km | 65.87 | 96.19 | 21.78 | 4.106e+04 | 5 | 7.591 | -3.419 | 5.905 |
| Ludhiana | 5-10 km | 235.2 | 96.19 | 18.94 | 3.572e+04 | 10 | 4.251 | -3.419 | 5.905 |
| Mandi Gobindgarh | 0-2 km | 12.55 | 97.26 | 21.05 | 4.079e+04 | 0 | 0 | -1.563 | 5.905 |
| Mandi Gobindgarh | 2-5 km | 65.87 | 97.11 | 20.31 | 3.928e+04 | 3 | 4.555 | -1.563 | 5.905 |
| Mandi Gobindgarh | 5-10 km | 235.2 | 97.14 | 19.03 | 3.659e+04 | 1 | 0.4251 | -1.563 | 5.905 |
| Jalandhar | 0-2 km | 12.55 | 94.61 | 26.53 | 5.014e+04 | 0 | 0 | -3.081 | 5.514 |
| Jalandhar | 2-5 km | 65.87 | 94.61 | 26.3 | 4.971e+04 | 1 | 1.518 | -3.081 | 5.514 |
| Jalandhar | 5-10 km | 235.2 | 94.57 | 25.06 | 4.738e+04 | 1 | 0.4251 | -3.081 | 5.514 |
| Mohali | 0-2 km | 12.55 | 91.07 | 18.03 | 3.121e+04 | 0 | 0 | -3.461 | 7.541 |
| Mohali | 2-5 km | 65.87 | 91.07 | 18.12 | 3.141e+04 | 2 | 3.036 | -3.461 | 7.541 |
| Mohali | 5-10 km | 235.2 | 91.23 | 20.22 | 3.604e+04 | 0 | 0 | -3.461 | 7.541 |
| Amritsar | 0-2 km | 12.55 | 96.2 | 17.17 | 1.999e+04 | 0 | 0 | -4.045 | 3.738 |
| Amritsar | 2-5 km | 65.87 | 96.2 | 17.15 | 1.996e+04 | 3 | 4.555 | -4.045 | 3.738 |
| Amritsar | 5-10 km | 235.2 | 96.2 | 16.02 | 1.861e+04 | 4 | 1.7 | -4.045 | 3.738 |
| Bathinda | 0-2 km | 12.55 | 94.25 | 10.04 | 2,794 | 0 | 0 | -0.8323 | 6.101 |
| Bathinda | 2-5 km | 65.87 | 94.25 | 10.27 | 2,876 | 1 | 1.518 | -0.8323 | 6.101 |
| Bathinda | 5-10 km | 235.2 | 94.25 | 11.32 | 3,274 | 0 | 0 | -0.8323 | 6.101 |

## 4. Spatial Autocorrelation & Econometric Models
| pair | x_var | y_var | weights | n_obs | moran_I | p_sim | stars | n_HH | n_HL | n_LH | n_LL | n_sig_raw05 | n_sig_fdr05 | n_HH_fdr05 | n_LL_fdr05 | bh_fdr_q_global |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| a | ap_subsidy_rs_per_paddy_ha | viirs_ntl_cagr_pct | Queen | 141 | 0.4314 | 0.001 | *** | 21 | 0 | 4 | 22 | 47 | 18 | 7 | 10 | 0.003 |
| a | ap_subsidy_rs_per_paddy_ha | viirs_ntl_cagr_pct | KNN6 | 141 | 0.4277 | 0.001 | *** | 25 | 1 | 3 | 31 | 60 | 39 | 14 | 22 | 0.003 |
| b | ap_power_mu | viirs_junjul_anom | Queen | 141 | -0.01453 | 0.44 | ns | 1 | 4 | 5 | 10 | 20 | 0 | 0 | 0 | 0.44 |
| b | ap_power_mu | viirs_junjul_anom | KNN6 | 141 | -0.05774 | 0.197 | ns | 2 | 3 | 7 | 8 | 20 | 0 | 0 | 0 | 0.33 |
| c | mean_gwl_m | mfg_emp_chg_05_13 | Queen | 141 | 0.05719 | 0.221 | ns | 7 | 9 | 7 | 10 | 33 | 12 | 4 | 2 | 0.33 |
| c | mean_gwl_m | mfg_emp_chg_05_13 | KNN6 | 141 | 0.04598 | 0.275 | ns | 8 | 12 | 9 | 16 | 45 | 24 | 3 | 8 | 0.33 |

| spec | outcome | model | n_obs | df_resid | r2_or_pr2 | adj_r2 | aic | log_lik | max_vif | bp_stat | bp_p | jb_stat | jb_p | moran_res_I | moran_res_p | lm_lag_p | lm_error_p | rlm_lag_stat | rlm_lag_p | rlm_error_stat | rlm_error_p | preferred_spec |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Full | Y1_Industrial_NTL_CAGR | OLS | 141 | 127 | 0.5642 | 0.5195 | 419.1 | -195.6 | 19.92 | 14.6 | 0.3327 | 2.238 | 0.3266 | 0.3548 | 3.11e-14 | 1.045e-15 | 4.707e-10 | 26.2 | 3.076e-07 | 0.6533 | 0.4189 | SLM |
| Full | Y1_Industrial_NTL_CAGR | SLM | 141 | 126 | 0.7571 | — | 355.8 | -162.9 | 19.92 | — | — | — | — | — | — | — | — | — | — | — | — | SLM |
| Full | Y1_Industrial_NTL_CAGR | SEM | 141 | 126 | 0.3022 | — | 335.7 | -153.8 | 19.92 | — | — | — | — | — | — | — | — | — | — | — | — | SLM |
| Full | Y2_JunJul_Radiance_Dip | OLS | 141 | 127 | 0.9203 | 0.9121 | -176 | 102 | 19.92 | 160.3 | 1.681e-27 | 110.2 | 1.197e-24 | 0.4565 | 1.874e-21 | 6.079e-05 | 1.107e-15 | 0.5812 | 0.4459 | 48.73 | 2.931e-12 | SEM |
| Full | Y2_JunJul_Radiance_Dip | SLM | 141 | 126 | 0.9287 | — | -188.7 | 109.4 | 19.92 | — | — | — | — | — | — | — | — | — | — | — | — | SEM |
| Full | Y2_JunJul_Radiance_Dip | SEM | 141 | 126 | 0.9099 | — | -244.9 | 136.5 | 19.92 | — | — | — | — | — | — | — | — | — | — | — | — | SEM |
| LowVIF | Y1_Industrial_NTL_CAGR | OLS | 141 | 129 | 0.5365 | 0.497 | 423.8 | -199.9 | 3.007 | 14.28 | 0.2181 | 2.38 | 0.3043 | 0.3624 | 6.616e-14 | 1.54e-16 | 1.977e-10 | 28.83 | 7.895e-08 | 1.203 | 0.2728 | SLM |
| LowVIF | Y1_Industrial_NTL_CAGR | SLM | 141 | 128 | 0.7508 | — | 356.8 | -165.4 | 3.007 | — | — | — | — | — | — | — | — | — | — | — | — | SLM |
| LowVIF | Y1_Industrial_NTL_CAGR | SEM | 141 | 128 | 0.2554 | — | 341.3 | -158.7 | 3.007 | — | — | — | — | — | — | — | — | — | — | — | — | SLM |
| LowVIF | Y2_JunJul_Radiance_Dip | OLS | 141 | 129 | 0.9152 | 0.908 | -171.4 | 97.69 | 3.007 | 147.4 | 4.955e-26 | 91.46 | 1.382e-20 | 0.5022 | 5.489e-24 | 1.604e-05 | 1.176e-18 | 0.3677 | 0.5443 | 59.5 | 1.225e-14 | SEM |
| LowVIF | Y2_JunJul_Radiance_Dip | SLM | 141 | 128 | 0.9253 | — | -186.1 | 106 | 3.007 | — | — | — | — | — | — | — | — | — | — | — | — | SEM |
| LowVIF | Y2_JunJul_Radiance_Dip | SEM | 141 | 128 | 0.9084 | — | -248.2 | 136.1 | 3.007 | — | — | — | — | — | — | — | — | — | — | — | — | SEM |

## 5. Top 10 Policy Repurposing Blocks & 3x3 Sensitivity
| block_uid | block_name | district_name | paddy_ha | mean_gwl_m | ap_subsidy_crore | ap_subsidy_rs_per_paddy_ha | gw_saved_mcm | state_share_cost_cr | net_state_fiscal_impact_cr | gw_saved_mcm_per_cr |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 3532 | Garhshankar (2) | Hoshiarpur | 1.996e+04 | 21.06 | 78.27 | 3.922e+04 | 71.85 | 10.48 | 9.724 | 6.857 |
| 6953 | Kharar | Sahibzada Ajit Singh Nagar | 1.323e+04 | 32.07 | 81.69 | 6.176e+04 | 47.62 | 6.944 | 14.14 | 6.857 |
| 3589 | Malerkotla (2) | Sangrur | 2.819e+04 | 33.74 | 166.1 | 5.892e+04 | 101.5 | 14.8 | 28.07 | 6.857 |
| 2388 | Jalandhar - I (1) | Jalandhar | 1.557e+04 | 26.53 | 78.07 | 5.014e+04 | 56.05 | 8.174 | 11.98 | 6.857 |
| 891 | Patiala (1) | Patiala | 2.916e+04 | 27.29 | 140.8 | 4.829e+04 | 105 | 15.31 | 21.04 | 6.857 |
| 5315 | Samana | Patiala | 3.175e+04 | 30.3 | 151.5 | 4.773e+04 | 114.3 | 16.67 | 22.45 | 6.857 |
| 5512 | Shahkot (2) | Jalandhar | 1.82e+04 | 23.8 | 84.91 | 4.666e+04 | 65.51 | 9.553 | 12.36 | 6.857 |
| 152 | Amloh | Fatehgarh Sahib | 2.06e+04 | 22.43 | 90.09 | 4.372e+04 | 74.17 | 10.82 | 12.44 | 6.857 |
| 2996 | Fatehgarh Sahib (2) | Fatehgarh Sahib | 1.739e+04 | 21.42 | 70.45 | 4.05e+04 | 62.62 | 9.132 | 9.052 | 6.857 |
| 1876 | Garhshankar (1) | Hoshiarpur | 2.036e+04 | 21.19 | 80.36 | 3.947e+04 | 73.3 | 10.69 | 10.05 | 6.857 |

| diversion_rate | incentive_rs_per_ha | priority_blocks_n | diverted_paddy_ha | gw_saved_mcm | power_saved_mu | state_power_subsidy_saved_cr | state_share_cost_cr | net_state_fiscal_impact_cr | gw_saved_mcm_per_cr |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.2 | 2.5e+04 | 36 | 1.634e+05 | 1,961 | 1,003 | 617.1 | 204.3 | 412.9 | 9.6 |
| 0.2 | 3.5e+04 | 36 | 1.634e+05 | 1,961 | 1,003 | 617.1 | 286 | 331.2 | 6.857 |
| 0.2 | 4e+04 | 36 | 1.634e+05 | 1,961 | 1,003 | 617.1 | 326.8 | 290.3 | 6 |
| 0.3 | 2.5e+04 | 36 | 2.451e+05 | 2,941 | 1,505 | 925.7 | 306.4 | 619.3 | 9.6 |
| 0.3 | 3.5e+04 | 36 | 2.451e+05 | 2,941 | 1,505 | 925.7 | 428.9 | 496.8 | 6.857 |
| 0.3 | 4e+04 | 36 | 2.451e+05 | 2,941 | 1,505 | 925.7 | 490.2 | 435.5 | 6 |
| 0.4 | 2.5e+04 | 36 | 3.268e+05 | 3,922 | 2,007 | 1,234 | 408.5 | 825.8 | 9.6 |
| 0.4 | 3.5e+04 | 36 | 3.268e+05 | 3,922 | 2,007 | 1,234 | 571.9 | 662.3 | 6.857 |
| 0.4 | 4e+04 | 36 | 3.268e+05 | 3,922 | 2,007 | 1,234 | 653.6 | 580.6 | 6 |

## 6. Visual Outputs
![Scorecard](summary_scorecard.png)