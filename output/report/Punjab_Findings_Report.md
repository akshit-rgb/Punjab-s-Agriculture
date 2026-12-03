# Punjab Paddy-Subsidy, Groundwater Depletion & Industrial Stagnation Report (2014–2026)

## 1. Hypotheses Scorecard
| hypothesis | test | n_obs | df | statistic | std_err | ci95_low | ci95_high | p_value | p_formatted | stars | verdict |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| H1: Anthropogenic Depletion | Partial Corr (GWL vs Paddy | CHIRPS) | 141 | 138 | 0.1799 | — | 0.01439 | 0.3358 | 0.03282 | 0.0328 | ** | Supported |
| H2: Seasonal Grid Crowding-Out | Two-Way Panel FE (Dry x AP Load) | 1833 | 1,678 | -0.002846 | 0.0263 | -0.0544 | 0.04871 | 0.9139 | 0.9139 | ns | Partially Supported |
| H3: Structural De-industrialization | SLM Low-VIF Beta (AP Subsidy -> NTL CAGR) | 141 | 131 | 0.01894 | 0.005429 | 0.008303 | 0.02959 | 0.0004843 | 0.0005 | *** | Not Supported |
| H4: Fiscal Repurposing Viability | ICRIER 50:50 Net State Gain (Rs Cr @ 30%/35k) | 36 | — | 494.6 | — | 288.9 | 822.8 | — | Deterministic | nan | Supported |

## 2. Agro-Climatic Zonal & Mann-Kendall Trends
| series | n | trend | tau | p_value | sens_slope | df | ci95_low | ci95_high | bh_fdr_q | stars |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| CGWB_Mean_GWL_m | 30 | increasing | 0.9402 | 3.36e-13 | 0.5374 | — | — | — | 1.176e-12 | *** |
| CHIRPS_Monsoon_Anomaly_pct | 13 | no trend | 0.2051 | 0.3601 | 1.099 | — | — | — | 0.4201 | ns |
| GRACE_LWE_Thickness_cm | 106 | decreasing | -0.6579 | 0 | -0.4067 | — | — | — | 0 | *** |
| VIIRS_FebMar_Baseline | 13 | increasing | 0.8205 | 0.0001213 | 0.9153 | — | — | — | 0.0002122 | *** |
| VIIRS_JunJul_Peak | 13 | increasing | 0.8718 | 4.359e-05 | 1.01 | — | — | — | 0.0001017 | *** |
| PartialCorr_mean_gwl_m_vs_paddy_share_ctrl_CHIRPS | 141 | positive | 0.1799 | 0.03282 | — | 138 | 0.01439 | 0.3358 | 0.04595 | ** |
| PartialCorr_depletion_slope_m_yr_vs_paddy_share_ctrl_CHIRPS | 141 | positive | 0.02821 | 0.7398 | — | 138 | -0.1383 | 0.1932 | 0.7398 | ns |

## 3. Industrial Hub Multi-Buffer Diagnostics (0–2, 2–5, 5–10 km)
| hub_name | ring | ring_area_km2 | paddy_share_pct | mean_gwl_m | ap_subsidy_rs_per_paddy_ha | substation_count | substation_density_per_100km2 | viirs_junjul_anom | viirs_ntl_cagr_pct |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Ludhiana | 0-2 km | 12.55 | 96.19 | 21.72 | 4.086e+04 | 0 | 0 | -3.419 | 5.905 |
| Ludhiana | 2-5 km | 65.87 | 96.19 | 21.78 | 4.097e+04 | 5 | 7.591 | -3.419 | 5.905 |
| Ludhiana | 5-10 km | 235.2 | 96.19 | 18.94 | 3.563e+04 | 10 | 4.251 | -3.419 | 5.905 |
| Mandi Gobindgarh | 0-2 km | 12.55 | 97.26 | 21.05 | 4.07e+04 | 0 | 0 | -1.563 | 5.905 |
| Mandi Gobindgarh | 2-5 km | 65.87 | 97.11 | 20.31 | 3.919e+04 | 3 | 4.555 | -1.563 | 5.905 |
| Mandi Gobindgarh | 5-10 km | 235.2 | 97.14 | 19.03 | 3.651e+04 | 1 | 0.4251 | -1.563 | 5.905 |
| Jalandhar | 0-2 km | 12.55 | 94.61 | 26.53 | 5.003e+04 | 0 | 0 | -3.081 | 5.514 |
| Jalandhar | 2-5 km | 65.87 | 94.61 | 26.3 | 4.959e+04 | 1 | 1.518 | -3.081 | 5.514 |
| Jalandhar | 5-10 km | 235.2 | 94.57 | 25.06 | 4.727e+04 | 1 | 0.4251 | -3.081 | 5.514 |
| Mohali | 0-2 km | 12.55 | 91.07 | 18.03 | 3.114e+04 | 0 | 0 | -3.555 | 7.911 |
| Mohali | 2-5 km | 65.87 | 91.07 | 18.12 | 3.134e+04 | 2 | 3.036 | -3.555 | 7.911 |
| Mohali | 5-10 km | 235.2 | 91.23 | 20.22 | 3.596e+04 | 0 | 0 | -3.555 | 7.911 |
| Amritsar | 0-2 km | 12.55 | 96.2 | 17.17 | 1.994e+04 | 0 | 0 | -4.045 | 3.738 |
| Amritsar | 2-5 km | 65.87 | 96.2 | 17.15 | 1.992e+04 | 3 | 4.555 | -4.045 | 3.738 |
| Amritsar | 5-10 km | 235.2 | 96.2 | 16.02 | 1.857e+04 | 4 | 1.7 | -4.045 | 3.738 |
| Bathinda | 0-2 km | 12.55 | 94.25 | 10.04 | 3,097 | 0 | 0 | -0.7329 | 6.101 |
| Bathinda | 2-5 km | 65.87 | 94.25 | 10.27 | 3,168 | 1 | 1.518 | -0.7329 | 6.101 |
| Bathinda | 5-10 km | 235.2 | 94.25 | 11.32 | 3,493 | 0 | 0 | -0.7329 | 6.101 |

## 4. Spatial Autocorrelation & Econometric Models
| pair | x_var | y_var | weights | n_obs | moran_I | p_sim | stars | n_HH | n_HL | n_LH | n_LL | n_sig_raw05 | n_sig_fdr05 | n_HH_fdr05 | n_LL_fdr05 | bh_fdr_q_global |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| a | ap_subsidy_rs_per_paddy_ha | viirs_ntl_cagr_pct | Queen | 141 | 0.4962 | 0.001 | *** | 25 | 0 | 4 | 29 | 58 | 26 | 12 | 11 | 0.003 |
| a | ap_subsidy_rs_per_paddy_ha | viirs_ntl_cagr_pct | KNN6 | 141 | 0.4848 | 0.001 | *** | 30 | 1 | 3 | 32 | 66 | 48 | 19 | 26 | 0.003 |
| b | ap_power_mu | viirs_junjul_anom | Queen | 141 | -0.04251 | 0.261 | ns | 1 | 7 | 12 | 8 | 28 | 0 | 0 | 0 | 0.261 |
| b | ap_power_mu | viirs_junjul_anom | KNN6 | 141 | -0.08182 | 0.118 | ns | 1 | 3 | 11 | 7 | 22 | 0 | 0 | 0 | 0.236 |
| c | mean_gwl_m | mfg_emp_chg_05_13 | Queen | 141 | 0.05719 | 0.219 | ns | 7 | 9 | 6 | 8 | 30 | 10 | 3 | 2 | 0.261 |
| c | mean_gwl_m | mfg_emp_chg_05_13 | KNN6 | 141 | 0.04598 | 0.251 | ns | 7 | 13 | 9 | 14 | 43 | 20 | 4 | 4 | 0.261 |

| spec | outcome | model | n_obs | df_resid | r2_or_pr2 | adj_r2 | aic | log_lik | max_vif | bp_stat | bp_p | jb_stat | jb_p | moran_res_I | moran_res_p | lm_lag_p | lm_error_p | rlm_lag_stat | rlm_lag_p | rlm_error_stat | rlm_error_p | preferred_spec |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Full | Y1_Industrial_NTL_CAGR | OLS | 141 | 130 | 0.4866 | 0.4471 | 425.6 | -201.8 | 19.8 | 10.13 | 0.4294 | 8.974 | 0.01126 | 0.3979 | 1.536e-16 | 3.097e-20 | 2.838e-12 | 40.48 | 1.988e-10 | 4.35 | 0.037 | SLM |
| Full | Y1_Industrial_NTL_CAGR | SLM | 141 | 129 | 0.7758 | — | 336.5 | -156.3 | 19.8 | — | — | — | — | — | — | — | — | — | — | — | — | SLM |
| Full | Y1_Industrial_NTL_CAGR | SEM | 141 | 129 | 0.1607 | — | 329.2 | -153.6 | 19.8 | — | — | — | — | — | — | — | — | — | — | — | — | SLM |
| Full | Y2_JunJul_Radiance_Dip | OLS | 141 | 130 | 0.8603 | 0.8495 | -80.11 | 51.05 | 19.8 | 282.1 | 9.521e-55 | 350 | 1.019e-76 | 0.356 | 8.135e-14 | 1.482e-05 | 4.124e-10 | 1.376 | 0.2408 | 21.67 | 3.239e-06 | SEM |
| Full | Y2_JunJul_Radiance_Dip | SLM | 141 | 129 | 0.8779 | — | -95.2 | 59.6 | 19.8 | — | — | — | — | — | — | — | — | — | — | — | — | SEM |
| Full | Y2_JunJul_Radiance_Dip | SEM | 141 | 129 | 0.8484 | — | -121.9 | 71.93 | 19.8 | — | — | — | — | — | — | — | — | — | — | — | — | SEM |
| LowVIF | Y1_Industrial_NTL_CAGR | OLS | 141 | 132 | 0.454 | 0.4209 | 430.3 | -206.1 | 1.983 | 10.98 | 0.203 | 7.783 | 0.02041 | 0.4126 | 1.246e-16 | 5.479e-21 | 4.358e-13 | 40.67 | 1.806e-10 | 4.789 | 0.02864 | SLM |
| LowVIF | Y1_Industrial_NTL_CAGR | SLM | 141 | 131 | 0.7713 | — | 337.2 | -158.6 | 1.983 | — | — | — | — | — | — | — | — | — | — | — | — | SLM |
| LowVIF | Y1_Industrial_NTL_CAGR | SEM | 141 | 131 | 0.1467 | — | 334.4 | -158.2 | 1.983 | — | — | — | — | — | — | — | — | — | — | — | — | SLM |
| LowVIF | Y2_JunJul_Radiance_Dip | OLS | 141 | 132 | 0.85 | 0.8409 | -74.1 | 46.05 | 1.983 | 280.7 | 5.354e-56 | 419.4 | 8.531e-92 | 0.4298 | 8.186e-18 | 1.276e-06 | 4.499e-14 | 0.668 | 0.4138 | 34.15 | 5.112e-09 | SEM |
| LowVIF | Y2_JunJul_Radiance_Dip | SLM | 141 | 131 | 0.8726 | — | -92.85 | 56.42 | 1.983 | — | — | — | — | — | — | — | — | — | — | — | — | SEM |
| LowVIF | Y2_JunJul_Radiance_Dip | SEM | 141 | 131 | 0.8446 | — | -125.5 | 71.75 | 1.983 | — | — | — | — | — | — | — | — | — | — | — | — | SEM |

## 5. Top 10 Policy Repurposing Blocks & 3x3 Sensitivity
| block_uid | block_name | district_name | paddy_ha | mean_gwl_m | ap_subsidy_crore | ap_subsidy_rs_per_paddy_ha | gw_saved_mcm | state_share_cost_cr | net_state_fiscal_impact_cr | gw_saved_mcm_per_cr |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 3532 | Garhshankar (2) | Hoshiarpur | 1.996e+04 | 21.06 | 78.08 | 3.912e+04 | 71.85 | 10.48 | 9.676 | 6.857 |
| 6953 | Kharar | Sahibzada Ajit Singh Nagar | 1.323e+04 | 32.07 | 81.5 | 6.161e+04 | 47.62 | 6.944 | 14.09 | 6.857 |
| 3589 | Malerkotla (2) | Sangrur | 2.819e+04 | 33.74 | 165.7 | 5.878e+04 | 101.5 | 14.8 | 27.97 | 6.857 |
| 2388 | Jalandhar - I (1) | Jalandhar | 1.557e+04 | 26.53 | 77.88 | 5.003e+04 | 56.05 | 8.174 | 11.93 | 6.857 |
| 891 | Patiala (1) | Patiala | 2.916e+04 | 27.29 | 140.5 | 4.818e+04 | 105 | 15.31 | 20.95 | 6.857 |
| 5315 | Samana | Patiala | 3.175e+04 | 30.3 | 151.2 | 4.761e+04 | 114.3 | 16.67 | 22.35 | 6.857 |
| 5512 | Shahkot (2) | Jalandhar | 1.82e+04 | 23.8 | 84.71 | 4.655e+04 | 65.51 | 9.553 | 12.31 | 6.857 |
| 152 | Amloh | Fatehgarh Sahib | 2.06e+04 | 22.43 | 89.87 | 4.362e+04 | 74.17 | 10.82 | 12.38 | 6.857 |
| 2996 | Fatehgarh Sahib (2) | Fatehgarh Sahib | 1.739e+04 | 21.42 | 70.28 | 4.041e+04 | 62.62 | 9.132 | 9.009 | 6.857 |
| 1876 | Garhshankar (1) | Hoshiarpur | 2.036e+04 | 21.19 | 80.17 | 3.937e+04 | 73.3 | 10.69 | 10 | 6.857 |

| diversion_rate | incentive_rs_per_ha | priority_blocks_n | diverted_paddy_ha | gw_saved_mcm | power_saved_mu | state_power_subsidy_saved_cr | state_share_cost_cr | net_state_fiscal_impact_cr | gw_saved_mcm_per_cr |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.2 | 2.5e+04 | 36 | 1.634e+05 | 1,961 | 1,001 | 615.7 | 204.3 | 411.4 | 9.6 |
| 0.2 | 3.5e+04 | 36 | 1.634e+05 | 1,961 | 1,001 | 615.7 | 286 | 329.7 | 6.857 |
| 0.2 | 4e+04 | 36 | 1.634e+05 | 1,961 | 1,001 | 615.7 | 326.8 | 288.9 | 6 |
| 0.3 | 2.5e+04 | 36 | 2.451e+05 | 2,941 | 1,502 | 923.5 | 306.4 | 617.1 | 9.6 |
| 0.3 | 3.5e+04 | 36 | 2.451e+05 | 2,941 | 1,502 | 923.5 | 428.9 | 494.6 | 6.857 |
| 0.3 | 4e+04 | 36 | 2.451e+05 | 2,941 | 1,502 | 923.5 | 490.2 | 433.3 | 6 |
| 0.4 | 2.5e+04 | 36 | 3.268e+05 | 3,922 | 2,002 | 1,231 | 408.5 | 822.8 | 9.6 |
| 0.4 | 3.5e+04 | 36 | 3.268e+05 | 3,922 | 2,002 | 1,231 | 571.9 | 659.4 | 6.857 |
| 0.4 | 4e+04 | 36 | 3.268e+05 | 3,922 | 2,002 | 1,231 | 653.6 | 577.7 | 6 |

## 6. Visual Outputs
![Scorecard](summary_scorecard.png)