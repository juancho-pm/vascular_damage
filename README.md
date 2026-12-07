Code and data for “ A compartmental radiobiological model of vascular damage and indirect cell death in hypofractionated radiotherapy”


CODE – MATLAB FUNCTIONS

model_msk_vd.m

INFO: implementation of the MSK_vd / MSK models

NOTE: the MSK model can be obtained for example by setting a very large value for the D_50 parameter to avoid vascular damage


sobol_analysis.m

INFO: function to perform a Sobol sensitivity analysis of the model on the experimental data of Song et al



DATA – MATLAB WORKSPACES

Fit_Song.mat

INFO: workspace containing the results of the fit of the MSK and MSK_vd models to the experimental data of Song et al. These data were use to create Figure 4 in the article.

List of variables:

constraint: lower and upper constraint for each parameter used in the optimization (data fitting).

cost_best_msk: cost function value for best fit with the MSK model.

cost_best_msk_vd:  cost function value for best fit with the MSK_vd model.

delta_sf_song_exp: experimental uncertainties of the surviving fractions reported by Song et al; matrix 4x4.

doses_Song: vector containing the experimental dose values used in Song et al [10 15 20 30].

par0: initial set of parameter used in the optimization (data fitting) for the MSK model.

par0_vd: initial set of parameter used in the optimization (data fitting) for the MSK_vd model.

par_best_msk: best-fitting parameters of the fit of the MSK model to the experimental data of Song et al. 

par_best_msk_vd: best-fitting parameters of the fit of the MSK_vd model to the experimental data of Song et al. 

SF_MSK: surviving fractions versus dose and time obtained (best fit of the MSK model to Song et al).

SF_MSK_VD: surviving fractions versus dose and time obtained (best fit of the MSK_vd model to Song et al).

sf_song_exp: matrix 4x4 with the experimental surviving fractions reported by Song et al; indices ij refer to the SF value for dose i at time j.

t: time vector (from 0 to 7 days) with the time steps corresponding to th surviving fractions given by SF_MSK and SF_MSK_VD.


Sobol_Analysis.mat

INFO: workspace containing the results for the Sobol sensitivity analysis (using Saltelli’s methodology) of the model on the experimental data of Song et al.

List of variables:

A: matrix 16x50000. Each row of this matrix is a set of model parameters randomly sampled in a hypercube covering ±10% around the best-fitting values.

B: matrix 16x50000. Each row of this matrix is a set of model parameters randomly sampled in a hypercube covering ±10% around the best-fitting values.

delta_sf_song_exp: experimental uncertainties of the surviving fractions reported by Song et al; matrix 4x4.

doses_Song: vector containing the experimental dose values used in Song et al [10 15 20 30].

ind_A: vector flagging whether each combination of parameters in A is valid (1) or not (0) (see the article for further info)


ind_AB: matrix flagging whether each combination of parameters in the AB is valid (1) or not (0) (see the article for further info)


ind_B: vector flagging whether each combination of parameters in B is valid (1) or not (0) (see the article for further info)

S: vector containing the value of the first-order indices.

S_T: vector containing the value of the total-order indices.

sf_song_exp: matrix 4x4 with the experimental surviving fractions reported by Song et al; indices ij refer to the SF value for dose i at time j.

y_A: vector of solutions (value of the cost function) for each combination of parameters in A.

y_AB: matrix of solutions (value of the cost function) for each combination of parameters in the matrices AB (constructed according to the Saltelli's methodology).

y_B: vector of solutions (value of the cost function) for each combination of parameters in B.



tcp_vs_dose_time.mat

INFO: workspace containing the tcps represented in Figures 5 and 6

List of variables:

par_sto: matrix containing a thousand combinations of random parameters (obtained as explained in the text) for no vascular damage.

par_sto_vd: matrix containing a thousand combinations of random parameters (obtained as explained in the text) for vascular damage. These parameters correspond to the case D_50=10 Gy and mu=0.462. For difference reference values of D_50 and mu a scaling factor was applied.

TCP_16x3: matrix 21x1000 containing the TCP values for each combination of parameters and each inter-fraction time, from 1 to 21 days. No vascular damage.

TCP_16x3_vd_10: matrix 21x1000 containing the TCP values for each combination of parameters and each inter-fraction time, from 1 to 21 days. Vascular damage: D_50=10 Gy, mu=0.462.

TCP_16x3_vd_10_fast: matrix 21x1000 containing the TCP values for each combination of parameters and each inter-fraction time, from 1 to 21 days. Vascular damage: D_50=10 Gy, mu=0.942).

TCP_16x3_vd_10_ultrafast: matrix 21x1000 containing the TCP values for each combination of parameters and each inter-fraction time, from 1 to 21 days. Vascular damage: D_50=10 Gy, mu=1.848.

TCP_16x3_vd_15: matrix 21x1000 containing the TCP values for each combination of parameters and each inter-fraction time, from 1 to 21 days. Vascular damage: D_50=15 Gy, mu=0.462.

TCP_16x3_vd_15_fast: matrix 21x1000 containing the TCP values for each combination of parameters and each inter-fraction time, from 1 to 21 days. Vascular damage: D_50=15 Gy, mu=0.942).

TCP_16x3_vd_15_ultrafast: matrix 21x1000 containing the TCP values for each combination of parameters and each inter-fraction time, from 1 to 21 days. Vascular damage: D_50=15 Gy, mu=1.848.

TCP_16x3_vd_20: matrix 21x1000 containing the TCP values for each combination of parameters and each inter-fraction time, from 1 to 21 days. Vascular damage: D_50=20 Gy, mu=0.462.

TCP_16x3_vd_20_fast: matrix 21x1000 containing the TCP values for each combination of parameters and each inter-fraction time, from 1 to 21 days. Vascular damage: D_50=20 Gy, mu=0.942).

TCP_16x3_vd_20_ultrafast: matrix 21x1000 containing the TCP values for each combination of parameters and each inter-fraction time, from 1 to 21 days. Vascular damage: D_50=20 Gy, mu=1.848.

TCP_2Gy: matrix 40x1000 containing the TCP values for each combination of parameters and doses ranging from 2 to 80 Gy in 2 Gy fractions. No vascular damage.

TCP_2Gy_vd_10: matrix 40x1000 containing the TCP values for each combination of parameters and doses ranging from 2 to 80 Gy in 2 Gy fractions. Vascular damage: D_50=10 Gy, mu=0.462.

TCP_2Gy_vd_20: matrix 40x1000 containing the TCP values for each combination of parameters and doses ranging from 2 to 80 Gy in 2 Gy fractions. Vascular damage: D_50=20 Gy, mu=0.462.



ModelRodBar.mat


INFO: workspace containing the calculations performed with the model of Rodríguez-Barbeito et al., which were used as a computational validation of the MSK_vd model (Figures 2 and 3 in the article)

NOTE: due to the large size of this file, it was broken down into pieces for uploading ModelRodBar_1 to  ModelRodBar_5


List of variables:

cell_10Gy: matlab cell containing the results of 5 simulations of response to a dose of 10 Gy. Each column of the cell contains: i) a 2d matrix with the 2d coordinates of the nodes of the 2d Finite Elements Methods problem; ii)  2d matrix containing the evolution of the oxygenation in each node, containing 61 time points (from 0 to 120h in steps of 2h).

cell_15Gy: idem for 15 Gy.

cell_20Gy: idem for 20 Gy.

cell_5Gy: idem for 5 Gy.

cell_compartments: cell containing the time evolution of compartment P, I and H for each of the four doses and five independent simulations. The oxygenation level associated to each compartment is: u>= 15 mmHg (P);  5 mmHg <= u < 15 mmHg (I); u< 5 mmHg (H).

I_min: capacity of compartment I 20h post-irradiation (t_min) for each dose and independent simulation.

P_min: idem for P.
