
function [ind_A, ind_B, ind_AB, y_A, y_B, y_AB, S, S_T] = sobol_analysis(A, B, doses, SF_exp, sigma_exp)

%INFO: function to perform a Sobol sensitivity analysis of the model on the
%experimental data of Song et al


%INPUTS:
%A: each row of this matrix is a set of model parameters randomly sampled
    %in a hypercube covering ±10% around the best-fitting values

%B: each row of this matrix is a set of model parameters randomly sampled
    %in a hypercube covering ±10% around the best-fitting values

%doses: vector containing the experimental dose values [10 15 20 30]

%SF_exp: matrix 4x4 with the experimental surviving fractions reported by
    %Song et al; indices ij refer to the SF value for dose i at time j.

%sigma_exp: experimental uncertainties of the surviving fractions reported by
    %Song et al; matrix 4x4    


%OUTPUTS:
%ind_A: vector flagging whether each combination of parameters in A is valid
    %(1) or not (0) (see the article for further info)
%ind_B: vector flagging whether each combination of parameters in B is valid
    %(1) or not (0) (see the article for further info)
%ind_AB: matrix flagging whether each combination of parameters in the AB is valid
    %(1) or not (0) (see the article for further info)

%(NOTE: if some combinations of parameters are not valid (i.e. they produce
%unphysical solutions), the application of the Sobol methodology may need a
%reparametrization of the mode; see e.g. Kölmel et al cited in the article)

%y_A: vector of solutions (value of the cost function) for each
    %combination of parameters in A.
%y_B: vector of solutions (value of the cost function) for each
    %combination of parameters in B.
%y_AB: matrix of solutions (value of the cost function) for each
    %combination of parameters in the matrices AB (constructed according to the Saltelli's methodology).
%S: vector containing the value of the first-order indices
%S_T: vector containing the value of the total-order indices



ind=length(A);
ind2=size(A, 2);
ind_A=ones(1, ind);
ind_B=ones(1, ind);
ind_AB=ones(ind2, ind);


%%check OK
for i=1:ind

    if calc_initial_distribution(A(i,:))==0
        ind_A(i)=0;
    end

    if calc_initial_distribution(B(i,:))==0
        ind_B(i)=0;
    end

end

for j=1:ind2
    
    ABi=A;
    ABi(:,j)=B(:,j);

    for i=1:ind
        if calc_initial_distribution(ABi(i,:))==0
            ind_AB(j, i)=0;
        end
    end

end


%%%
%SOBOL
ind_d=length(doses);
y_A=zeros(1, ind);
y_B=zeros(1, ind);
y_AB=zeros(ind2, ind);


t=0:0.01:7;
ind_t=[2 202 302 502];

for i=1:ind

    NT=A(i,11);
    for k=1:ind_d  
        [N_matrix, ~, ~, ~, ~] = modelo_deasy_pmb(A(i,:), [0; doses(k)], 7, 0.01);
        aux=sum(N_matrix([1 2 3],:))/NT;;  
        SF_mod(k,:)=aux(ind_t);
    end
    y_A(i) = cost_function(SF_mod, SF_exp, sigma_exp);

    NT=B(i,11);
    for k=1:ind_d  
        [N_matrix, ~, ~, ~, ~] = modelo_deasy_pmb(B(i,:), [0; doses(k)], 7, 0.01);
        aux=sum(N_matrix([1 2 3],:))/NT;  
        SF_mod(k,:)=aux(ind_t);
    end
    y_B(i) = cost_function(SF_mod, SF_exp, sigma_exp);

end


for j=1:ind2
    ABi=A;
    ABi(:,j)=B(:,j);

    for i=1:ind

        NT=ABi(i,11);
        for k=1:ind_d  
            [N_matrix, ~, ~, ~, ~] = modelo_deasy_pmb(ABi(i,:), [0; doses(k)], 7, 0.01);
            aux=sum(N_matrix([1 2 3],:))/NT;  
            SF_mod(k,:)=aux(ind_t);
        end

        y_AB(j, i) = cost_function(SF_mod, SF_exp, sigma_exp);

    end

end



V=sum(y_A.^2+y_B.^2)/(2*ind)-(sum(y_A+y_B)/(2*ind))^2;

for i=1:ind2


    S(i)=sum(y_B.*(y_AB(i,:)-y_A))/ind/V;

    S_T(i)=sum((y_A-y_AB(i,:)).^2)/(2*ind)/V;

end



end



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [ind] = calc_initial_distribution(params)
    
    GF = params(9);
    T_D = params(5);
    T_C = params(6);
    T_half_loss = params(7);
    f_pro = params(8);
    N_tot = params(11);
    ind=1;

    Q_P = GF/f_pro * N_tot;
    Q_H = GF * (1 - T_C / T_D/ GF) * T_half_loss / T_C * N_tot;
    Q_I = (1 - GF * (1 / f_pro + (1 - T_C / T_D / GF) * T_half_loss / T_C ))* N_tot;

     if Q_I<0 || Q_P>N_tot || Q_H<0
            ind=0;
     end


end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function cost = cost_function(SF_mod, SF_exp, sigma_exp)

    cost=(SF_mod-SF_exp).^2./(sigma_exp.^2);
    cost=sum(sum(cost));

end