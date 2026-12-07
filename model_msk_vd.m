function [N_matrix, N_P, N_I, N_H, Q_hist] = model_msk_vd(par, doses, TMAX, dt)


%INFO: implementation of the MSK_vd / MSK models
%(NOTE: the MSK model can be obtained for example by setting a very large value
%for the D_50 parameter to avoid vascular damage)


%INPUTS:

%par: vector of model parameters (see below for more info)
%doses: matrix containing delivery times (first row) and delivered doses (second row) 
%TMAX: maximum time of the simulation
%dt: time discretization step


%OUTPUTS:
%N_matrix: dynamics of cell population in each compartment N_matrix = [P_v I_v H_v P_d I_d H_d P_x I_x H_x] 
%N_P: dynamics of viable cells in P
%N_I: dynamics of viable cells in I
%N_H: dynamics of viable cells in H
%Q_hist: dynamics on compartment capacities (P and H)



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



%N_matrix = [P_v I_v H_v P_d I_d H_d P_x I_x H_x]

alpha=par(1); %alpha LQ
beta=par(1)/par(2);  %beta LQ

OER_I=par(3); %OER compartment I
OER_H=par(4); %OER compartment H

Td=par(5);    %tumor doubling time
Tc=par(6);    %doubling time of the proliferative cells
T_loss=par(7); %half-life of cells in H 
f_pro=par(8);  %proliferative fraction tumor
GF=par(9);    %growth factor

km=par(10);   %death of doomed cells during mitosis 
NT=par(11);   %total number of cells
T_lysis=par(12); %half-life of death cells (lysis)

%vascular damage        
t_min_0=par(13);  %time to achieve maximum vascular damage     
mu=log(2)/par(14); %recovery rate of the vascular function (notice that the input parameter is the doubling time)   
D0=par(15);     %dose leading to 50% loss of the vascular function
k_logistic=par(16); %parameter controling the steepness of the Hill function that models vascular damage vs dose



%INIZIALIZATION

%check parameters
%ind = calc_initial_distribution(par);
%if ind==0, 'initial parameters are not adequate', return, end


t=0:dt:TMAX;

N_matrix(9,length(t)+1)=0;
N_P(length(t)+1)=0;
N_I(length(t)+1)=0;
N_H(length(t)+1)=0;
j=1;
j_MAX=size(doses,2);



NP_0=NT*GF/f_pro;
NH_0=GF*(1-Tc/(Td*GF))*(T_loss/Tc)*NT;
NI_0=NT-NP_0-NH_0;

P_MAX=NP_0;       
I_MAX=NI_0;

NP_prime = NP_0;
NI_prime = NI_0;

NI_aux = NI_prime;
NP_aux = NP_prime;

Q_hist(1,:)=[NP_prime, NI_prime];

N_matrix(1:3,1)=[NP_0 NI_0 NH_0];
N_P(1)=NP_0;
N_I(1)=NI_0;
N_H(1)=NH_0;



%DYNAMICS


for i=1:length(t)

    if j<=j_MAX
        if abs(t(i)-doses(1,j))<dt    
            %irradiation
            SF_P=exp(-alpha*doses(2,j)-beta*doses(2,j)^2);
            SF_I=exp(-alpha/OER_I*doses(2,j)-beta/(OER_I^2)*doses(2,j)^2);
            SF_H=exp(-alpha/OER_H*doses(2,j)-beta/(OER_H^2)*doses(2,j)^2);

            %vascular damage
            [Q_min_P] = calc_Q_min(doses(2,j), NP_prime, D0, k_logistic);
            [Q_min_I] = calc_Q_min(doses(2,j), NI_prime, D0, k_logistic);

            NI_aux = NI_prime;
            NP_aux = NP_prime;

            t_min = t_min_0 + t(i);

            j=j+1;             
        else
            SF_P=1;
            SF_I=1;
            SF_H=1;
        end
    else
        SF_P=1;
        SF_I=1;
        SF_H=1;
    end
    
    
    %P viables
    N_matrix(1,i+1) = (N_matrix(1,i)*(1+f_pro*log(2)/Tc*dt))*SF_P;

    %I viables
    N_matrix(2,i+1) = N_matrix(2,i)*SF_I;

    %H viables
    N_matrix(3,i+1) = N_matrix(3,i)*(1-log(2)/T_loss*dt)*SF_H;

    %P doomed
    N_matrix(4,i+1) = N_matrix(4,i)*(1-(1-2*km)*f_pro*log(2)/Tc*dt) + N_matrix(1,i)*(1-SF_P);

    %I doomed
    N_matrix(5,i+1) = N_matrix(5,i) + N_matrix(2,i)*(1-SF_I);

    %H doomed
    N_matrix(6,i+1) = N_matrix(6,i)*(1-log(2)/T_loss*dt) + N_matrix(3,i)*(1-SF_H);

    %P dead
    N_matrix(7,i+1) = N_matrix(7,i)*(1-log(2)/T_lysis*dt) + (1-2*km)*f_pro*log(2)/Tc*N_matrix(4,i)*dt;

    %I dead
    N_matrix(8,i+1) = N_matrix(8,i)*(1-log(2)/T_lysis*dt);

    %H dead
    N_matrix(9,i+1) = N_matrix(9,i)*(1-log(2)/T_lysis*dt) + N_matrix(3,i)*(log(2)/T_loss*dt) + N_matrix(6,i)*(log(2)/T_loss*dt);


    %check negatives
    ind=find(N_matrix(:,i+1)<0);
    N_matrix(ind, i+1)=0;


    %vascular damage/recovery

    if t(i) < t_min
        deltaQ_P = -(NP_aux - Q_min_P)/t_min_0 * dt ;
        deltaQ_I = -(NI_aux - Q_min_I)/t_min_0 * dt ;
    else 
        deltaQ_P = 0;
        deltaQ_I = 0;
    end

    NP_prime = NP_prime + deltaQ_P + dt * NP_prime * mu * (1 - NP_prime / P_MAX);
    NI_prime = NI_prime + deltaQ_I + dt * NI_prime * mu * (1 - NI_prime / I_MAX);

    if NP_prime < Q_min_P
       NP_prime = Q_min_P;
    end

    if NI_prime < Q_min_I
       NI_prime = Q_min_I;
    end

    %reorganization of the compartments
    N_matrix(1:9, i+1)=reorganizacion(N_matrix(1:9, i+1), NP_prime, NI_prime);


    %check negatives
    ind=find(N_matrix(:,i+1)<0);
    N_matrix(ind, i+1)=0;


    %vectors for each compartment
    N_P(i+1)=N_matrix(1,i+1);
    N_I(i+1)=N_matrix(2,i+1);
    N_H(i+1)=N_matrix(3,i+1);

    %compartment capacity
    Q_hist(i+1,:)=[NP_prime, NI_prime];

end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function ind = calc_initial_distribution(params)
    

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
            %disp('OLLO, TEMOS CAPACIDADES NEGATIVAS!, MALA COMBINACIÓN DE PARÁMETROS!')
     end



    keyboard
    
     if Q_I<0 || Q_P<0 || Q_H<0
           ind=0;
           error('BAD COMBINATION OF PARAMETERS!')
     end


end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [Q_min] = calc_Q_min(D, Q_0, D_0, k)
    Q_min=Q_0*(1-D^k/(D_0^k+D^k));
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [N_matrix]=reorganizacion(N_matrix, NP_0, NI_0)

    fill_P=(N_matrix(1)+N_matrix(4))/NP_0;
    M_matrix=N_matrix;

    if fill_P>1
       M_matrix(1)=N_matrix(1)/fill_P;
       M_matrix(4)=N_matrix(4)/fill_P;
       M_matrix(7)=N_matrix(7)/fill_P;

       M_matrix(2)=N_matrix(2)+N_matrix(1)*(1-1/fill_P);
       M_matrix(5)=N_matrix(5)+N_matrix(4)*(1-1/fill_P);
       M_matrix(8)=N_matrix(8)+N_matrix(7)*(1-1/fill_P);

       N_matrix=M_matrix;
       if NI_0==0
           fill_I=1;
       else
           fill_I=(N_matrix(2)+N_matrix(5))/NI_0;
       end

       if fill_I>1
        
           M_matrix(2)=N_matrix(2)/fill_I;
           M_matrix(5)=N_matrix(5)/fill_I;
           M_matrix(8)=N_matrix(8)/fill_I;
        
           M_matrix(3)=N_matrix(3)+N_matrix(2)*(1-1/fill_I);
           M_matrix(6)=N_matrix(6)+N_matrix(5)*(1-1/fill_I);
           M_matrix(9)=N_matrix(9)+N_matrix(8)*(1-1/fill_I);

           N_matrix=M_matrix;

       else

       %H to I
           H_a_I=(1-fill_I)*NI_0;
           factor_aux=min(H_a_I/(N_matrix(3)+N_matrix(6)), 1);
    
           N_matrix(2)=N_matrix(2)+N_matrix(3)*factor_aux;
           N_matrix(5)=N_matrix(5)+N_matrix(6)*factor_aux;
           N_matrix(8)=N_matrix(8)+N_matrix(9)*factor_aux;
    
           N_matrix(3)=N_matrix(3)*(1-factor_aux);
           N_matrix(6)=N_matrix(6)*(1-factor_aux);
           N_matrix(9)=N_matrix(9)*(1-factor_aux);

       end

    else
       %I to P
       I_a_P=(1-fill_P)*NP_0;
       factor_aux=min(I_a_P/(N_matrix(2)+N_matrix(5)), 1);

       N_matrix(1)=N_matrix(1)+N_matrix(2)*factor_aux;
       N_matrix(4)=N_matrix(4)+N_matrix(5)*factor_aux;
       N_matrix(7)=N_matrix(7)+N_matrix(8)*factor_aux;

       N_matrix(2)=N_matrix(2)*(1-factor_aux);
       N_matrix(5)=N_matrix(5)*(1-factor_aux);
       N_matrix(8)=N_matrix(8)*(1-factor_aux);

       fill_P=(N_matrix(1)+N_matrix(4))/NP_0;
    
       if fill_P<1
           
           H_a_P=(1-fill_P)*NP_0;
           factor_aux=min(H_a_P/(N_matrix(3)+N_matrix(6)), 1);
          
           N_matrix(1)=N_matrix(1)+N_matrix(3)*factor_aux;
           N_matrix(4)=N_matrix(4)+N_matrix(6)*factor_aux;
           N_matrix(7)=N_matrix(7)+N_matrix(9)*factor_aux;
        
           N_matrix(3)=N_matrix(3)*(1-factor_aux);
           N_matrix(6)=N_matrix(6)*(1-factor_aux);
           N_matrix(9)=N_matrix(9)*(1-factor_aux);
       end

       %H to I

       if NI_0==0
           fill_I=1;
       else
            fill_I=(N_matrix(2)+N_matrix(5))/NI_0;
       end

       if fill_I < 1
           H_a_I=(1-fill_I)*NI_0;
           factor_aux=min(H_a_I/(N_matrix(3)+N_matrix(6)), 1);
    
           N_matrix(2)=N_matrix(2)+N_matrix(3)*factor_aux;
           N_matrix(5)=N_matrix(5)+N_matrix(6)*factor_aux;
           N_matrix(8)=N_matrix(8)+N_matrix(9)*factor_aux;
    
           N_matrix(3)=N_matrix(3)*(1-factor_aux);
           N_matrix(6)=N_matrix(6)*(1-factor_aux);
           N_matrix(9)=N_matrix(9)*(1-factor_aux);
       else
           M_matrix = N_matrix;
           
           M_matrix(2)=N_matrix(2)/fill_I;
           M_matrix(5)=N_matrix(5)/fill_I;
           M_matrix(8)=N_matrix(8)/fill_I;
        
           M_matrix(3)=N_matrix(3)+N_matrix(2)*(1-1/fill_I);
           M_matrix(6)=N_matrix(6)+N_matrix(5)*(1-1/fill_I);
           M_matrix(9)=N_matrix(9)+N_matrix(8)*(1-1/fill_I);

           N_matrix=M_matrix;
       end


    end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

