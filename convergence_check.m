%--------FULL HEART MODEL CONVERGENCE CHECK------------- 
clc;clear;close all

%BASELINE PARAMETERS
Rs = 20.0; %systemic vascular resistance (mmHg/(L/min))
Csa = 0.0012; %systemic arterial compliance (L/mmHg)
T = 0.0125; %heartbeat period (min)
ts = 0.0050; %systole duration (min) 
Rp = 1.79 ; %pulmonary resistance (mmHg/(L/min))
Csv = 1.75; %systemic veins compliance (L/mmHg)
Cpa= 0.004; %pulmonary arteries compliance (L/mmHg)
Cpv= 0.08; %pulmonary veins compliance (L/mmHg)
RMi = 0.01;%mitral valve resistance (mmHg*min/L)
RAo = 0.01 ;%aortic valve resistance (mmHg*min/L)
RTr = 0.01; %tricuspid valve resistance (mmHg*min/L)
RPu= 0.01; %pulmonary valve resistance (mmHg*min/L)

%HEART COMPLIANCE PARAMETERS
tauS = 0.0025; %systolic contraction time constant (min)
tauD = 0.0075; %diastolic relaxation time constant (min) 
CLVS = 0.00003; %Left Ventricle systolic compliance (L/mmHg)
CLVD = 0.0146; %Left Ventricle diastolic compliance (L/mmHg) 
CRVS = 0.0002; %Right Ventricle systolic compliance (L/mmHg)
CRVD = 0.0365; %Right Ventricle diastolic compliance (L/mmHg) 

dt=1e-6; %time step 
t = 0: dt:30*T ; %simulates 30 heartbeats
steady_idx = find(t>= 28*T); %finds the last two beats 

%COMPLIANCE
CLV = CV_now(t, T, ts, tauS, tauD, CLVS, CLVD); %left heart
CRV = CV_now(t, T, ts, tauS, tauD, CRVS, CRVD); %right heart

%preallocate for faster results 
Psa = zeros(size(t)); 
PLV = zeros(size(t)); 
QMi = zeros(size(t));
QAo = zeros(size(t));
Psv = zeros(size(t));
Ppa = zeros(size(t));
Ppv = zeros(size(t));
PRV = zeros(size(t));
QTr = zeros(size(t));
QPu = zeros(size(t));
Qs = zeros(size(t));
Qp = zeros(size(t)); 

%initial conditions 
Psa(1) = 100; % systemic arteries (mmHg)
Psv(1) = 2; %systemic veins (mmHg) 
Ppa(1) = 15; %pulmonary arteries (mmHg) 
Ppv(1) = 5; %pulmonary veins (mmHg) 
PLV(1) = 5; % left ventricle (mmHg) 
PRV(1) = 2; %right ventricle (mmHg)

for k = 1:length(t)-1
    %Checks if mitral valve is opened or closed at k       
    if Ppv(k)> PLV(k)  
        SMi = 1; %opened
    else 
        SMi = 0; %closed
    end 
    %Checks if aortic valve is opened or closed at k
    if PLV(k) > Psa(k) 
        SAo = 1;%opened
    else
        SAo = 0;%closed
    end
    %Checks if tricuspid valve is opened or closed at k
    if Psv(k) > PRV(k) 
        STr = 1;%opened
    else
        STr = 0;%closed
    end
    %Checks if pulmonary valve is opened or closed at k
    if PRV(k) > Ppa(k) 
        SPu = 1;%opened
    else
        SPu = 0;%closed
    end

    % calculates valve flow rate Q = deltaP/R
    QMi(k) = SMi * (Ppv(k) - PLV(k))/RMi; %mitral valve flow (L/min)
    QAo(k) = SAo * (PLV(k) - Psa(k))/ RAo; %aortic valve flow (L/min)
    QTr(k) = STr * (Psv(k) - PRV(k))/RTr; %tricuspid valve flow (L/min)
    QPu(k) = SPu * (PRV(k) - Ppa(k))/RPu; %pulmonary valve flow (L/min)
    
    % calculates circuit flow 
    Qs(k) = (Psa(k)- Psv(k))/Rs; %systemic circuit (L/min)
    Qp(k) = (Ppa(k)- Ppv(k))/Rp; %pulmonary circuit (L/min)

    % Forward Euler equations for pressure at next step 
    Psa(k+1) = (dt * (QAo(k) - Qs(k))/ Csa) + Psa(k); %systemic arteries
    Psv(k+1) = (dt * (Qs(k) - QTr(k))/ Csv) + Psv(k); %systemic veins
    Ppa(k+1) = (dt * (QPu(k) - Qp(k))/ Cpa) + Ppa(k); %pulmonary arteries 
    Ppv(k+1) = (dt * (Qp(k) - QMi(k))/ Cpv) + Ppv(k); %pulmonary circuit 
    PLV(k+1) = (dt * (QMi(k) - QAo(k)) + PLV(k)*CLV(k))/ CLV(k+1); %left ventricle
    PRV(k+1) = (dt * (QTr(k) - QPu(k)) + PRV(k)*CRV(k))/ CRV(k+1); %right ventricle
end 
%convergence check ---dt
t1 = t; 
PLV1 = PLV; 
QAo1 = QAo; 
%% 
%-----------convergence check ---dt/2------------------
dt = dt/2; 
t = 0: dt:30*T; 
%COMPLIANCE
CLV = CV_now(t, T, ts, tauS, tauD, CLVS, CLVD); %left heart
CRV = CV_now(t, T, ts, tauS, tauD, CRVS, CRVD); %right heart

%preallocate for faster results 
Psa = zeros(size(t)); 
PLV = zeros(size(t)); 
QMi = zeros(size(t));
QAo = zeros(size(t));
Psv = zeros(size(t));
Ppa = zeros(size(t));
Ppv = zeros(size(t));
PRV = zeros(size(t));
QTr = zeros(size(t));
QPu = zeros(size(t));
Qs = zeros(size(t));
Qp = zeros(size(t)); 

%initial conditions 
Psa(1) = 100; % systemic arteries (mmHg)
Psv(1) = 2; %systemic veins (mmHg) 
Ppa(1) = 15; %pulmonary arteries (mmHg) 
Ppv(1) = 5; %pulmonary veins (mmHg) 
PLV(1) = 5; % left ventricle (mmHg) 
PRV(1) = 2; %right ventricle (mmHg)

for k = 1:length(t)-1
    %Checks if mitral valve is opened or closed at k       
    if Ppv(k)> PLV(k)  
        SMi = 1; %opened
    else 
        SMi = 0; %closed
    end 
    %Checks if aortic valve is opened or closed at k
    if PLV(k) > Psa(k) 
        SAo = 1;%opened
    else
        SAo = 0;%closed
    end
    %Checks if tricuspid valve is opened or closed at k
    if Psv(k) > PRV(k) 
        STr = 1;%opened
    else
        STr = 0;%closed
    end
    %Checks if pulmonary valve is opened or closed at k
    if PRV(k) > Ppa(k) 
        SPu = 1;%opened
    else
        SPu = 0;%closed
    end

    % calculates valve flow rate Q = deltaP/R
    QMi(k) = SMi * (Ppv(k) - PLV(k))/RMi; %mitral valve flow (L/min)
    QAo(k) = SAo * (PLV(k) - Psa(k))/ RAo; %aortic valve flow (L/min)
    QTr(k) = STr * (Psv(k) - PRV(k))/RTr; %tricuspid valve flow (L/min)
    QPu(k) = SPu * (PRV(k) - Ppa(k))/RPu; %pulmonary valve flow (L/min)

    % calculates circuit flow 
    Qs(k) = (Psa(k)- Psv(k))/Rs; %systemic circuit (L/min)
    Qp(k) = (Ppa(k)- Ppv(k))/Rp; %pulmonary circuit (L/min)

    % Forward Euler equations for pressure at next step 
    Psa(k+1) = (dt * (QAo(k) - Qs(k))/ Csa) + Psa(k); %systemic arteries
    Psv(k+1) = (dt * (Qs(k) - QTr(k))/ Csv) + Psv(k); %systemic veins
    Ppa(k+1) = (dt * (QPu(k) - Qp(k))/ Cpa) + Ppa(k); %pulmonary arteries 
    Ppv(k+1) = (dt * (Qp(k) - QMi(k))/ Cpv) + Ppv(k); %pulmonary circuit 
    PLV(k+1) = (dt * (QMi(k) - QAo(k)) + PLV(k)*CLV(k))/ CLV(k+1); %left ventricle
    PRV(k+1) = (dt * (QTr(k) - QPu(k)) + PRV(k)*CRV(k))/ CRV(k+1); %right ventricle
end 

t2 = t; 
PLV2 = PLV; 
QAo2 = QAo; 
%% 
%convergence check ---dt/4
dt = dt/2; %now does dt/4 since last was already dt/2
t = 0: dt:30*T; 

%COMPLIANCE
CLV = CV_now(t, T, ts, tauS, tauD, CLVS, CLVD); %left heart
CRV = CV_now(t, T, ts, tauS, tauD, CRVS, CRVD); %right heart

%preallocate for faster results 
Psa = zeros(size(t)); 
PLV = zeros(size(t)); 
QMi = zeros(size(t));
QAo = zeros(size(t));
Psv = zeros(size(t));
Ppa = zeros(size(t));
Ppv = zeros(size(t));
PRV = zeros(size(t));
QTr = zeros(size(t));
QPu = zeros(size(t));
Qs = zeros(size(t));
Qp = zeros(size(t)); 

%initial conditions 
Psa(1) = 100; % systemic arteries (mmHg)
Psv(1) = 2; %systemic veins (mmHg) 
Ppa(1) = 15; %pulmonary arteries (mmHg) 
Ppv(1) = 5; %pulmonary veins (mmHg) 
PLV(1) = 5; % left ventricle (mmHg) 
PRV(1) = 2; %right ventricle (mmHg)

for k = 1:length(t)-1
    %Checks if mitral valve is opened or closed at k       
    if Ppv(k)> PLV(k)  
        SMi = 1; %opened
    else 
        SMi = 0; %closed
    end 
    %Checks if aortic valve is opened or closed at k
    if PLV(k) > Psa(k) 
        SAo = 1;%opened
    else
        SAo = 0;%closed
    end
    %Checks if tricuspid valve is opened or closed at k
    if Psv(k) > PRV(k) 
        STr = 1;%opened
    else
        STr = 0;%closed
    end
    %Checks if pulmonary valve is opened or closed at k
    if PRV(k) > Ppa(k) 
        SPu = 1;%opened
    else
        SPu = 0;%closed
    end

    % calculates valve flow rate Q = deltaP/R
    QMi(k) = SMi * (Ppv(k) - PLV(k))/RMi; %mitral valve flow (L/min)
    QAo(k) = SAo * (PLV(k) - Psa(k))/ RAo; %aortic valve flow (L/min)
    QTr(k) = STr * (Psv(k) - PRV(k))/RTr; %tricuspid valve flow (L/min)
    QPu(k) = SPu * (PRV(k) - Ppa(k))/RPu; %pulmonary valve flow (L/min)

    % calculates circuit flow 
    Qs(k) = (Psa(k)- Psv(k))/Rs; %systemic circuit (L/min)
    Qp(k) = (Ppa(k)- Ppv(k))/Rp; %pulmonary circuit (L/min)

    % Forward Euler equations for pressure at next step 
    Psa(k+1) = (dt * (QAo(k) - Qs(k))/ Csa) + Psa(k); %systemic arteries
    Psv(k+1) = (dt * (Qs(k) - QTr(k))/ Csv) + Psv(k); %systemic veins
    Ppa(k+1) = (dt * (QPu(k) - Qp(k))/ Cpa) + Ppa(k); %pulmonary arteries 
    Ppv(k+1) = (dt * (Qp(k) - QMi(k))/ Cpv) + Ppv(k); %pulmonary circuit 
    PLV(k+1) = (dt * (QMi(k) - QAo(k)) + PLV(k)*CLV(k))/ CLV(k+1); %left ventricle
    PRV(k+1) = (dt * (QTr(k) - QPu(k)) + PRV(k)*CRV(k))/ CRV(k+1); %right ventricle
end 

t4 = t; 
PLV4 = PLV; 
QAo4 = QAo; 
%% 

VLV = PLV .* CLV; %left ventricular volume (L) 
VRV = PRV .* CRV; %right ventricular volume (L)
Vsa = Psa * Csa; %systemic arterial volume (L)
Vsv = Psv * Csv; %systemic venous volume (L)
Vpa = Ppa * Cpa; %pulmonary arterial volume (L)
Vpv = Ppv * Cpv; %pulmonary venous volume (L)


%slices out the final heartbeats where t >= 13T, once steady shifts
%t_plot so that x-axis start at zero 
t_plot = t(steady_idx) - 28*T; 
PLV_ss = PLV(steady_idx); 
Psa_ss = Psa(steady_idx); 
QAo_ss = QAo(steady_idx); 
QMi_ss = QMi(steady_idx);
VLV_ss = VLV(steady_idx); 


systolic = max(Psa_ss);
diastolic = min(Psa_ss);
EDV = max(VLV_ss); %end- diastolic volume (L)
ESV = min(VLV_ss); %end- systolic volume (L)
SV = EDV - ESV; 

%----PLOTTING --------
%pressure
subplot(2,1,1);
hold on;
plot(t1,PLV1,'LineWidth',1.3,'Color','g'); 
plot(t2,PLV2,'LineWidth',1.3,'Color','r'); 
plot(t4,PLV4,'LineWidth',1.3,'Color','b'); 
xlim([28*T 30*T]); %zooms into steady state
xlabel('Time (min)');
ylabel('P{LV} (mmHg)');
title('Convergence Check For Pressure');
legend('dt', 'dt/2','dt/4');
%valve flow
subplot(2,1,2);
hold on;
plot(t1(1:end-1),QAo1(1:end-1),'LineWidth',1.3,'Color','g'); 
plot(t2(1:end-1),QAo2(1:end-1),'LineWidth',1.3,'Color','r'); 
plot(t4(1:end-1),QAo4(1:end-1),'LineWidth',1.3,'Color','b'); 
xlim([28*T 30*T]);
xlabel('Time (min)');
ylabel('Q{Ao} (L/min)');
title('Convergence Check For Valve Flow');
legend('dt', 'dt/2','dt/4');
%% 
%----- DYNAMIC HEART COMPLIANCE------------------- 
function CV=CV_now(t,T,ts,tauS,tauD,CVS,CVD)
% Remainder of cardiac cycle
tc=rem(t,T);
for ii=1:length(tc) % For every time point that's in tc
    if tc(ii)<ts % If tc is less than ts, systole
        e=(1-exp(-tc(ii)/tauS))/(1-exp(-ts/tauS));
        CV(ii)=CVD*(CVS/CVD)^e;
    else % If tc is greater than ts, diastole
        e=(1-exp(-(tc(ii)-ts)/tauD))/(1-exp(-(T-ts)/tauD));
        CV(ii)=CVS*(CVD/CVS)^e;
    end
end
end
