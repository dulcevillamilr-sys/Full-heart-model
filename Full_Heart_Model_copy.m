%--------FULL HEART MODEL------------- 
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
HR = 1/T; %heart rate 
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


systolic = max(Psa_ss)
diastolic = min(Psa_ss)
EDV = max(VLV_ss) %end- diastolic volume (L)
ESV = min(VLV_ss) %end- systolic volume (L)
SV = EDV - ESV %pulse pressure
PP = systolic - diastolic %pulse pressure
MAP = mean(Psa(t >= 29*T & t < 30*T)) %mean arterial pressure
CO = SV * HR %cardiac output
MQS= mean(Qs(t >= 29*T & t < 30*T)) %mean systemic flow
MQP= mean(Qp(t >= 29*T & t < 30*T)) %mean pulmonary flow
%---PLOTTING PRESSURE----------
figure; 

%left ventricular pressure (plv)
subplot(3,2,1);
hold on;
plot(t, PLV, 'LineWidth', 1.3);
ylabel('P_{LV} (mmHg)'); 
xlabel( 'Time (min)')
title('Left Ventricular Pressure (P_{LV})');
grid on;

% left systemic arterial pressure (psa)
subplot(3,2,2);
hold on;
plot(t, Psa, 'LineWidth', 1.3);
ylabel('P_{sa} (mmHg)'); 
xlabel( 'Time (min)')
title('Left Systemic Arterial Pressure (P_{sa})');
grid on;

% left systemic venous pressure (psv)
subplot(3,2,3);
hold on;
plot(t, Psv, 'LineWidth', 1.3);
ylabel('P_{sv} (mmHg)'); 
xlabel( 'Time (min)')
title('Left Systemic Venous Pressure (P_{sv})');
grid on;

%right ventricular pressure (PRV)
subplot(3,2,4);
hold on;
plot(t, PRV, 'LineWidth', 1.3);
ylabel('P_{RV} (mmHg)'); 
xlabel( 'Time (min)')
title('Right Ventricular Pressure (P_{RV})');
grid on;

%right pulmonary arterial pressure (Ppa)
subplot(3,2,5);
hold on;
plot(t, Ppa, 'LineWidth', 1.3);
ylabel('P_{pa} (mmHg)'); 
xlabel( 'Time (min)')
title('Right Pulmonary Arterial Pressure (P_{pa})');
grid on;

%right pulmonary venous pressure (ppv)
subplot(3,2,6);
hold on;
plot(t, Ppv, 'LineWidth', 1.3);
ylabel('P_{pv} (mmHg)'); 
xlabel( 'Time (min)')
title('Right Pulmonary Venous Pressure (P_{pv})');
grid on;

%-----PLOTTING VOLUMES ------ 
figure; 

%left ventricular volume (vlv)
subplot(3,2,1);
hold on;
plot(t, VLV, 'LineWidth', 1.3);
ylabel('V_{LV} (L)'); 
xlabel( 'Time (min)')
title('Left Ventricular Volume (V_{LV})');
grid on;

% left systemic arterial volume (vsa)
subplot(3,2,2);
hold on;
plot(t, Vsa, 'LineWidth', 1.3);
ylabel('V_{sa} (L)'); 
xlabel( 'Time (min)')
title('Left Systemic Arterial Volume (V_{sa})');
grid on;

% left systemic venous volume (Vsv)
subplot(3,2,3);
hold on;
plot(t, Vsv, 'LineWidth', 1.3);
ylabel('V_{sv} (L)'); 
xlabel( 'Time (min)')
title('Left Systemic Venous Volume (V_{sv})');
grid on;

%right ventricular volume (VRV)
subplot(3,2,4);
hold on;
plot(t, VRV, 'LineWidth', 1.3);
ylabel('V_{RV} (L)'); 
xlabel( 'Time (min)')
title('Right Ventricular Volume (V_{RV})');
grid on;

%right pulmonary arterial volume (Vpa)
subplot(3,2,5);
hold on;
plot(t, Vpa, 'LineWidth', 1.3);
ylabel('V_{pa} (L)'); 
xlabel( 'Time (min)')
title('Right Pulmonary Arterial Volume (V_{pa})');
grid on;

%right pulmonary venous volume (Vpv)
subplot(3,2,6);
hold on;
plot(t, Vpv, 'LineWidth', 1.3);
ylabel('V_{pv} (L)'); 
xlabel('Time (min)')
title('Right Pulmonary Venous Volume (V_{pv})');
grid on;


%------PLOTTING FLOW ---- 
figure; 

%mitral flow (QMi)
subplot(3,2,1);
hold on;
plot(t, QMi, 'LineWidth', 1.3);
ylabel('Q_{Mi} (L/min)'); 
xlabel( 'Time (min)')
title('Mitral Flow (Q_{Mi})');
grid on;

%aortic flow (QAo)
subplot(3,2,2);
hold on;
plot(t, QAo, 'LineWidth', 1.3);
ylabel('Q_{Ao} (L/min)'); 
xlabel( 'Time (min)')
title('Aortic Flow (Q_{Ao})');
grid on;

%tricuspid flow (QTr)
subplot(3,2,3);
hold on;
plot(t, QTr, 'LineWidth', 1.3);
ylabel('Q_{Tr} (L/min)'); 
xlabel( 'Time (min)')
title('Tricuspid Flow (Q_{Tr})');
grid on;

%pulmonary flow (QPu)
subplot(3,2,4);
hold on;
plot(t, QPu, 'LineWidth', 1.3);
ylabel('Q_{Pu} (L/min)'); 
xlabel( 'Time (min)')
title('Pulmonary Flow (Q_{Pu})');
grid on;

%systemic circuit flow(Qs)
subplot(3,2,5);
hold on;
plot(t, Qs, 'LineWidth', 1.3);
ylabel('Q_{s} (L/min)'); 
xlabel( 'Time (min)')
title('Systemic Circuit Flow (Q_{s})');
grid on;

%pulmonary circuit flow (Qp)
subplot(3,2,6);
hold on;
plot(t, Qp, 'LineWidth', 1.3);
ylabel('Q_{p} (L/min)'); 
xlabel('Time (min)')
title('Pulmonary Circuit Flow (Q_{p})');
grid on;

%------Left ventricular PV loop plot----
figure; 
plot(VLV, PLV, 'LineWidth',1.3); 
ylabel('Left Ventricular Pressure (mmHg)');
xlabel('Left Ventricular Volume (L)'); 
title('Left Ventricular Pressure-Volume Loop (30 Cycles)');
grid on; 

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
