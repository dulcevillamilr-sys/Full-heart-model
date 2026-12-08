clear;clc;close all
%------SYSTEMIC ARTERIES --------
Psa=100; % Initial Condition for pressure in systemic arteries (mmHg)
Rs=17.5; % Resistance of the systemic circuit (mmHg/(L/min))
T=0.0125; % Time for 1 heart beat (min)
ts=0.0050; % Time for systole (min)
Qmax=14.14; % Max flow rate through aorta during systole (L/min)
Csa=0.001; % Compliance constant for systemic arteries (L/mmHg)
% Csa was fiddled with to achieve Psa of 120/80 mmHg
dt=0.0001; % Time step (min)
t=0:dt:30*T; % Vectorized time (min)
% Solve Diff Eq
for k=1:length(t) % Go from beginning of time to end
    QAo=Qsquarewave(t(k),Qmax,T,ts); % Flow rate at any given point in time
    Psa=Psa+dt*(QAo-Psa/Rs)/Csa; % Pressure at any given point in time
    QAoplot(k)=QAo; % Output left heart flow through aortic valve
    Qsplot(k)=Psa/Rs; % Outplot flow through systemic circuit
    Psaplot(k)=Psa; % Output pressure into Psaplot for plotting later
    Vsaplot(k)=Psa*Csa; % Output volume into Vsaplot for plotting later
end
plot(t,Psaplot)
xlabel('Time(mins)')
ylabel('Pressure (mmHg)')
figure
plot(t,QAoplot)
xlabel('Time(mins)')
ylabel('Flow (L/min)')

%-------SYSTEMIC ARTERIES ------
clear;clc
Psa=100; % Initial Condition for pressure in systemic arteries (mmHg)
Rs=17.5; % Resistance of the systemic circuit (mmHg/(L/min))
T=0.0125; % Time for 1 heart beat (min)
ts=0.0050; % Time for systole (min)
tmax= 0.002; % Time for max flow rate during systole (min) if using triangle wave
Qmax=14.14; % Max flow rate through aorta during systole (L/min)
Csa=0.001; % Compliance constant for systemic arteries (L/mmHg)
% Csa was fiddled with to achieve Psa of 120/80 mmHg
dt=0.0001; % Time step (min)
t=0:dt:30*T; % Vectorized time (min)

% Solve Diff Eq
for k=1:length(t)-1 % Go from beginning of time to end
    QAo(k)=Qsquarewave(t(k),Qmax,T,ts); % Flow rate at any given point in time
    Psa(k+1)=Psa(k)+dt*(QAo(k)-Psa(k)/Rs)/Csa; % Pressure at any given point in time
end
plot(t,Psa)
xlabel('Time(min)')
ylabel('Pressure (mmHg)')
figure
plot(t(1:end-1),QAo)
xlabel('Time(min)')
ylabel('Flow (L/min)')
steady_idx = t>= (25*T);%steady hemodynamic values 
P_steady = Psa(steady_idx); %and isolate last 5 complete heartbeats 

%------PRESSURES--------
systolic = max(P_steady); 
diastolic = min(P_steady);
pulse_pressure = systolic - diastolic; 
mean_pressure = mean(P_steady); 

%------ FLOW AND VOLUME-----
one_beat_idx= (t(1:end-1) >= 28*T) & (t(1:end-1)<29*T); 
stroke_volume = sum(QAo(one_beat_idx)) *dt; %in liters
cardiac_output = stroke_volume / T; % in L/min 

%% 

%---------LEFT HEART MODEL --------------
clear;clc;close all 

%BASELINE PARAMETERS
Rs = 19.5; %systemic vascular resistance (mmHg/(L/min))-------changed from 17.5 to get a reading of ~120/80
Csa = 0.0012; %systemic arterial compliance (L/mmHg)-----changed from 0.001 to get better reading of ~120/80
Ppv = 5.0; %pulmonary venous pressure (mmHg)
T = 0.0125; %heartbeat period (min)
ts = 0.0050; %systole duration (min) 
RMi = 0.01;%valve resistance 
RAo = 0.01 ;

%LEFT VENTRICULAR COMPLIANCE PARAMETERS
tauS = 0.0025; %systolic contraction time constant (min)
tauD = 0.0075; %diastolic relaxation time constant (min) 
CLVS = 0.00003; %LV systolic compliance (L/mmHg)
CLVD = 0.0146; %LV diastolic compliance (L/mmHg) 

dt=1e-6; %time step 
t = 0: dt:30*T ; %simulates 30 heartbeats
steady_idx = find(t>= 28*T); %finds the last two beats 

%COMPLIANCE
CLV = CV_now(t, T, ts, tauS, tauD, CLVS, CLVD); 
%preallocate for faster results 
Psa = zeros(size(t)); 
PLV = zeros(size(t)); 
QMi = zeros(size(t));
QAo = zeros(size(t));
%initial conditions 
Psa(1) = 100; %mmHg
PLV(1) = 5; %mmHg 


for k = 1:length(t)-1
    %Checks if mitral valve is opened or closed at k       
        if Ppv > PLV(k)  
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
        
     % calculates blood flow rate Q = deltaP/R
        QMi(k) = SMi * (Ppv - PLV(k))/RMi; 
        QAo(k) = SAo * (PLV(k) - Psa(k))/ RAo; 
        
     % given Forward Euler equations for pressure at next step 
        Psa(k+1) = (dt * (QAo(k) - Psa(k)/Rs))/ Csa + Psa(k); 
        PLV(k+1) = (dt * (QMi(k) - QAo(k)) + PLV(k)*CLV(k))/ CLV(k+1);
end 
    
VLV = PLV .* CLV; %gets left ventricular volume trace in liters 
Vsa = Psa * Csa; %gets systemic arterial volume in liters
Qs = Psa/Rs; %gets systemic circuit flow in L/min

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
SV = EDV - ESV 
%------PLOTTING LEFT HEART----------
    
%left ventricular pressure (plv)
    subplot(4,1,1);
    hold on;
    plot(t, PLV, 'LineWidth', 1.3);
    ylabel('P_{LV} (mmHg)'); 
    title('Left Ventricular Pressure (P_{LV})');
    grid on;
%systemic arterial pressure (psa)
    subplot(4,1,2);
    hold on;
    plot(t, Psa, 'LineWidth', 1.3);
    ylabel('P_{sa} (mmHg)'); 
    title('Systemic Arterial Pressure (P_{sa})');
    grid on;
%aortic valve flow (qao)
    subplot(4,1,3);
    hold on;
    plot(t, QAo, 'LineWidth', 1.3);
    ylabel('Q_{Ao} (L/min)');
    title('Aortic Valve Flow (Q_{Ao})');
    grid on;
%mitral valve flow (qmi)
    subplot(4,1,4); 
    hold on;
    plot(t, QMi, 'LineWidth', 1.3);
    ylabel('Q_{Mi} (L/min)');
    xlabel('Time (min)');
    title('Mitral Valve Flow (Q_{Mi})');
    grid on;
%volume and systemic circuit flow 
figure;
%left ventricular volume (vlv)
    subplot(3,1,1);
    hold on;
    plot(t, VLV, 'LineWidth', 1.3);
    ylabel('VLV (L)');
    title('Left Ventricular Volume(V_{LV})');
    grid on;
%systemic arterial volume (vsa)
    subplot(3,1,2);
    hold on;
    plot(t, Vsa, 'LineWidth', 1.3);
    ylabel('V_sa (L)');
    title('Systemic Arterial Volume (V_{sa})');
    grid on;
%systemic circuit flow (qs)
    subplot(3,1,3);
    hold on;
    plot(t, Qs, 'LineWidth', 1.3);
    ylabel('Q_s (L/min)');
    xlabel('Time (min)');
    title('Systemic Circuit Flow (Q_{s})');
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


%-------SQUARE WAVE -----------
function Q=Qsquarewave(t,Qmax,T,ts)
% Find remainder of time between one heartbeat (T) and current time (t)
t1=rem(t,T);
for ii=1:length(t)
    if t1(ii)<=ts % If remainder less than ts, heart is contracting
        Q(ii)=Qmax;
    else % If remainder is not less than ts heart is in diastole, no flow
        Q(ii)=0;
    end
end
end
