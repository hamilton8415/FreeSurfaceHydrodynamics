close all
clear all
clear mex

% Add path to system library if in MacOS.
%setenv('DYLD_LIBRARY_PATH','/System/Volumes/Data/opt/FreeSurfaceHydrodynamics/lib');

addpath('../../build');  % Add path the .mex file and LinearIncidentWave.m file

A = 1;
T = 8;
phase = 0 * pi / 180.0;
beta = 90 * pi / 180.0;
seed = 0;

Inc = LinearIncidentWave();
%Inc.SetWaveDirConvention('Meteorological');
Inc.SetCoordSysType('ENU');

Inc.SetSeed(seed);

Inc.SetDepth(1000);

%Inc.SetToMonoChromatic(A,T,phase,beta);
%Inc.SetToMonoChromatic(A,.3*T,phase,beta);

%Inc.SetToPiersonMoskowitzSpectrum(2*A,beta,50);
%Inc.SetToPiersonMoskowitzSpectrumWithCos2Spreading(2*A,beta, 20.0, 20);

Inc.SetToBretschneiderSpectrum(2*A,T,beta,50);
%Inc.SetToBretschneiderSpectrumWithCos2Spreading(2*A,T,beta, 50, 20.0, 10);

display(Inc)

x = 0; 
y = 0; 
z = -1;

dt = .01;
t = 0:dt:2*T;
eta = NaN(size(t));
deta_dx = NaN(size(t));
deta_dy = NaN(size(t));

eta_0 = NaN(size(t));
eta_1 = NaN(size(t));

vel_x = NaN(size(t));
vel_y = NaN(size(t));
vel_z = NaN(size(t));


for i = 1:length(t)Inc
  [eta(i) deta_dx(i) deta_dy(i)] = Inc.eta(x,y,t(i));
  eta_0(i) = Inc.eta(x,y,t(i),0);
  eta_1(i) = Inc.eta(x,y,t(i),1);

end

figure
ah1 = subplot(2,1,1);
plot(t,eta);
hold all;
plot(t,eta_0);
%plot(t,eta_1);
grid on;
xlabel('time (s)');
ylabel('eta (m)');

ah2 = subplot(2,1,2);
plot(t,deta_dx);
hold all;
plot(t,deta_dy);
legend('deta_dx','deta_dy');
%plot(t,eta_0);
%plot(t,eta_1);
grid on;
xlabel('time (s)');
ylabel('(m/m)');

linkaxes([ah1 ah2],'x');


etadot = NaN(size(t));

etadot_0 = NaN(size(t));
etadot_1 = NaN(size(t));

for i = 1:length(t)
  etadot(i) = Inc.etadot(x,y,t(i));
  etadot_0(i) = Inc.etadot(x,y,t(i),0);
  [vel_x(i) vel_y(i) vel_z(i)] = Inc.vel(x,y,z,t(i));
%  etadot_1(i) = Inc.etadot(x,y,t(i),1);
end

figure
plot(t,etadot);
hold all;
plot(t,etadot_0);
plot(t,vel_x);
plot(t,vel_y);
plot(t,vel_z);
grid on;
xlabel('time (s)');
ylabel('etadot (m/s)');
legend('eta_dot','eta_dot0','vel_x','vel_y','vel_z');




xx = -40:1:40;
yy = -40:1:40;
dt = .2;

[E, N] = meshgrid(-xx, yy);

Z = NaN(size(N));

t = 15;

Z = NaN(length(xx),length(yy));

for i = 0:t/dt
    t = i*dt;

    for m = 1:length(xx)
        for n = 1:length(yy)
            Z(m,n) = Inc.eta(E(m,n),N(m,n),t);
        end
    end
 titlestr = ['Beta = ' num2str(beta*180/pi,3) ' deg   time = ' num2str(t)];

    if(i==1)
figure
s = surf(E, N, Z);
s.EdgeColor = "none";
axis equal;
title(titlestr);

%NED
xlabel('E');
ylabel('N');
%view(90,-90);
%ENU
    else
        s.ZData = Z; 
        ax = gca;
        ax.Title.String = titlestr;
    end
    pause(0.8*dt);

end