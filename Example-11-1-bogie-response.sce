//
//Computation of the modal properties and time response of the simplified bogie model
//
clear
exec('Q.sci',-1);
exec('modal.sci',-1);
exec('newmark_fr.sci',-1);
//
//Variable definition
M=2100;//kg
mr=1500;//kg
m=1000;//kg
k1=1100*1.0e+03;//[N/m]
k2=610*1.0e+03;//[N/m]
c1=30*1.0e+03;//[Ns/m]
c2=40*1.0e+03;//[Ns/m]
L=2560*1.0e-03;//[m]
//IPN 380 profile (flange: 149 mm)
I=2.401e-04;//m^4
A=0.0107;//m^2
E=200000*1.0e+06;//Pa
//
//Connectivity table
TC=[ 1  2  3  7  8  9;...
     4  5  6 13 14 15;...
     7  8  9 10 11 12;...
    10 11 12 13 14 15;...
    10 11 12 16 17 18];
//
//Element stiffness matrices
//Secondary suspension system
K1=k2*[1   0   0  -1   0   0;...
       0   0   0   0   0   0;...
       0   0   0   0   0   0;...
      -1   0   0   1   0   0;...
       0   0   0   0   0   0;...
       0   0   0   0   0   0];
K2=K1;
//Primary suspension system
K5=K1/k2*k1;
//
//Frame beams
a=E*A/(L/2);
b=E*I/(L/2);
c=E*I/(L/2)^2;
d=E*I/(L/2)^3;
K3=[a     0    0  -a     0    0;...
    0  12*d  6*c   0 -12*d  6*c;...
    0   6*c  4*d   0  -6*c  2*b;...
   -a     0    0   a     0    0;...
    0 -12*d -6*c   0  12*d -6*c;...
    0   6*c  2*b   0  -6*c  4*b];
K4=K3;
//
//Element damping matrices
//Secondary suspension system
C1=c2*[1   0   0  -1   0   0;...
       0   0   0   0   0   0;...
       0   0   0   0   0   0;...
      -1   0   0   1   0   0;...
       0   0   0   0   0   0;...
       0   0   0   0   0   0];
C2=C1;
//Primary suspension system
C5=C1/c2*c1;
//
C3=0*C1;C4=0*C1;C5=0*C1;
//Element mass and inertia matrices
//Wheels
M1=mr*[1   0   0   0   0   0;...
       0   0   0   0   0   0;...
       0   0   0   0   0   0;...
       0   0   0   0   0   0;...
       0   0   0   0   0   0;...
       0   0   0   0   0   0];
M2=M1;
//Body and load
M5=m*[0   0   0   0   0   0;...
      0   0   0   0   0   0;...
      0   0   0   0   0   0;...
      0   0   0   1   0   0;...
      0   0   0   0   0   0;...
      0   0   0   0   0   0];
//Frame beams
I_b=1/A*((L/2)^2/12+I/A);
M3=1/4*[M    0    0    0    0    0;...
          0  M    0    0    0    0;...
          0    0  I_b    0    0    0;...
          0    0    0  M    0    0;...
          0    0    0    0  M    0;...
          0    0    0    0    0  I_b];
M4=M3;
//
ngdle=6;
ngdl=18;
//Definition of the global matrices
KG=zeros(ngdl,ngdl);
CG=zeros(ngdl,ngdl);
MG=zeros(ngdl,ngdl);
//
//Assembly of the element matrices
//Orientation angles
theta=[%pi/2 %pi/2 0 0 %pi/2];
//
ne=size(TC);
KK=[K1 K2 K3 K4 K5];
CC=[C1 C2 C3 C4 C5];
MM=[M1 M2 M3 M4 M5];
//Rotation and assembly of the element matrices
for el=1:ne(1,1)
    ang=theta(el);
    gr=(el-1)*ngdle+1:el*ngdle;
    KG(TC(el,:),TC(el,:))=KG(TC(el,:),TC(el,:))+Q(ang)'*KK(:,gr)*Q(ang);
    CG(TC(el,:),TC(el,:))=CG(TC(el,:),TC(el,:))+Q(ang)'*CC(:,gr)*Q(ang);
    MG(TC(el,:),TC(el,:))=MG(TC(el,:),TC(el,:))+Q(ang)'*MM(:,gr)*Q(ang);
end
clear KK CC MM
//
//System reduction
//
gdll=[2 5 8 11 14 17];
//Reduced global matrices
Kr=KG(gdll,gdll);
Cr=CG(gdll,gdll);
Mr=MG(gdll,gdll);
//
//Modal analysis
[w,FI,Cpm,Meff]=modal(Kr,Mr);
w=real(w);//rad/s
f=w./2/%pi;//Hz
//
Vb=100*1/3.6;//km/h * 1000 m/km * 1 h/3600 s. Bogie speed [m/s]
global tp delta t0
ti=0;//[s]
delta=0.01;//[m]
tp=L/Vb;//time between axles [s]
//tf=ceil(3*tp);//[s]
tf=2;//[s]
//Time response
//Time vector
dt=1/10000;//[s]
nincre=(tf-ti)/dt;
t=[ti:dt:tf];//[s]
t0=0.2+dt;//[s] Instant at which the front wheel of the bogie meets the track discontinuity
//Direct integration - Newmark method
[U,V,A]=newmark_fr(t,Kr,Mr,Cr);

p=1:4:nincre;
//Post-processing: time evolution curves for each DOF
set(gca(),"auto_clear","off")
set(gca(),"grid",[1 1])
//DOF-2
plot(t(p),U(1,p)/delta,'-k')
e = gce();
e.children.line_style = 1;
e.children.thickness = 3;
//DOF-5
plot(t(p),U(2,p)/delta,'-k')
e = gce();
e.children.line_style = 6;
e.children.thickness = 3;
//DOF-8
plot(t(p),U(3,p)/delta,'-k')
e = gce();
e.children.line_style = 3;
e.children.thickness = 3;
//DOF-11
plot(t(p),U(4,p)/delta,'-k')
e = gce();
e.children.line_style = 2;
e.children.thickness = 3;
//DOF-14
plot(t(p),U(5,p)/delta,'-k')
e = gce();
e.children.line_style = 7;
e.children.thickness = 3;
//DOF-17
plot(t(p),U(6,p)/delta,'-k')
e = gce();
e.children.line_style = 8;
e.children.thickness = 3;
//
legend('R1','R2','Left_frame','Center_frame','Right_frame','Load',4);
xlabel('Time [s]');
ylabel('Dimensionless displacement [U/delta]');
title('Vb: 40 [km/h]')
a=get("current_axes");
a.data_bounds=[0,0;tf,max(U)/delta];
amplif=U/delta;
