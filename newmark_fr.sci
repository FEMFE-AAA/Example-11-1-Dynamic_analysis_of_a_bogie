function[U,V,A]=newmark_fr(t,K,M,C)
//
////////////////////////////////////////////////////////////////////////////////
//Newmark Direct Time Integration Method
//Implementation based on the course notes 'Direct Time Integration Methods'
//Input variables: initial and final times and time step, t0, tf, dt; mass (M),
//stiffness (K) and damping (C) matrices
//Output variables: time, displacement, velocity and acceleration vectors:
//t, U, V and A.
////////////////////////////////////////////////////////////////////////////////
// CGF-12-2026
////////////////////////////////////////////////////////////////////////////////

//Dimensioning and initialization of vectors and matrices
nt1=size(t);
nt=nt1(1,2);
ngdl1=size(K(:,1));
ngdl=ngdl1(1,1);
//
U=zeros(ngdl,nt);
V=zeros(ngdl,nt);
A=zeros(ngdl,nt);
Keff=zeros(ngdl,ngdl);
Feff=ones(ngdl,1);

//Newmark parameters
beta_N=1/4;
gamma_N=1/2;

dt=t(2)-t(1);
a0=1/beta_N/dt^2;
a1=gamma_N/beta_N/dt;
a2=1/beta_N/dt;
a3=1/(2*beta_N)-1;
a4=gamma_N/beta_N-1;
a5=gamma_N/(2*beta_N)-1;
a6=(1-gamma_N/beta_N);
a7=(1-gamma_N/2/beta_N);
//
//Effective stiffness matrix (constant, not a function of t) - inverse
Keff=K+a0*M+a1*C;
inv_Keff=Keff^-1;
//
//Time loop
for ti=2:nt
    //Initial conditions
    U(1,ti)=0; U(2,ti)=0; V(1,ti)=0; V(2,ti)=0; A(1,ti)=0; A(2,ti)=0;
    if t(ti)>t0 then
        U(1,ti-1)=delta;
    end
    if t(ti)>(t0+tp)
        U(2,ti-1)=delta;
    end
    leng=size(M);
    Fg=0*((-9.81)*M*ones(leng(1,1),1));
    Feff=Fg+M*(a0*U(:,ti-1)+a2*V(:,ti-1)+a3*A(:,ti-1))+...
            C*(a1*U(:,ti-1)+a4*V(:,ti-1)+a5*A(:,ti-1)*(t(ti)-t(ti-1)));
    //Computation of the displacement vector
    U(:,ti)=(Feff'*inv_Keff)';
    //Update of the acceleration and velocity vectors
    A(:,ti)=a0*(U(:,ti)-U(:,ti-1))-a2*V(:,ti-1)-a3*A(:,ti-1);
    V(:,ti)=a1*(U(:,ti)-U(:,ti-1))+a6*V(:,ti-1)+a7*A(:,ti-1);
    //
    //Wheel DOFs are dummy DOFs used to impose the boundary condition
    if t(ti)>t0 & t(ti)<t0+tp then
        U(2,ti)=0;
    else
        V(2,ti)=0; A(2,ti)=0;
    end
    V(1,ti)=0; A(1,ti)=0;

end

endfunction
