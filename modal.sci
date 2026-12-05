function[w,FI,Cpm,Meff]=modal(K,M)
//
////////////////////////////////////////////////////////////////////////////////
//Solution of the Generalized Eigenvalue Problem - Mechanical problem
//Input variables: stiffness (K) and mass (M) matrices
//Output variables: natural frequency vector (w), mode shape matrix (FI),
//modal participation factors (Cpm) and effective masses (Meff)
////////////////////////////////////////////////////////////////////////////////
// CGF-12-2026
////////////////////////////////////////////////////////////////////////////////
//
//Problem dimensions
ngdl1=size(K(:,1));
ngdl=ngdl1(1,1);
//Solution of the eigenvalue and eigenvector problem
[alpha,beta,R]=spec(K,M);
w=sqrt(alpha./beta);
FI=zeros(ngdl,ngdl);
Cpm=zeros(ngdl,1);
Meff=zeros(ngdl,1);
//Assign each eigenvector (fi) to a column of the mode matrix (FI)
for i=1:ngdl
    fi=real(R(:,i))/sqrt(M(i,i));
    FI(:,i)=fi;
end
Cpm=(FI'*M*ones(ngdl,1))./diag(FI'*M*FI);
Meff=(FI'*M*ones(ngdl,1)).^2./diag(FI'*M*FI);
endfunction
