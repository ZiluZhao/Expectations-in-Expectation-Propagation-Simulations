M=20;
N=10;
GMM_compN=2*ones(N, 1);
ITERMAX=200;
addpath("util");




%% Measurement Matrix Generation
A=sqrt(1/N)*randn(M, N);


%% Signal Generation (GMM)
wx=cell(N, 1);
mux=cell(N, 1);
sigx=cell(N, 1);
x=zeros(N, 1);


for n=1:N
    wx{n}=rand(GMM_compN(n), 1);
    wx{n}=wx{n}/sum(wx{n});
    mux{n}=randn(GMM_compN(n), 1);
    sigx{n}=abs(randn(GMM_compN(n), 1)+0*ones(GMM_compN(n), 1));
end



for n=1:N
    choise=rand;
    sumprob=0;
    for idx=1:GMM_compN(n)
        sumprob=sumprob+wx{n}(idx);
        if sumprob>=choise
            break;
        end
    end
    x(n)=sqrt(sigx{n}(idx))*randn+mux{n}(idx);
end

%% Noise Generation
sigv=0.1;

v=sqrt(sigv)*randn(M, 1);



%% Linear Model
y=A*x+v;


%% MMSE
[muxhMMSE, tauxhMMSE]=GMM_MMSE(y, A, sigv, wx, mux, sigx);

%% LMMSE
lmux=zeros(N, 1);
lsigx=zeros(N, 1);
for n=1:N
    lmux(n)=wx{n}'*mux{n};
    lsigx(n)=wx{n}'*(sigx{n}+mux{n}.*conj(mux{n}))-abs(lmux(n))^2;
end
CxhLMMSE=(A'*sigv^(-1)*A+diag(lsigx.^(-1)))^(-1);
muxhLMMSE=CxhLMMSE*(A'*sigv^(-1)*y+lmux./lsigx);
tauxhLMMSE=diag(CxhLMMSE);



%% GaBP
[muxhGaBP, tauxhGaBP]=algoGaBP(y, A, sigv, wx, mux, sigx, ITERMAX);


%% CWCU-BP
[muxhCWCUBP, tauxhCWCUBP]=algoCWCUBP(y, A, sigv, wx, mux, sigx);

%% CWCU-EP
[muxhCWCUEP, tauxhCWCUEP]=algoCWCUEP(y, A, sigv, wx, mux, sigx, ITERMAX);

%% CWCU-EP substitude neg var item with prior
[muxhCWCUEP1, tauxhCWCUEP1]=algoCWCUEP1(y, A, sigv, wx, mux, sigx, ITERMAX);


%% CWCU-EP keep neg var or inf if unproceedable
[muxhCWCUEP2, tauxhCWCUEP2]=algoCWCUEP2(y, A, sigv, wx, mux, sigx, ITERMAX);


%% CWCU-EP keep neg var or prior if unproceedable
[muxhCWCUEP3, tauxhCWCUEP3]=algoCWCUEP3(y, A, sigv, wx, mux, sigx, ITERMAX);


