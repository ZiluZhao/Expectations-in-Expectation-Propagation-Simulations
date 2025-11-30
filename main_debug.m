M=10;
N=10;
GMM_compN=2*ones(N, 1);
ITERMAX=500;
addpath("util");

rng(5);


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
    wx{n}=[1; 0];
    wx{n}=wx{n}/sum(wx{n});
    mux{n}=[0; 3];
    sigx{n}=[1; 1];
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
sigv=0.01;

v=sqrt(sigv)*randn(M, 1);



%% Linear Model
y=A*x+v;


%% MMSE
[muxhMMSE, tauxhMMSE]=GMM_MMSE(y, A, sigv, wx, mux, sigx);

%% LMMSE



%%pseudo prior
ppwx=cell(N, 1);
ppmux=cell(N, 1);
ppsigx=cell(N, 1);

for n=1:N
    ppwx{n}=zeros(GMM_compN(n), 1);
    ppmux{n}=zeros(GMM_compN(n), 1);
    ppsigx{n}=zeros(GMM_compN(n), 1);
end


for n=1:N
    logweight=zeros(GMM_compN(n), 1);
    for cn=1:GMM_compN(n)
        [auxW, auxMu, auxTau]=MVGRL(muxhMMSE(n), tauxhMMSE(n), 1, mux{n}(cn), sigx{n}(cn));
        logweight(cn)=auxW+log(wx{n}(cn));
        ppmux{n}(cn)=auxMu;
        ppsigx{n}(cn)=auxTau;
    end
    ppwx{n}=log2plist(logweight);
end

%% GaBP
[muxhGaBP, tauxhGaBP]=algoGaBP(y, A, sigv, wx, mux, sigx, ITERMAX);


%% LMMSE
lmux=zeros(N, 1);
lsigx=zeros(N, 1);
for n=1:N
    lmux(n)=wx{n}'*mux{n};
    lsigx(n)=wx{n}'*(sigx{n}+mux{n}.*conj(mux{n}))-abs(lmux(n))^2;
end
CxhMMSE=(A'*sigv^(-1)*A+diag(lsigx.^(-1)))^(-1);
muxhLMMSE=CxhMMSE*(A'*sigv^(-1)*y+lmux./lsigx);



