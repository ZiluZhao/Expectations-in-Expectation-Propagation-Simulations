A=sqrt(1/N)*randn(M, N);


%% Signal Generation (GMM)
wx=cell(N, 1);
mux=cell(N, 1);
sigx=cell(N, 1);
x=zeros(N, 1);


for n=1:N
    wx{n}=rand(GMM_compN(n), 1);
    wx{n}=wx{n}/sum(wx{n});
    mux{n}=8*randn(GMM_compN(n), 1);
    sigx{n}=abs(randn(GMM_compN(n), 1)+0*ones(GMM_compN(n), 1));
end

lmux=zeros(N, 1);
lsigx=zeros(N, 1);
for n=1:N
    lmux(n)=wx{n}'*mux{n};
    lsigx(n)=wx{n}'*(sigx{n}+mux{n}.*conj(mux{n}))-abs(lmux(n))^2;
end

RX=diag(lsigx)+lmux*lmux';
sigv=trace(A*RX*A')/(SNR*M);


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
%sigv=0.1;

v=sqrt(sigv)*randn(M, 1);



%% Linear Model
y=A*x+v;