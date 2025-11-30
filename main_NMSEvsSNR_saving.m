M=20;
N=10;
GMM_compN=2*ones(N, 1);
ITERMAX=100;
TESTMAX=500;
LOGSNRLISTMAX=11;
addpath("util");
addpath("prev");

cumMSEMMSE=zeros(LOGSNRLISTMAX, 1);
cumMSELMMSE=zeros(LOGSNRLISTMAX, 1);
cumMSEBP=zeros(LOGSNRLISTMAX, 1);
cumMSEGaBP=zeros(LOGSNRLISTMAX, 1);
cumMSEEP=zeros(LOGSNRLISTMAX, 1);
cumMSEEP1=zeros(LOGSNRLISTMAX, 1);
cumMSEEP2=zeros(LOGSNRLISTMAX, 1);
cumMSEEP3=zeros(LOGSNRLISTMAX, 1);
cumMSEEP4=zeros(LOGSNRLISTMAX, 1);
cumMSENU=zeros(LOGSNRLISTMAX, 1);
cumNORM=zeros(LOGSNRLISTMAX, 1);


cumVMSELMMSE=zeros(LOGSNRLISTMAX, 1);
cumVMSEBP=zeros(LOGSNRLISTMAX, 1);
cumVMSEGaBP=zeros(LOGSNRLISTMAX, 1);
cumVMSEEP=zeros(LOGSNRLISTMAX, 1);
cumVMSEEP1=zeros(LOGSNRLISTMAX, 1);
cumVMSEEP2=zeros(LOGSNRLISTMAX, 1);
cumVMSEEP3=zeros(LOGSNRLISTMAX, 1);
cumVMSEEP4=zeros(LOGSNRLISTMAX, 1);
cumVMSENU=zeros(LOGSNRLISTMAX, 1);
cumVNORM=zeros(LOGSNRLISTMAX, 1);


muxhGaBP=cell(TESTMAX, LOGSNRLISTMAX);
tauxhGaBP=cell(TESTMAX, LOGSNRLISTMAX);

muxhMMSE=cell(TESTMAX, LOGSNRLISTMAX);
tauxhMMSE=cell(TESTMAX, LOGSNRLISTMAX);

muxhLMMSE=cell(TESTMAX, LOGSNRLISTMAX);
tauxhLMMSE=cell(TESTMAX, LOGSNRLISTMAX);

muxhCWCUBP=cell(TESTMAX, LOGSNRLISTMAX);
tauxhCWCUBP=cell(TESTMAX, LOGSNRLISTMAX);

muxhCWCUEP=cell(TESTMAX, LOGSNRLISTMAX);
tauxhCWCUEP=cell(TESTMAX, LOGSNRLISTMAX);
prolongEP=cell(TESTMAX, LOGSNRLISTMAX);

muxhCWCUEP1=cell(TESTMAX, LOGSNRLISTMAX);
tauxhCWCUEP1=cell(TESTMAX, LOGSNRLISTMAX);
prolongEP1=cell(TESTMAX, LOGSNRLISTMAX);

muxhCWCUEP2=cell(TESTMAX, LOGSNRLISTMAX);
tauxhCWCUEP2=cell(TESTMAX, LOGSNRLISTMAX);
prolongEP2=cell(TESTMAX, LOGSNRLISTMAX);

muxhCWCUEP3=cell(TESTMAX, LOGSNRLISTMAX);
tauxhCWCUEP3=cell(TESTMAX, LOGSNRLISTMAX);
prolongEP3=cell(TESTMAX, LOGSNRLISTMAX);

muxhCWCUEP4=cell(TESTMAX, LOGSNRLISTMAX);
tauxhCWCUEP4=cell(TESTMAX, LOGSNRLISTMAX);
prolongEP4=cell(TESTMAX, LOGSNRLISTMAX);

muxhNU=cell(TESTMAX, LOGSNRLISTMAX);
tauxhNU=cell(TESTMAX, LOGSNRLISTMAX);


xtrue=cell(TESTMAX, LOGSNRLISTMAX);


for logsnrlist=1:LOGSNRLISTMAX
    logSNR=(logsnrlist-1)*3;
    SNR=10^(logSNR/10);
    for test=1:TESTMAX
        rng(test);


        %% Measurement Matrix Generation
        INITIALIZATION_SIMPLE;

        xtrue{test, logsnrlist}=x;


        %% MMSE
        [muxhMMSE{test, logsnrlist}, tauxhMMSE{test, logsnrlist}]=GMM_MMSE(y, A, sigv, wx, mux, sigx);

        %% LMMSE

        CxhLMMSE=(A'*sigv^(-1)*A+diag(lsigx.^(-1)))^(-1);
        muxhLMMSE{test, logsnrlist}=CxhLMMSE*(A'*sigv^(-1)*y+lmux./lsigx);
        tauxhLMMSE{test, logsnrlist}=diag(CxhLMMSE);



        


        %% CWCU-BP
        [muxhCWCUBP{test, logsnrlist}, tauxhCWCUBP{test, logsnrlist}]=algoCWCUBP(y, A, sigv, wx, mux, sigx);

        for n=1:N
            logZaux=zeros(GMM_compN(n), 1);
            muaux=zeros(GMM_compN(n), 1);
            tauaux=zeros(GMM_compN(n), 1);
            for idx=1:GMM_compN(n)
                [logZaux(idx), muaux(idx), tauaux(idx)]=MVGRL(muxhMMSE{test, logsnrlist}(n), tauxhMMSE{test, logsnrlist}(n), 1, mux{n}(idx), sigx{n}(idx));
            end
            for idx=1:GMM_compN(n)
                mux{n}(idx)=muaux(idx);
                sigx{n}(idx)=tauaux(idx);
                wx{n}(idx)=log(wx{n}(idx))+logZaux(idx);
            end
            wx{n}=log2plist(wx{n});
        end


        %% GaBP
        %[muxhGaBP{test, logsnrlist}, tauxhGaBP{test, logsnrlist}]=algoGaBP(y, A, sigv, wx, mux, sigx, ITERMAX);

        %% CWCU-EP
        [muxhCWCUEP{test, logsnrlist}, tauxhCWCUEP{test, logsnrlist}, prolongEP{test, logsnrlist}]=algoCWCUEP(y, A, sigv, wx, mux, sigx, ITERMAX);

        %% CWCU-EP substitude neg var item with prior
        [muxhCWCUEP1{test, logsnrlist}, tauxhCWCUEP1{test, logsnrlist}, prolongEP1{test, logsnrlist}]=algoCWCUEP1(y, A, sigv, wx, mux, sigx, ITERMAX);


        %% CWCU-EP keep neg var or inf if unproceedable
        [muxhCWCUEP2{test, logsnrlist}, tauxhCWCUEP2{test, logsnrlist}, prolongEP2{test, logsnrlist}]=algoCWCUEP2(y, A, sigv, wx, mux, sigx, ITERMAX);


        %% CWCU-EP keep neg var or prior if unproceedable
        [muxhCWCUEP3{test, logsnrlist}, tauxhCWCUEP3{test, logsnrlist}, prolongEP3{test, logsnrlist}]=algoCWCUEP3(y, A, sigv, wx, mux, sigx, ITERMAX);


        %% CWCU-EP keep neg var no checking, use prior if unproceedable
        [muxhCWCUEP4{test, logsnrlist}, tauxhCWCUEP4{test, logsnrlist}, prolongEP4{test, logsnrlist}]=algoCWCUEP4(y, A, sigv, wx, mux, sigx, ITERMAX);


        %% NOISE Unbiasing
        [muxhNU{test, logsnrlist}, tauxhNU{test, logsnrlist}]=algoNoiseUnbiasing(y, A, sigv, wx, mux, sigx, ITERMAX);


        cumMSEMMSE(logsnrlist)=getCumMSE(cumMSEMMSE(logsnrlist), muxhMMSE{test, logsnrlist}, x);
        %cumMSEGaBP(logsnrlist)=getCumMSE(cumMSEGaBP(logsnrlist), muxhGaBP{test, logsnrlist}, x);
        cumMSELMMSE(logsnrlist)=getCumMSE(cumMSELMMSE(logsnrlist), muxhLMMSE{test, logsnrlist}, x);
        cumMSEBP(logsnrlist)=getCumMSE(cumMSEBP(logsnrlist), muxhCWCUBP{test, logsnrlist}, x);
        cumMSEEP(logsnrlist)=getCumMSE(cumMSEEP(logsnrlist), muxhCWCUEP{test, logsnrlist}, x);
        cumMSEEP1(logsnrlist)=getCumMSE(cumMSEEP1(logsnrlist), muxhCWCUEP1{test, logsnrlist}, x);
        cumMSEEP2(logsnrlist)=getCumMSE(cumMSEEP2(logsnrlist), muxhCWCUEP2{test, logsnrlist}, x);
        cumMSEEP3(logsnrlist)=getCumMSE(cumMSEEP3(logsnrlist), muxhCWCUEP3{test, logsnrlist}, x);
        cumMSEEP4(logsnrlist)=getCumMSE(cumMSEEP4(logsnrlist), muxhCWCUEP4{test, logsnrlist}, x);
        cumMSENU(logsnrlist)=getCumMSE(cumMSENU(logsnrlist), muxhNU{test, logsnrlist}, x);
        cumNORM(logsnrlist)=getCumMSE(cumNORM(logsnrlist), zeros(N, 1), x);


        cumVMSELMMSE(logsnrlist)=getCumMSE(cumVMSELMMSE(logsnrlist), muxhLMMSE{test, logsnrlist}, muxhMMSE{test, logsnrlist});
        
        cumVMSEBP(logsnrlist)=getCumMSE(cumVMSEBP(logsnrlist), muxhCWCUBP{test, logsnrlist}, muxhMMSE{test, logsnrlist});
        %cumVMSEGaBP(logsnrlist)=getCumMSE(cumVMSEGaBP(logsnrlist), muxhGaBP{test, logsnrlist}, muxhMMSE{test, logsnrlist});
        cumVMSEEP(logsnrlist)=getCumMSE(cumVMSEEP(logsnrlist), muxhCWCUEP{test, logsnrlist}, muxhMMSE{test, logsnrlist});
        cumVMSEEP1(logsnrlist)=getCumMSE(cumVMSEEP1(logsnrlist), muxhCWCUEP1{test, logsnrlist}, muxhMMSE{test, logsnrlist});
        cumVMSEEP2(logsnrlist)=getCumMSE(cumVMSEEP2(logsnrlist), muxhCWCUEP2{test, logsnrlist}, muxhMMSE{test, logsnrlist});
        cumVMSEEP3(logsnrlist)=getCumMSE(cumVMSEEP3(logsnrlist), muxhCWCUEP3{test, logsnrlist}, muxhMMSE{test, logsnrlist});
        cumVMSEEP4(logsnrlist)=getCumMSE(cumVMSEEP4(logsnrlist), muxhCWCUEP4{test, logsnrlist}, muxhMMSE{test, logsnrlist});
        cumVMSENU(logsnrlist)=getCumMSE(cumVMSENU(logsnrlist), muxhNU{test, logsnrlist}, muxhMMSE{test, logsnrlist});
        cumVNORM(logsnrlist)=getCumMSE(cumVNORM(logsnrlist), zeros(N, 1), muxhMMSE{test, logsnrlist});
        
    end
end



figure;
hold on;
plot([0:3:30], 10*log10(cumMSEMMSE./cumNORM));
plot([0:3:30], 10*log10(cumMSELMMSE./cumNORM));
%plot([0:3:30], 10*log10(cumMSEBP./cumNORM));
plot([0:3:30], 10*log10(cumMSEGaBP./cumNORM));
plot([0:3:30], 10*log10(cumMSEEP./cumNORM));
plot([0:3:30], 10*log10(cumMSEEP1./cumNORM));
plot([0:3:30], 10*log10(cumMSEEP2./cumNORM));
plot([0:3:30], 10*log10(cumMSEEP3./cumNORM));
plot([0:3:30], 10*log10(cumMSEEP4./cumNORM));
plot([0:3:30], 10*log10(cumMSENU./cumNORM));

legend("MMSE", "LMMSE", "CWCU-BP",  "EP Clipping", "EP Prior Anormal", "EP Keeping/Clipping", "EP Keeping/Prior", "EP Keeping/No Checking", "Noise Unbiasing")
xlabel("SNR (dB)");
ylabel("NMSE (dB)");



figure;
hold on;
plot([0:3:30], 10*log10(cumVMSELMMSE./cumVNORM));
plot([0:3:30], 10*log10(cumVMSEBP./cumVNORM));
%plot([0:3:30], 10*log10(cumVMSEGaBP./cumVNORM));
plot([0:3:30], 10*log10(cumVMSEEP./cumVNORM));
plot([0:3:30], 10*log10(cumVMSEEP1./cumVNORM));
plot([0:3:30], 10*log10(cumVMSEEP2./cumVNORM));
plot([0:3:30], 10*log10(cumVMSEEP3./cumVNORM));
plot([0:3:30], 10*log10(cumVMSEEP4./cumVNORM));
plot([0:3:30], 10*log10(cumVMSENU./cumVNORM));

legend("LMMSE", "CWCU-BP", "EP Clipping", "EP Prior Anormal", "EP Keeping/Clipping", "EP Keeping/Prior", "EP Keeping/No Checking", "NU")
xlabel("SNR (dB)");
ylabel("NMSE (dB)");