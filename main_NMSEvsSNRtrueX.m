M=20;
N=10;
GMM_compN=2*ones(N, 1);
ITERMAX=40;
TESTMAX=200;
LOGSNRLISTMAX=11;
addpath("util");

cumMSEMMSE=zeros(LOGSNRLISTMAX, 1);
cumMSELMMSE=zeros(LOGSNRLISTMAX, 1);
cumMSEBP=zeros(LOGSNRLISTMAX, 1);
cumMSEEP=zeros(LOGSNRLISTMAX, 1);
cumMSEEP1=zeros(LOGSNRLISTMAX, 1);
cumMSEEP2=zeros(LOGSNRLISTMAX, 1);
cumMSEEP3=zeros(LOGSNRLISTMAX, 1);
cumMSEEP4=zeros(LOGSNRLISTMAX, 1);
cumNORM=zeros(LOGSNRLISTMAX, 1);


cumVMSELMMSE=zeros(LOGSNRLISTMAX, 1);
cumVMSEBP=zeros(LOGSNRLISTMAX, 1);
cumVMSEEP=zeros(LOGSNRLISTMAX, 1);
cumVMSEEP1=zeros(LOGSNRLISTMAX, 1);
cumVMSEEP2=zeros(LOGSNRLISTMAX, 1);
cumVMSEEP3=zeros(LOGSNRLISTMAX, 1);
cumVMSEEP4=zeros(LOGSNRLISTMAX, 1);
cumVNORM=zeros(LOGSNRLISTMAX, 1);


for logsnrlist=1:LOGSNRLISTMAX
    logSNR=(logsnrlist-1)*3;
    SNR=10^(logSNR/10);
    for test=1:TESTMAX
        rng(test);


        %% Measurement Matrix Generation
        INITIALIZATION;


        %% MMSE
        [muxhMMSE, tauxhMMSE]=GMM_MMSE(y, A, sigv, wx, mux, sigx);

        %% LMMSE

        CxhLMMSE=(A'*sigv^(-1)*A+diag(lsigx.^(-1)))^(-1);
        muxhLMMSE=CxhLMMSE*(A'*sigv^(-1)*y+lmux./lsigx);
        tauxhLMMSE=diag(CxhLMMSE);



        %% GaBP
        %[muxhGaBP, tauxhGaBP]=algoGaBP(y, A, sigv, wx, mux, sigx, ITERMAX);


        %% CWCU-BP
        [muxhCWCUBP, tauxhCWCUBP]=algoCWCUBP(y, A, sigv, wx, mux, sigx);

        %% CWCU-EP
        [muxhCWCUEP, tauxhCWCUEP, prolongEP]=algoCWCUEP(y, A, sigv, wx, mux, sigx, ITERMAX);

        %% CWCU-EP substitude neg var item with prior
        [muxhCWCUEP1, tauxhCWCUEP1, prolongEP1]=algoCWCUEP1(y, A, sigv, wx, mux, sigx, ITERMAX);


        %% CWCU-EP keep neg var or inf if unproceedable
        [muxhCWCUEP2, tauxhCWCUEP2, prolongEP2]=algoCWCUEP2(y, A, sigv, wx, mux, sigx, ITERMAX);


        %% CWCU-EP keep neg var or prior if unproceedable
        [muxhCWCUEP3, tauxhCWCUEP3, prolongEP3]=algoCWCUEP3(y, A, sigv, wx, mux, sigx, ITERMAX);


        %% CWCU-EP keep neg var no checking, use prior if unproceedable
        [muxhCWCUEP4, tauxhCWCUEP4, prolongEP4]=algoCWCUEP4(y, A, sigv, wx, mux, sigx, ITERMAX);



        cumMSEMMSE(logsnrlist)=getCumMSE(cumMSEMMSE(logsnrlist), muxhMMSE, x);
        cumMSELMMSE(logsnrlist)=getCumMSE(cumMSELMMSE(logsnrlist), muxhLMMSE, x);
        cumMSEBP(logsnrlist)=getCumMSE(cumMSEBP(logsnrlist), muxhCWCUBP, x);
        cumMSEEP(logsnrlist)=getCumMSE(cumMSEEP(logsnrlist), muxhCWCUEP, x);
        cumMSEEP1(logsnrlist)=getCumMSE(cumMSEEP1(logsnrlist), muxhCWCUEP1, x);
        cumMSEEP2(logsnrlist)=getCumMSE(cumMSEEP2(logsnrlist), muxhCWCUEP2, x);
        cumMSEEP3(logsnrlist)=getCumMSE(cumMSEEP3(logsnrlist), muxhCWCUEP3, x);
        cumMSEEP4(logsnrlist)=getCumMSE(cumMSEEP4(logsnrlist), muxhCWCUEP4, x);
        cumNORM(logsnrlist)=getCumMSE(cumNORM(logsnrlist), zeros(N, 1), x);


        cumVMSELMMSE(logsnrlist)=getCumMSE(cumVMSELMMSE(logsnrlist), muxhLMMSE, muxhMMSE);
        cumVMSEBP(logsnrlist)=getCumMSE(cumVMSEBP(logsnrlist), muxhCWCUBP, muxhMMSE);
        cumVMSEEP(logsnrlist)=getCumMSE(cumVMSEEP(logsnrlist), muxhCWCUEP, muxhMMSE);
        cumVMSEEP1(logsnrlist)=getCumMSE(cumVMSEEP1(logsnrlist), muxhCWCUEP1, muxhMMSE);
        cumVMSEEP2(logsnrlist)=getCumMSE(cumVMSEEP2(logsnrlist), muxhCWCUEP2, muxhMMSE);
        cumVMSEEP3(logsnrlist)=getCumMSE(cumVMSEEP3(logsnrlist), muxhCWCUEP3, muxhMMSE);
        cumVMSEEP4(logsnrlist)=getCumMSE(cumVMSEEP4(logsnrlist), muxhCWCUEP4, muxhMMSE);
        cumVNORM(logsnrlist)=getCumMSE(cumNORM(logsnrlist), zeros(N, 1), muxhMMSE);
        
    end
end



figure;
hold on;
plot([0:3:30], 10*log10(cumMSEMMSE./cumNORM));
plot([0:3:30], 10*log10(cumMSELMMSE./cumNORM));
plot([0:3:30], 10*log10(cumMSEBP./cumNORM));
plot([0:3:30], 10*log10(cumMSEEP./cumNORM));
plot([0:3:30], 10*log10(cumMSEEP1./cumNORM));
plot([0:3:30], 10*log10(cumMSEEP2./cumNORM));
plot([0:3:30], 10*log10(cumMSEEP3./cumNORM));
plot([0:3:30], 10*log10(cumMSEEP4./cumNORM));

legend("MMSE", "LMMSE", "CWCU-BP", "EP Clipping", "EP Prior Anormal", "EP Keeping/Clipping", "EP Keeping/Prior", "EP Keeping/No Checking")
xlabel("SNR (dB)");
ylabel("NMSE (dB)");



figure;
hold on;
plot([0:3:30], 10*log10(cumVMSELMMSE./cumVNORM));
plot([0:3:30], 10*log10(cumVMSEBP./cumVNORM));
plot([0:3:30], 10*log10(cumVMSEEP./cumVNORM));
plot([0:3:30], 10*log10(cumVMSEEP1./cumVNORM));
plot([0:3:30], 10*log10(cumVMSEEP2./cumVNORM));
plot([0:3:30], 10*log10(cumVMSEEP3./cumVNORM));
plot([0:3:30], 10*log10(cumVMSEEP4./cumVNORM));

legend("LMMSE", "CWCU-BP", "EP Clipping", "EP Prior Anormal", "EP Keeping/Clipping", "EP Keeping/Prior", "EP Keeping/No Checking")
xlabel("SNR (dB)");
ylabel("NMSE (dB)");