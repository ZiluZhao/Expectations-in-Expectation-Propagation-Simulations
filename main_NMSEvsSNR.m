M=10;
N=10;
GMM_compN=2*ones(N, 1);
ITERMAX=200;
TESTMAX=200;
LOGSNRLISTMAX=15;
addpath("util");


cumMSELMMSE=zeros(LOGSNRLISTMAX, 1);
cumMSEBP=zeros(LOGSNRLISTMAX, 1);
cumMSEEP=zeros(LOGSNRLISTMAX, 1);
cumMSEEP1=zeros(LOGSNRLISTMAX, 1);
cumMSEEP2=zeros(LOGSNRLISTMAX, 1);
cumMSEEP3=zeros(LOGSNRLISTMAX, 1);
cumNORM=zeros(LOGSNRLISTMAX, 1);


for logsnrlist=1:LOGSNRLISTMAX
    logSNR=(logsnrlist-5)*3;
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
        [muxhCWCUEP, tauxhCWCUEP]=algoCWCUEP(y, A, sigv, wx, mux, sigx, ITERMAX);

        %% CWCU-EP substitude neg var item with prior
        [muxhCWCUEP1, tauxhCWCUEP1]=algoCWCUEP1(y, A, sigv, wx, mux, sigx, ITERMAX);


        %% CWCU-EP keep neg var or inf if unproceedable
        [muxhCWCUEP2, tauxhCWCUEP2]=algoCWCUEP2(y, A, sigv, wx, mux, sigx, ITERMAX);


        %% CWCU-EP keep neg var or prior if unproceedable
        [muxhCWCUEP3, tauxhCWCUEP3]=algoCWCUEP3(y, A, sigv, wx, mux, sigx, ITERMAX);


        cumMSELMMSE(logsnrlist)=getCumMSE(cumMSELMMSE(logsnrlist), muxhLMMSE, muxhMMSE);
        cumMSEBP(logsnrlist)=getCumMSE(cumMSEBP(logsnrlist), muxhCWCUBP, muxhMMSE);
        cumMSEEP(logsnrlist)=getCumMSE(cumMSEEP(logsnrlist), muxhCWCUEP, muxhMMSE);
        cumMSEEP1(logsnrlist)=getCumMSE(cumMSEEP1(logsnrlist), muxhCWCUEP1, muxhMMSE);
        cumMSEEP2(logsnrlist)=getCumMSE(cumMSEEP2(logsnrlist), muxhCWCUEP2, muxhMMSE);
        cumMSEEP3(logsnrlist)=getCumMSE(cumMSEEP3(logsnrlist), muxhCWCUEP3, muxhMMSE);

        cumNORM(logsnrlist)=getCumMSE(cumNORM(logsnrlist), zeros(N, 1), muxhMMSE);
    end
end



figure;
hold on;
plot([0:3:30], 10*log10(cumMSELMMSE./cumNORM));
plot([0:3:30], 10*log10(cumMSEBP./cumNORM));
plot([0:3:30], 10*log10(cumMSEEP./cumNORM));
plot([0:3:30], 10*log10(cumMSEEP1./cumNORM));
plot([0:3:30], 10*log10(cumMSEEP2./cumNORM));
plot([0:3:30], 10*log10(cumMSEEP3./cumNORM));

legend("LMMSE", "CWCU-BP", "EP Clipping", "EP Prior Anormal", "EP Keeping/Clipping", "EP Keeping/Prior")
xlabel("SNR (dB)");
ylabel("NMSE (dB)");