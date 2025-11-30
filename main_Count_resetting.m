M=20;
N=10;
GMM_compN=2*ones(N, 1);
ITERMAX=200;
TESTMAX=200;
LOGSNRLISTMAX=11;
addpath("util");

cumResetEP=zeros(LOGSNRLISTMAX, 1);
cumResetEP1=zeros(LOGSNRLISTMAX, 1);
cumResetEP2=zeros(LOGSNRLISTMAX, 1);
cumResetEP3=zeros(LOGSNRLISTMAX, 1);


for logsnrlist=1:LOGSNRLISTMAX
    logSNR=(logsnrlist-1)*3;
    SNR=10^(logSNR/10);
    for test=1:TESTMAX
        rng(test);


        %% Measurement Matrix Generation
        INITIALIZATION;


        %% MMSE
        %[muxhMMSE, tauxhMMSE]=GMM_MMSE(y, A, sigv, wx, mux, sigx);

        %% LMMSE

        % CxhLMMSE=(A'*sigv^(-1)*A+diag(lsigx.^(-1)))^(-1);
        % muxhLMMSE=CxhLMMSE*(A'*sigv^(-1)*y+lmux./lsigx);
        % tauxhLMMSE=diag(CxhLMMSE);



        %% GaBP
        %[muxhGaBP, tauxhGaBP]=algoGaBP(y, A, sigv, wx, mux, sigx, ITERMAX);


        %% CWCU-BP
        %[muxhCWCUBP, tauxhCWCUBP]=algoCWCUBP(y, A, sigv, wx, mux, sigx);

        %% CWCU-EP
        [muxhCWCUEP, tauxhCWCUEP, resetCWCUEP]=algoCWCUEPcount(y, A, sigv, wx, mux, sigx, ITERMAX);

        %% CWCU-EP substitude neg var item with prior
        [muxhCWCUEP1, tauxhCWCUEP1, resetCWCUEP1]=algoCWCUEP1count(y, A, sigv, wx, mux, sigx, ITERMAX);


        %% CWCU-EP keep neg var or inf if unproceedable
        [muxhCWCUEP2, tauxhCWCUEP2, resetCWCUEP2]=algoCWCUEP2count(y, A, sigv, wx, mux, sigx, ITERMAX);


        %% CWCU-EP keep neg var or prior if unproceedable
        [muxhCWCUEP3, tauxhCWCUEP3, resetCWCUEP3]=algoCWCUEP3count(y, A, sigv, wx, mux, sigx, ITERMAX);



        cumResetEP(logsnrlist)=cumResetEP(logsnrlist)+resetCWCUEP;
        cumResetEP1(logsnrlist)=cumResetEP1(logsnrlist)+resetCWCUEP1;
        cumResetEP2(logsnrlist)=cumResetEP2(logsnrlist)+resetCWCUEP2;
        cumResetEP3(logsnrlist)=cumResetEP3(logsnrlist)+resetCWCUEP3;
    end
end



figure;
hold on;
plot([0:3:30], cumResetEP/TESTMAX);
plot([0:3:30], cumResetEP1/TESTMAX);
plot([0:3:30], cumResetEP2/TESTMAX);
plot([0:3:30], cumResetEP3/TESTMAX);

legend("EP Clipping", "EP Prior Anormal", "EP Keeping/Clipping", "EP Keeping/Prior")
xlabel("SNR (dB)");
ylabel("NMSE (dB)");