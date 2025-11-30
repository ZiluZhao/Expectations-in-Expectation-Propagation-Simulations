function [mup, taup]=GaussianDivKLD(muxh, tauxh, mur, taur)
    taup=(1/tauxh-1/taur)^(-1);
    mup=taup*(muxh/tauxh-mur/taur);
    if taup<=0
        taup=10^8;
        mup=0;
    end
end