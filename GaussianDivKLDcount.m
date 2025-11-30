function [mup, taup, reset]=GaussianDivKLDcount(muxh, tauxh, mur, taur)
    taup=(1/tauxh-1/taur)^(-1);
    mup=taup*(muxh/tauxh-mur/taur);
    reset=0;
    if taup<=0
        taup=10^8;
        mup=0;
        reset=1;
    end
end