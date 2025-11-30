function [int2l, int2r]=intsec(int1l, int1r, intl, intr)
    if intl<int1l 
        if intr<int1l
            int2l=zeros(2, 1);
            int2r=zeros(2, 1);

            int2l(1)=intl;
            int2r(1)=intr;

            int2l(2)=int1l;
            int2r(2)=int1r;


        elseif intr>=int1l && intr<=int1r
            int2l=intl;
            int2r=int1r;
        else
            int2l=intl;
            int2r=intr;

        end
    elseif intl>=int1l && intl<=int1r
        int2l=int1l;
        if intr<=int1r
            
            int2r=int1r;
        else
            int2r=intr;
        end
    else
        int2l=zeros(2, 1);
        int2r=zeros(2, 1);

        int2l(1)=int1l;
        int2r(1)=int1r;

        int2l(2)=intl;
        int2r(2)=intr;
    end


end