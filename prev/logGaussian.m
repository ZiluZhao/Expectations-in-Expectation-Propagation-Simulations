function y=logGaussian(x, m, tau)
    y1=-1/2*log(2*pi*tau);
    y2=-(x-m)^2/(2*tau);
    y=y1+y2;
end