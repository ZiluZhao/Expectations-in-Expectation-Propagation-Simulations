function y=logGaussian(x, mu, tau)
    y1=-log(2*pi*tau)/2;
    y2=-abs(x-mu)^2/(2*(tau) );
    y=y1+y2;
end