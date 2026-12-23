function res=sigma_s2(x,y)

if (abs(x)<=0.5)&&(abs(y)<=0.5)
    res = 0;
else
    res = 100;
end

end