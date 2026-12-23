function res=sigma_s_unit(x,y)

if ( (abs(x-1.25)<0.25)&&(abs(y-1.25)<0.25) )
    res = 0.0;
elseif ( (abs(x-1.25)<0.25)&&(abs(y-2.50)<0.25) )
    res = 0.0;
elseif ( (abs(x-1.25)<0.25)&&(abs(y-3.75)<0.25) )
    res = 0.0;
elseif ( (abs(x-1.75)<0.25)&&(abs(y-1.75)<0.25) )
    res = 0.0;
elseif ( (abs(x-1.75)<0.25)&&(abs(y-3.25)<0.25) )
    res = 0.0;
elseif ( (abs(x-2.50)<0.25)&&(abs(y-1.25)<0.25) )
    res = 0.0;
elseif ( (abs(x-3.25)<0.25)&&(abs(y-1.75)<0.25) )
    res = 0.0;
elseif ( (abs(x-3.25)<0.25)&&(abs(y-3.25)<0.25) )
    res = 0.0;
elseif ( (abs(x-3.75)<0.25)&&(abs(y-1.25)<0.25) )
    res = 0.0;
elseif ( (abs(x-3.75)<0.25)&&(abs(y-2.50)<0.25) )
    res = 0.0;
elseif ( (abs(x-3.75)<0.25)&&(abs(y-3.75)<0.25) )
    res = 0.0;
else
    res = 1.0;
end 

end