function res = source_function(x,y)
    if ( (abs(x-2.5)<0.5)&&(abs(y-2.5)<0.5) )
        res = 1.0;
    else
        res = 0.0;
    end  
end