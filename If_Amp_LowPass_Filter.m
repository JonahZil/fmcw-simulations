function y = If_Amp_LowPass_Filter( ...
        x,fs_DAC,fs_sim,gain)
    
    % Anti-aliasing and downsampling
    x = resample(x,1,fs_DAC/fs_sim);
    
    % Second-order Butterworth filter
    [b,a] = butter(2,800e3/(fs_sim/2),'low');
    
    % IF amplification and filtering
    y = gain*filter(b,a,x);

end