function preamShort = generatePreambleSTF()
    k = [-24 -20 -16 -12 -8 -4 4 8 12 16 20 24];
    vals = (1+1j) * [1 -1 1 -1 -1 1 -1 -1 1 1 1 1];
    
    % The multiplication by a factor of √(13/6) is in order to normalize 
    % the average power of the resulting OFDM symbol, which utilizes 
    % 12 out of 52 subcarriers.
    vals = vals * sqrt(13/6);
   
    S = zeros(1,64);

    % Mapear subportadoras negativas y positivas
    S(64 + k(k < 0) + 1) = vals(k < 0);
    S(k(k > 0) + 1) = vals(k > 0);
    
    s64   = ifft(S);                       % 64 muestras, periodo de 16
    preamShort = repmat(s64(1:16), 1, 10); % 160 muestras
end