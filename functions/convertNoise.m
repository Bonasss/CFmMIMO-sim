function noiseVar = convertNoise(noisePower, format)
    % Checking noise format is among the valid formats
    if format == "dbw"
        noiseVar = db2pow(noisePower);
    elseif format == "w"
        noiseVar = noisePower;
    elseif format == "dbm"
        noiseVar = db2pow(noisePower - 30);
    else
        error("Noise format not valid!")
    end
end