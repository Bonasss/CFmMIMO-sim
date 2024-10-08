function [flattened_data1, flattened_data2] = flatten_matrices(matrix1, matrix2)
    % check if it is 3D
    if ndims(matrix1) ~= 3 || ndims(matrix2) ~= 3
        error('Both inputs must be 3D matrices.');
    end
    
    % faltten matrix
    flattened_data1 = reshape(matrix1, [], 1); 
    flattened_data2 = reshape(matrix2, [], 1); 
end
