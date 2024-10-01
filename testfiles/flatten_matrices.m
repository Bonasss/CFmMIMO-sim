function [flattened_data1, flattened_data2] = flatten_matrices(matrix1, matrix2)
    % 检查输入矩阵是否为三维
    if ndims(matrix1) ~= 3 || ndims(matrix2) ~= 3
        error('Both inputs must be 3D matrices.');
    end
    
    % 展平矩阵
    flattened_data1 = reshape(matrix1, [], 1); % 展平第一个矩阵
    flattened_data2 = reshape(matrix2, [], 1); % 展平第二个矩阵
end
