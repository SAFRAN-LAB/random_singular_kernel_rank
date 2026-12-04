% function [sourse, target] = get_random_grid(Dim, d_prime, n_Point, int_len, far_distance)
%     sourse = int_len * rand(n_Point, Dim);
%     target = int_len * rand(n_Point, Dim);
%     target(:, d_prime+1:Dim) = target(:, d_prime+1:Dim) + far_distance;  
% 
% 
%     sourse = sort(sourse)';
%     target = sort(target)';
% end
% 




function [sourse, target] = get_random_grid(Dim, d_prime, n_Point, int_len, far_distance, dist_type)
% GET_RANDOM_GRID Generates source and target particle coordinates in d-dimensions.
%
% Inputs:
%   Dim          - Ambient dimension d (e.g., 1, 2, or 3)
%   d_prime      - Dimension of shared hypersurface (-1: far-field, 0: vertex, 1: edge, 2: face)
%   n_Point      - Number of particles n per domain
%   int_len      - Side length l of the hypercube (e.g., 1)
%   far_distance - Shift distance for dimensions d_prime+1:Dim (use int_len for adjacent sharing)
%   dist_type    - (Optional) 'uniform' (default) or 'gmm' (Gaussian Mixture Model)

    if nargin < 6 || isempty(dist_type)
        dist_type = 'uniform';
    end

    switch lower(dist_type)
        case 'uniform'
            sourse = int_len * rand(n_Point, Dim);
            target = int_len * rand(n_Point, Dim);

        case 'gmm'
            % Generate truncated Gaussian Mixture points strictly inside (0, int_len)^Dim
            % Example: 2-component mixture creating clusters / density gradients
            % Component 1: concentrated near lower-left/shared boundary region (0.25 * int_len)
            % Component 2: concentrated toward interior/opposite region (0.75 * int_len)
            weights = [0.6, 0.4];
            means   = [0.25 * int_len * ones(1, Dim); ...
                       0.75 * int_len * ones(1, Dim)];
            stds    = [0.12 * int_len, 0.15 * int_len];

            sourse = sample_truncated_gmm(n_Point, Dim, int_len, weights, means, stds);
            target = sample_truncated_gmm(n_Point, Dim, int_len, weights, means, stds);

        otherwise
            error('Unsupported dist_type. Use ''uniform'' or ''gmm''.');
    end

    % Shift target domain along non-shared dimensions
    target(:, d_prime+1:Dim) = target(:, d_prime+1:Dim) + far_distance;

    % Sort coordinate-wise and transpose to Dim x n_Point
    sourse = sort(sourse)';
    target = sort(target)';
end

function pts = sample_truncated_gmm(n_Point, Dim, int_len, weights, means, stds)
% Samples n_Point points in Dim dimensions from a Gaussian Mixture Model,
% rejecting any sample outside the open hypercube (0, int_len)^Dim.
    pts = zeros(n_Point, Dim);
    count = 0;
    cum_weights = cumsum(weights / sum(weights));

    while count < n_Point
        % Draw a batch of candidates to minimize loop overhead
        batch_size = ceil((n_Point - count) * 1.5);
        u = rand(batch_size, 1);
        
        % Assign mixture components
        comp = ones(batch_size, 1);
        for c = 2:length(weights)
            comp(u > cum_weights(c-1)) = c;
        end

        % Sample Gaussian points for each chosen component
        candidates = means(comp, :) + stds(comp)' .* randn(batch_size, Dim);

        % Keep only points strictly inside (0, int_len)^Dim
        valid = all(candidates > 0 & candidates < int_len, 2);
        valid_pts = candidates(valid, :);

        num_take = min(size(valid_pts, 1), n_Point - count);
        if num_take > 0
            pts(count+1 : count+num_take, :) = valid_pts(1:num_take, :);
            count = count + num_take;
        end
    end
end