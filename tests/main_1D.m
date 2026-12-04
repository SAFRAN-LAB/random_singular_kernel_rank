clear;
clc;

% Automatically add ../src to MATLAB path regardless of current working folder
src_dir = fullfile('..', 'src');
addpath(src_dir);

src_dir = fullfile('..', 'src');
addpath(src_dir);
    
% Define ../output folder and create it automatically if it doesn't exist
output_dir = fullfile('..', 'output');
if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

set(0, 'DefaultFigureVisible', 'on');    % Turn it 'off' if You don't want to see the histograms

kernel_choice = 'kernel_1';
% Kernel choice:
% 'kernel_1' = 1/r             'kernel_2' = log r
% 'kernel_3' = sin r           'kernel_4' = exp(ir)/r
% 'kernel_5' = 1/sqrt(1 + r)   'kernel_6' = exp(-r)
% 'kernel_7' = r

Dim = 1;
d_prime = 0;                      % Use 0 for vertex-sharing

n_Point = [250, 500];             %, 1000, 2000, 4000, 8000, 16000, 32000
N_values = n_Point.^Dim;

total_Num_of_Exp = 500;            % Use 2000 for N <= 8100, 500 for larger N
tol = 1e-12;

int_len = 1;
far_distance = 1; % Use 2 for far-field (d_prime = -1), 1 for vertex-sharing (d_prime = 0)

fprintf('\n-----------------------------------------------------------\n');
fprintf('-----------------------------------------------------------\n');
fprintf('\nThe experiment is done for %s.\n', kernel_choice);
fprintf('The domains are %d-dimensional.\n', Dim);
print_dmonain_details(d_prime, far_distance);
fprintf('\n-----------------------------------------------------------\n');
fprintf('-----------------------------------------------------------\n');

% Initialize parallel pool and attach src/ files for parfor workers
pool = gcp('nocreate');
numWorkers = 8;           % Change the number of workers for depending on available threads
if isempty(pool)
    c = parcluster('local');
    c.NumWorkers = numWorkers;
    pool = parpool(c, numWorkers);
end
addAttachedFiles(pool, { ...
    fullfile(src_dir, 'get_random_grid.m'), ...
    fullfile(src_dir, 'generate_kernel_matrix_and_get_rank.m'), ...
    fullfile(src_dir, 'ker_fun.m'), ...
    fullfile(src_dir, 'get_rank.m'), ...
    fullfile(src_dir, 'print_dmonain_details.m')});

% Loop over each value of N
for n_idx = 1 : length(N_values)
    nP = n_Point(n_idx);
    N = N_values(n_idx);

    fprintf('Matrix size is = %d x %d \n', N, N);
    get_rank_ker_mat = zeros(1, total_Num_of_Exp);

    parfor count = 1 : total_Num_of_Exp
        [X, Y] = get_random_grid(Dim, d_prime, nP, int_len, far_distance, 'uniform');
        [~, get_rank_ker_mat(count)] = generate_kernel_matrix_and_get_rank(X, Y, kernel_choice, tol);
    end

    % Plot histogram
    figure;
    histogram(get_rank_ker_mat, 'Normalization', 'probability'); % Plot histogram normalized to show probabilities
    title(sprintf('Histogram of Random Rank of the Kernel Matrix (N = %d)', N));
    xlabel('Bins');
    ylabel('Probability');

    fprintf('\nMean rank of the Kernel Matrix: %.4f\n', mean(get_rank_ker_mat));
    fprintf('Variance of rank of the Kernel Matrix: %.4f\n\n', var(get_rank_ker_mat));
    fprintf('-----------------------------------------------------------\n');

    % Save the histogram as a PDF in ../output
    pdf_filename = fullfile(output_dir, sprintf('histogram_rank_kernel_matrix_%s_Dim%d_N_%d.pdf', kernel_choice, Dim, N));
    saveas(gcf, pdf_filename);

    % Save the get_rank_ker_mat array to a .mat file in ../output
    mat_filename = fullfile(output_dir, sprintf('get_rank_ker_mat_%s_Dim%d_N_%d.mat', kernel_choice, Dim, N));
    save(mat_filename, 'get_rank_ker_mat');
end