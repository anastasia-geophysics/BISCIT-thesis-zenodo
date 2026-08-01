%% file to export kmax .mat files to python for easier plotting
%% Export kmax .mat files to Python-friendly CSVs
% Loop over days and frequencies

% === Parameters ===
antenna = 'TG3A_rno28_2048';
days = arrayfun(@(d) sprintf('%03d', d), 67:94, 'UniformOutput', false);        % add days here
frequencies = arrayfun(@(f) sprintf('%.3f', f), 0.10:0.02:1.00, 'UniformOutput', false);

% === Loop ===
for d = 1:length(days)
    day = days{d};

    for f = 1:length(frequencies)
        frequency = frequencies{f};

        % Build input path
        mat_file = sprintf("../outputs/time_window_manipulation/really_no_overlap_window_2048_28d/TG3A/kmax_TG_2025%s_f%s.mat", ...
             day, frequency);

        % Skip if file doesn't exist
        if ~isfile(mat_file)
            fprintf('Skipping missing file: %s\n', mat_file);
            continue;
        end

        % Load the kmax file
        load(mat_file);

        % Define output folders
        output_wave_dir = sprintf('../outputs/kmax_csv/wave_ind/%s/d%s/', antenna, day);
        output_pola_dir = sprintf('../outputs/kmax_csv/pola_ind/%s/d%s/', antenna, day);
        output_kth_dir  = sprintf('../outputs/kmax_csv/kth_ind/%s/d%s/',  antenna, day);
        output_a_all_dir  = sprintf('../outputs/kmax_csv/a_all/%s/d%s/', antenna, day);

        % Create folders if they don't exist
        for dir_path = {output_wave_dir, output_pola_dir, output_kth_dir, output_a_all_dir}
            if ~exist(dir_path{1}, 'dir')
                mkdir(dir_path{1});
            end
        end

        % Write CSVs
        writematrix(wave_ind, sprintf('%sf%s.csv', output_wave_dir, frequency), 'Delimiter', ',');
        writematrix(pola_ind, sprintf('%sf%s.csv', output_pola_dir, frequency), 'Delimiter', ',');
        writematrix(kth_all,  sprintf('%sf%s.csv', output_kth_dir,  frequency), 'Delimiter', ',');
        writematrix(a_all, sprintf('%sf%s.csv', output_a_all_dir, frequency), 'Delimiter',',');
 
        fprintf('Exported: day %s | freq %s\n', day, frequency);
    end
end

fprintf('Done.\n');