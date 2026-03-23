function [T_sz, time_no_ne_idx, time_yes_e_idx] = MFDFA_window(xrange, scale, signals, winlimit)
% MFDFA_WINDOW Multifractal Detrended Fluctuation Analysis on sliding windows
%   [T_sz, time_no_ne_idx, time_yes_e_idx] = MFDFA_window(xrange, scale, signals, winlimit)
%
% Inputs:
%   xrange   - Time range vector (length defines windows)
%   scale    - Vector of scales for fluctuation analysis
%   signals  - Cell array {n_contacts x n_windows} of signal time series
%   winlimit - Adjust the maximum window index to analyze by this limit
%
% Outputs:
%   T_sz          - Table of generalized Hurst exponents (h(q=2)) and MFDFA-derived features
%   time_no_ne_idx- Contacts with failed parabola fits in >=1 window
%   time_yes_e_idx- Contacts with perfect parabola fits across all windows
%
% Requires: MFDFA1() external function

%% Input validation
assert(isvector(scale) && length(scale) > 1, 'scale must be non-empty vector');
assert(iscell(signals), 'signals must be cell array {n_contacts x n_windows}');
[n_contacts, n_windows] = size(signals);
assert(n_windows > winlimit, 'winlimit exceeds available windows');

%% MFDFA preprocessing and local Hurst estimation
scmin = min(scale); scmax = max(scale);
exponents = linspace(log2(scmin), log2(scmax), 19);
scales = round(2.^exponents);
q = linspace(-3, 3, 101);
m = 2;  % Polynomial order

preprocessed = cell(n_contacts, winlimit);
for i = 1:n_contacts
    for j = 1:length(xrange)-winlimit
        signal = signals{i,j};        
        % Quick local Hurst estimate to guide preprocessing (based on suggestion from Ihlen et al 2012)
        X = cumsum(signal - mean(signal));
        F = compute_fluctuation_function(X, scale, m);
        C = polyfit(log2(scale), log2(F), 1);
        H = C(1);
        % Adaptive preprocessing based on Hurst exponent
        preprocessed{i,j} = preprocess_signal(signal, H);        
        % Full MFDFA
        [Hq{i,j}, ~, hq{i,j}, Dq{i,j}, ~] = MFDFA1(preprocessed{i,j}, scales, q, m);
    end
end


%% Identify failed parabola fits (concavity check)
[time_no_ne_idx, time_yes_e_idx, nopar] = check_parabola_concavity(hq, n_contacts);

%% Extract features for contacts with perfect fits
perfect_contacts = find(sum(nopar, 2) == 0);
T_sz = extract_multifractal_features(Hq, hq, Dq, perfect_contacts, q);

end

%% Helper functions
function F = compute_fluctuation_function(X, scale, m)
    F = zeros(size(scale));
    for ns = 1:length(scale)
        segments(ns) = floor(length(X)/scale(ns));
        for v = 1:segments(ns)
            Idx_start = ((v-1)*scale(ns))+1;
            Idx_stop = v*scale(ns);
            Index{v,ns} = Idx_start : Idx_stop;
            X_Idx = X(Index{v,ns});
            C = polyfit(Index{v,ns},X(Index{v,ns}),m);
            fit{v,ns} = polyval(C,Index{v,ns});
            RMS{ns}(v)=sqrt(mean((X_Idx - fit{v,ns}).^2));
        end
        F(ns) = sqrt(mean(RMS{ns}.^2));
    end
end

function sig_x = preprocess_signal(signal, H) %based on suggestions from Ihlen et al (2012)
    if H < 0.2
        sig_x = cumsum(signal - mean(signal));
    elseif H >= 0.2 && H < 1.2
        sig_x = signal;
    elseif H >= 1.2 && H < 1.8
        sig_x = diff(signal);
    elseif  H >= 1.8
        sig_x = diff(diff(signal));
    end
end

function [time_no_ne_idx, time_yes_e_idx, nopar] = check_parabola_concavity(hq, n_contacts)
    nopar = false(n_contacts, size(hq{1},2));
    time_no = cell(n_contacts, 1);
    time_yes = cell(n_contacts, 1);
    
    for j = 1:n_contacts
        for i = 1:size(hq{j},2)
            if ~issorted(hq{j,i}, 'descend')
                nopar(j,i) = true;
            end
        end
        time_no{j} = find(nopar(j,:));
        time_yes{j} = find(~nopar(j,:));
    end
    
    % Contacts with any failed windows vs perfect contacts
    time_no_ne_idx = find(any(nopar, 2));
    time_yes_e_idx = find(~any(nopar, 2));
end

function T_sz = extract_multifractal_features(Hq, hq, Dq, perfect_contacts, q)
    q_idx = find(q == 0, 1);
    Hq_idx = find(floor(q) == 2, 1);
    
    n_perfect = length(perfect_contacts);
    n_windows = size(hq{perfect_contacts(1),1}, 2);
    % Initialize feature arrays
    h_0 = NaN(n_perfect, n_windows);
    h_min = NaN(n_perfect, n_windows);
    h_max = NaN(n_perfect, n_windows);
    MFW_e = NaN(n_perfect, n_windows);
    Dh_min = NaN(n_perfect,n_windows);
    Dh_max = NaN(n_perfect,n_windows);
    Dh_diff = NaN(n_perfect,n_windows);
    L = NaN(n_perfect,n_windows);
    R = NaN(n_perfect,n_windows);
    S_diff = NaN(n_perfect,n_windows);
    Hq_e = NaN(n_perfect,n_windows);
    
    for i = 1:n_perfect
        contact_idx = perfect_contacts(i);
        for j = 1:n_windows
            h_0(i,j) = hq{contact_idx,j}(q_idx);
            h_min(i,j) = min(hq{contact_idx,j});
            h_min_idx = find(hq{contact_idx,j} == h_min(i,j));
            h_max(i,j) = max(hq{contact_idx,j});
            h_max_idx = find(hq{contact_idx,j} == h_max(i,j));            
            MFW_e(i,j) = h_max(i,j) - h_min(i,j);
            Dh_min(i,j) = Dq_e{i,j}(h_min_idx);
            Dh_max(i,j) = Dq_e{i,j}(h_max_idx);
            Dh_diff(i,j) = Dh_max(i,j) - Dh_min(i,j);
            L(i,j) = h_0(i,j) - h_min(i,j);
            R(i,j) = h_max(i,j) - h_0(i,j);
            S_diff(i,j) = R(i,j) - L(i,j);
	        H_e(i,j) = Hq_e{i,j}(Hq_idx);
        end
    end
    
    T_sz = table(h_0, h_min, h_max, MFW_e, Dh_min, Dh_max,Dh_diff, L, R, S_diff,H_e,'VariableNames',...
    {'h0','h_min','h_max','MFW','Dh_min','Dh_max','Dh_diff','L','R','S_diff','Hq'});
end
