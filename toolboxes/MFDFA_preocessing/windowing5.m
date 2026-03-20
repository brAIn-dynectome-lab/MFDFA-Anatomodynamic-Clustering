function [feats, chan_e] = windowing5(data,channels,time)
disp('Segment the data into 5 second windows')
overlapwin5 = 1:2500:length(time);
P = zeros(size(data,1),size(data,2));
for chi = 1:size(data,1)
	P(chi,:) = filtersz(data,chi, num);
	for win = 1:length(overlapwin5)-2
		P_win{chi,win} = P(chi,overlapwin5(win):overlapwin5(win)+4999);
	end
end

disp('Perform MFDFA')
winlimit = 2;
scales = [512, 1024, 2048, 4096];
[T_sz,time_no_ne_idx, time_yes_e_idx] = MFDFA_window(overlapwin5, scales, P_win, winlimit);
feats = table2struct(T_sz);
disp('Removing channels which do not display concavity consistently')
%get the channels in which there is no parabola
for i = 1:length(time_no_ne_idx)
    chan_ne{i} = channels(time_no_ne_idx(i)).Name;
end

for i = 1:length(time_yes_e_idx)
    chan_e{i} = channels(time_yes_e_idx(i)).Name;
end

if isempty(time_no_ne_idx) ==0
    for i = 1:length(time_no_ne_idx)
        chan_e{time_no_ne_idx(i)} = [];
    end
end
chan_e = chan_e(~cellfun(@isempty, chan_e));

end

function filtered_data = filtersz(data,chan_no)
Fs = 1000;
if Fs == 1000
    [b,a] = butter(3,[1,300]/(Fs/2),'bandpass');
    ripple_up_lim = 250;
else
    disp('Sampling Frequency Unspecified')
end
d1 = designfilt('bandstopiir','FilterOrder',2, ...
               'HalfPowerFrequency1',59,'HalfPowerFrequency2',61, ...
               'DesignMethod','butter','SampleRate',Fs);
d2 = designfilt('bandstopiir','FilterOrder',2,...
                'HalfPowerFrequency1',119,'HalfPowerFrequency2',121,...
                'DesignMethod','butter','SampleRate',Fs);
d3 = designfilt('bandstopiir','FilterOrder',2,...
                'HalfPowerFrequency1',239,'HalfPowerFrequency2',241, ...
                'DesignMethod','butter','SampleRate',Fs);


filtered_data = filtfilt(d3,filtfilt(d2,filtfilt(d1,filter(b,a,data(chan_no,:)))));
end
