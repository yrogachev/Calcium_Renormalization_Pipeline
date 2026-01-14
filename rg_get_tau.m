function tau = rg_get_tau(C, thresh)
% correlation time tau where the autocorrelation drops to about 1/e.


if isempty(C) || ~isfinite(C(1)) || C(1) == 0
    tau = NaN;
    return
end

% normalize curve to start at 1
Cn = C / C(1);

% find first index where value drops below threshold
idx = find(Cn <= thresh & isfinite(Cn), 1, 'first');





% if never drops below threshold
if isempty(idx)
    tau = NaN;
    return
end

% if immediate drop at lag 0
if idx == 1
    tau = 0;
    return
end




% linear interpolation
t1 = idx - 2;   % lag time at previous step
t2 = idx - 1;   % lag time at current step
y1 = Cn(idx - 1);
y2 = Cn(idx);


if ~isfinite(y1) || ~isfinite(y2) || y2 == y1
    tau = t2;
    return
end





% interpolation formula
tau = t1 + (thresh - y1) * (t2 - t1) / (y2 - y1);





end