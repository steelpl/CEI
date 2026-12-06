function [CIa1, CIw1, CIa2, CIw2] = legacy_cei_cell(P, W, noStorms, noTimes, nYears)
%LEGACY_CEI_CELL Original CEI computation for one grid cell (reference).
%
%   Lines copied from 2021/06.TPW_3hourly/b1cal_Ex_R_PW_Prob.m (inner loop,
%   CEI part only) for regression testing. Requires findpeaks (Signal
%   Processing Toolbox) and invprctile.m (File Exchange, D. L. Shrestha)
%   on the path. Do not use for analysis.

minInterval = 4.5;
P = double(P(:)); W = double(W(:));
CIa1 = NaN; CIw1 = NaN; CIa2 = NaN; CIw2 = NaN;

% movesum
P1 = movsum(P,[noTimes-1,0],'omitnan');
W1 = movsum(W,[noTimes-1,0],'omitnan');

% stepsum
P2 = P1(noTimes:noTimes:size(P1,1),1);
W2 = W1(noTimes:noTimes:size(P1,1),1);

% for move sum
[pks,locs] = findpeaks(P1,'MinPeakDistance',max(minInterval*(24/3),noTimes));
if size(pks,1)>=nYears*noStorms
    Piv = [pks,locs];
    Piv = sortrows(Piv,-1);
    Piv(nYears*noStorms+1:end,:) = [];
    Piv = sortrows(Piv,2);
    Pex = Piv(:,1);
    idxP = Piv(:,2);
    Wex=W1(idxP);

    Fep = invprctile(P1,Pex);
    Fw = invprctile(W1,Wex);
    CIa1 = 1-mean((Fep-Fw)./(Fep-0.5));

    Fep = invprctile(P1(P1>0),Pex);
    Fw = invprctile(W1(P1>0),Wex);
    CIw1 = 1-mean((Fep-Fw)./(Fep-0.5));
end

% for step sum
[pks,locs] = findpeaks(P2,'MinPeakDistance',minInterval*(24/(3*noTimes)));
if size(pks,1)>=nYears*noStorms
    Piv = [pks,locs];
    Piv = sortrows(Piv,-1);
    Piv(nYears*noStorms+1:end,:) = [];
    Piv = sortrows(Piv,2);
    Pex = Piv(:,1);
    idxP = Piv(:,2);
    Wex=W2(idxP);

    Fep = invprctile(P2,Pex);
    Fw = invprctile(W2,Wex);
    CIa2 = mean(1-(Fep-Fw)./(Fep-0.5));

    Fep = invprctile(P2(P2>0),Pex);
    Fw = invprctile(W2(P2>0),Wex);
    CIw2 = mean(1-(Fep-Fw)./(Fep-0.5));
end
end
