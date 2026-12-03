function [z_iso,z_iso_lvl,z_lvl_occ,idx_lvl,idx_iso] = iso_levels_computation(cl_vct,rw_vct,z_map,z_lvl)

% It is assimed a map z = (x,y) where (x,y) is a meshed domain according to
% the convention of "meshgrid" command.

% INPUT
% cl_vct = breakpoints of x dimension ("meshgrid" convention)
% rw_vct = breakpoints of y dimension ("meshgrid" convention)
% z_map  = map of variable z
% z_lvl  = levels of variable z to be evaluated

% OUTPUT
% z_iso     = output of "contourc" function
% z_iso_lvl = found levels in z_iso
% z_lvl_occ = occourences of each levels specified in z_lvl 
% idx_lvl   = column indexes in z_iso reporting levels and corresponding number of (x,y) combinations 
% idx_iso   = column indexes in z_iso reporting only the overall (x,y) combinations of all levels 

% Compute IsoLevels
z_iso = contourc(cl_vct,rw_vct,z_map,z_lvl);

% Define Occurences Vector
z_lvl_occ = zeros(length(z_lvl),1);

% Compute Number of IsoLevels in z_iso
index = 1;
lvls  = 0;
sz_Ts = size(z_iso);
for i = 1 : sz_Ts(2)
    if (i == index)
        lvls  = lvls + 1;
        index = index + z_iso(2, index) + 1;
    end
end

% Compute Levels and Occurences of each Level in z_iso
index = 1;
z_iso_lvl = zeros(lvls,1);
idx_lvl   = zeros(lvls,1);
for i = 1 : lvls
    z_iso_lvl(i,1) = z_iso(1, index);
    idx_lvl(i,1) = index;
    index      = index + z_iso(2, index) + 1;
end
for i = 1 : length(z_lvl)
    z_lvl_occ(i,1) = length(find(z_iso_lvl(:,1) == z_lvl(i)));
end

% Compute Index of Levels Data
idx_iso = (1 : 1 : sz_Ts(2))';
for i = 1 : length(idx_lvl)
    idx_iso = idx_iso(idx_iso~=idx_lvl(i));
end

end

