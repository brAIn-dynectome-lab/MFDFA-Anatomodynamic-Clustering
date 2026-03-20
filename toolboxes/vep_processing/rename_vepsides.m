function side_labels = rename_vepsides(resected_labels, atlas_labels)

% establish which side is ipsilateral and which side is contralateral based
% off the resected contact indices
if startsWith(resected_labels{1},"Left") 
    ipsiside = "Left";
    contraside = "Right";
elseif endsWith(resected_labels{1},"L")
    ipsiside = "L";
    contraside = "R";
elseif startsWith(resected_labels{1},"Right")
    ipsiside = "Right";
    contraside = "Left";
elseif endsWith(resected_labels{1},"R")
    ipsiside = "R";
    contraside = "L";
end


for con_no = 1:size(atlas_labels,2)
    if startsWith(atlas_labels{con_no},ipsiside) 
        [vep_side, vep_loc] = strtok(atlas_labels{con_no},'-');
        side_labels{con_no} = strcat("Ip",vep_loc);
    elseif endsWith(atlas_labels{con_no},ipsiside)
        [vep_loc, vep_side] = strtok(atlas_labels{con_no},' ');
        side_labels{con_no} = strcat("Ip-",vep_loc);
    elseif startsWith(atlas_labels{con_no},contraside) 
        [vep_side, vep_loc] = strtok(atlas_labels{con_no},'-');
        side_labels{con_no} = strcat("Con",vep_loc);
    elseif endsWith(atlas_labels{con_no},contraside)
        [vep_loc, vep_side] = strtok(atlas_labels{con_no},' ');
        side_labels{con_no} = strcat("Con-",vep_loc);
    else
        side_labels{con_no} = "Unknown";
    end
end

side_labels =  string(side_labels(~cellfun('isempty',side_labels)));


end