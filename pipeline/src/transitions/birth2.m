% This function will take in the current state matrix, and column defs,
% and the initial age and race proportion definitions and proportions
% that are used to define the inital population, and the inflow proportion
% for syphilis - add meth status, peh status assignment

function [birthMatrix, birthTally] = birth2(state_matrix, StateMatCols, age_def, race_def, race_prop, inflow)

	% check to see if inflow is proportion of total population alive or fixed number
	if inflow < 1
		numPeople = round(inflow * sum(state_matrix(:,StateMatCols.alive)));
	else
		numPeople = inflow;
	end

	% generate age attribute
	age = ones(numPeople, 1) * age_def;

	% generate race attribute
	race = zeros(numPeople, 1);
    race_size = cumsum(round(race_prop * numPeople));
    race_size = [0, race_size];

	% assign race def based on race_size
	for i = 1:length(race_def)
		race(race_size(i)+1:race_size(i+1)) = race_def(i);
	end

	% because proportions may not be the same, find the smaller of the 2 and use that as the number 
	% of births
	numPeople = min(length(age), length(race));
	age = age(1:numPeople);
	race = race(1:numPeople);

	% treatment, aware, prep, and status will all be at the null (0)
	% alive will be 1
    [hiv_status, prep, hiv_aware, hiv_trt,...
     sy_status, sy_aware, sy_trt, peh,...
     meth, doxypep, sy_infct_num, sy_infct_mth, sy_12mo] = deal(zeros(numPeople,1));
    alive = ones(numPeople,1);
    new = ones(numPeople,1);

	birthMatrix = [age, race, hiv_status, prep, hiv_aware, hiv_trt, alive,...
                   sy_status, sy_aware, sy_trt, peh, meth,...
                   doxypep, sy_infct_num, sy_infct_mth, new, sy_12mo];

	% updated_state_matrix = [state_matrix ; birthMatrix];
	birthTally = numPeople;

	% figure
	% histogram(age,age_buckets)

end