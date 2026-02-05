clc; clear; close all;

%% ==========================================================
%% 1. MOPSO CONFIGURATION
%% ==========================================================
% MOPSO Parameters
conf.pop_size = 100;       % Number of Particles (Population)
conf.max_iter = 100;       % Maximum Iterations
conf.repo_size = 100;      % Repository Capacity (Archive for Pareto Solutions)
conf.w = 0.5;             % Inertia Weight
conf.c1 = 1.5;            % Personal Learning Coefficient
conf.c2 = 1.5;            % Global Learning Coefficient
conf.grid_div = 10;       % Grid division (for leader selection)

%% ==========================================================
%% 2. LOAD DATA & INITIALIZATION
%% ==========================================================
global pop_size iterations dimension;
global vel_profile station_info gradient terminal;
global Mass lambda inertial_mass Davis;
global V1_traction V2_traction V3_traction V1_brake V2_brake V3_brake;
global Max_tractive_power Max_brake_power max_speed co_fric gravity;
global max_traction max_brake max_accel_trac max_accel_brake;
global var; % IMPORTANT: Global variable for strategy detection

% Load Route Data
if exist('xiau_liu_route.mat', 'file')
    load('xiau_liu_route.mat'); 
else 
    error('Error: "xiau_liu_route.mat" not found. Please ensure the file is in the current directory.'); 
end

% Load Rolling Stock Data
if exist('rollingstock_Xiau_liu2.m', 'file')
    rollingstock_Xiau_liu2; 
    lambda = rotary; gravity = 9.8;         
    if max_traction < 1000, max_traction = max_traction * 1000; end
    if max_brake < 1000, max_brake = max_brake * 1000; end
    real_mass_kg = Mass * 1000;
    max_accel_trac = max_traction / real_mass_kg; 
    max_accel_brake = max_brake / real_mass_kg;
    if ~exist('V1_traction', 'var')
        V1_traction = Max_tractive_power / max_traction; 
        V2_traction = max_speed / 3.6; 
        V1_brake = Max_brake_power / max_brake; V2_brake = V2_traction;
    end
end

% --- STRATEGY IDENTIFICATION (Pre-Calculation) ---
fprintf('Identifying Route Strategy...\n');
R_20kmh = Davis(1) + Davis(2)*(20/3.6) + Davis(3)*(20/3.6)^2; 
min_steepdownhill = -R_20kmh / Mass / gravity; 
num_segments_real = size(vel_profile, 1) - 1;
var = zeros(1, num_segments_real);

for i = 2:length(vel_profile) 
    found = false;
    for j = 2:length(gradient)
        grad_val = gradient(j-1, 2);
        grad_start = gradient(j-1, 1); grad_end = gradient(j, 1);
        vel_start = vel_profile(i-1, 1); vel_end = vel_profile(i, 1);
        is_steep = (grad_val <= min_steepdownhill); 
        
        if is_steep
            has_overlap = (vel_start < grad_end) && (vel_end > grad_start);
            if has_overlap
                if vel_start >= grad_start && vel_end <= grad_end
                    var(i-1) = 1; found = true; break;
                elseif (vel_start <= grad_start && vel_end >= grad_start) || (vel_start <= grad_end && vel_end >= grad_end)
                    var(i-1) = 3; found = true; break;
                end
            end
        end
    end
    if ~found, var(i-1) = 2; end
end
fprintf('  > Detected Strategy Modes: %s\n', num2str(var));

% --- DEFINE BOUNDARIES (Lower Bound / Upper Bound) ---
LB = []; UB = [];
for i = 1:length(var)
    current_mode = var(i);
    limit_speed_kmh = vel_profile(i, 2);
    
    if current_mode == 1
        % Mode 1: [Coast_High]
        LB = [LB, 20]; UB = [UB, limit_speed_kmh];
    elseif current_mode == 2
        % Mode 2: [Cruising, Coasting]
        LB = [LB, 20, 20]; UB = [UB, limit_speed_kmh, limit_speed_kmh];
    elseif current_mode == 3
        % Mode 3: [High, Low1, Low2]
        LB = [LB, 20, 20, 20]; UB = [UB, limit_speed_kmh, limit_speed_kmh, limit_speed_kmh];
    end
end
nVar = length(LB);
fprintf('  > Optimization Dimensions: %d variables\n', nVar);

%% ==========================================================
%% 3. INITIAL POPULATION
%% ==========================================================
fprintf('Initializing Population...\n');

% Particle Structure
pop.pos = [];
pop.vel = [];
pop.cost = []; % [Energy, Time]
pop.pbest.pos = [];
pop.pbest.cost = [];

% Initialize Random Particles
for i = 1:conf.pop_size
    pop(i).pos = LB + (UB - LB) .* rand(1, nVar);
    pop(i).vel = zeros(1, nVar);
    
    % Repair & Evaluate
    pop(i).pos = repair_particle_structure(pop(i).pos, var);
    [pop(i).cost] = evaluate_cost(pop(i).pos);
    
    % Initial PBest
    pop(i).pbest.pos = pop(i).pos;
    pop(i).pbest.cost = pop(i).cost;
end

% Initialize Repository (Archive of Non-Dominated Solutions)
rep = update_repository([], pop, conf.repo_size);

%% ==========================================================
%% 4. MAIN MOPSO LOOP
%% ==========================================================
fprintf('Starting MOPSO Loop...\n');

% Prepare Figure for Real-time Plotting
figure('Name','Pareto Front Progress', 'Color', 'w');
hPlot = plot(0,0, 'ro', 'MarkerFaceColor','r'); 
xlabel('Travel Time (s)'); ylabel('Energy Consumption (kWh)'); 
title('Pareto Front Optimization (Real-time)');
grid on; hold on;

for it = 1:conf.max_iter
    
    for i = 1:conf.pop_size
        % 1. Select Leader from Repository
        leader = select_leader(rep);
        
        % 2. Update Velocity & Position
        pop(i).vel = conf.w * pop(i).vel ...
            + conf.c1 * rand * (pop(i).pbest.pos - pop(i).pos) ...
            + conf.c2 * rand * (leader.pos - pop(i).pos);
        
        pop(i).pos = pop(i).pos + pop(i).vel;
        
        % 3. Boundary Check (Clamping)
        pop(i).pos = max(pop(i).pos, LB);
        pop(i).pos = min(pop(i).pos, UB);
        
        % 4. Logic Repair (Cruising Speed > Coasting Speed)
        pop(i).pos = repair_particle_structure(pop(i).pos, var);
        
        % 5. Evaluate Cost
        pop(i).cost = evaluate_cost(pop(i).pos);
        
        % 6. Update PBest (Dominance Check)
        if dominates(pop(i).cost, pop(i).pbest.cost)
            % New solution dominates old PBest
            pop(i).pbest.pos = pop(i).pos;
            pop(i).pbest.cost = pop(i).cost;
        elseif ~dominates(pop(i).pbest.cost, pop(i).cost)
            % If mutually non-dominated, random selection (50% chance)
            if rand < 0.5
                pop(i).pbest.pos = pop(i).pos;
                pop(i).pbest.cost = pop(i).cost;
            end
        end
    end
    
    % 7. Update Repository with New Population
    rep = update_repository(rep, pop, conf.repo_size);
    
    % Display Progress in Command Window
    fprintf('Iter %d/%d | Repository Size: %d Solutions found\n', it, conf.max_iter, length(rep));
    
    % Real-time Plot Update
    costs = reshape([rep.cost], 2, [])';
    set(hPlot, 'XData', costs(:,2), 'YData', costs(:,1));
    drawnow; % Force MATLAB to update the plot immediately
end

%% ==========================================================
%% 5. FINAL RESULTS & PLOTTING
%% ==========================================================
fprintf('Optimization Completed.\n');

% Extract Pareto Front Data
pareto_costs = reshape([rep.cost], 2, [])';
[sorted_time, idx] = sort(pareto_costs(:,2));
sorted_energy = pareto_costs(idx, 1);

% Final Plot
figure('Name', 'Final Pareto Front', 'Color', 'w');
plot(sorted_time, sorted_energy, '-o', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'b', 'Color', [0 0.4470 0.7410]);
grid on;
xlabel('Travel Time (s)');
ylabel('Energy Consumption (kWh)');
title('MOPSO Result: Energy vs Time Trade-off');
subtitle('Each point represents a valid optimized velocity profile');

% Save Results to Workspace
pareto_data = [sorted_time, sorted_energy];
assignin('base', 'MOPSO_Pareto_Result', pareto_data);
assignin('base', 'MOPSO_Repository', rep);

fprintf('Results saved to variable "MOPSO_Pareto_Result".\n');


%% ==========================================================
%% LOCAL FUNCTIONS (HELPER LOGIC)
%% ==========================================================

function cost = evaluate_cost(pos)
    % Wrapper for simulation_fun
    % Output Cost = [Energy; Time] (Minimize both)
    try
        [running_inter, E_val, ~, ~, ~] = simulation_fun(pos);
        total_time = sum(running_inter);
        cost = [E_val; total_time];
    catch
        % If simulation fails (physics error), assign infinite cost
        cost = [inf; inf];
    end
end

function dom = dominates(x, y)
    % Returns TRUE if solution x dominates solution y
    % (x is better or equal in all objectives, and strictly better in at least one)
    dom = all(x <= y) && any(x < y);
end

function rep = update_repository(rep, pop, max_size)
    % Merges old Repository + New Population, then filters Non-Dominated
    if isempty(rep)
        candidates = pop;
    else
        candidates = [rep, pop];
    end
    
    % 1. Filter Non-Dominated Solutions
    costs = reshape([candidates.cost], 2, [])';
    n = length(candidates);
    is_dominated = false(n, 1);
    
    for i = 1:n
        for j = 1:n
            if i == j, continue; end
            if dominates(costs(j,:)', costs(i,:)')
                is_dominated(i) = true;
                break;
            end
        end
    end
    
    rep = candidates(~is_dominated);
    
    % 2. Crowding Control (If Archive is full, remove crowded solutions)
    if length(rep) > max_size
        % Sort based on Objective 1 (Energy)
        rep_costs = reshape([rep.cost], 2, [])';
        [~, idx] = sort(rep_costs(:,1));
        rep = rep(idx);
        
        % Remove solutions with smallest crowding distance
        while length(rep) > max_size
            costs_curr = reshape([rep.cost], 2, [])';
            
            % Calculate Distance between neighbors
            % (Simple Euclidean distance in normalized space)
            n_curr = size(costs_curr, 1);
            dists = inf(n_curr, 1); % Endpoints are infinite (keep them)
            
            % Normalization
            min_c = min(costs_curr); max_c = max(costs_curr);
            range_c = max_c - min_c + 1e-10;
            norm_c = (costs_curr - min_c) ./ range_c;
            
            for k = 2:n_curr-1
                dists(k) = sum(abs(norm_c(k+1,:) - norm_c(k-1,:)));
            end
            
            [~, min_idx] = min(dists); % Find the most crowded point
            rep(min_idx) = []; % Remove it
        end
    end
end

function leader = select_leader(rep)
    % Select a leader from the Repository
    % Using simple Random Selection (effective enough for basic Pareto)
    if isempty(rep)
        error('Repository is empty! All particles failed constraints.');
    end
    idx = randi(length(rep));
    leader = rep(idx);
end

function X_repaired = repair_particle_structure(X_raw, modes)
    % Ensures physical logic: Cruising Speed >= Coasting Speed
    X_repaired = X_raw;
    cursor = 1;
    for k = 1:length(modes)
        curr_mode = modes(k);
        if curr_mode == 1
            cursor = cursor + 1;
        elseif curr_mode == 2
            idx = cursor : cursor+1;
            vals = X_raw(idx);
            vals = sort(vals, 'descend'); % Force High -> Low
            X_repaired(idx) = vals;
            cursor = cursor + 2;
        elseif curr_mode == 3
            idx = cursor : cursor+2;
            vals = X_raw(idx);
            vals = sort(vals, 'descend'); 
            X_repaired(idx) = vals;
            cursor = cursor + 3;
        end
    end
end