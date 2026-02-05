
% function [Total_E] = simulation_fun(X)
% function [obj] = simulation_fun(X)
% function [running_inter] = simulation_fun(X)
%function [running_inter,Total_E]= simulation_fun(X)

function [running_inter, Total_E, s_out, v_out, vlim_out] = simulation_fun_CC(X)
%UNTITLED2 此处显示有关此函数的摘要
%   此处显示详细说明
% Single-train simulation 
global vel_profile;%线路限速
global station_info;%车站数据
global gradient;%坡度
global terminal;

%% rolling stock parameters
global Mass; %Mass of the rolling stock
global lambda;
global inertial_mass;
global Davis;
%%V_traction and V_brake are all derived from the railway company
global V1_traction;%m/s,this is calculated by (3144/289)*3.6
global V2_traction;%m/s,this is estimated by Fig.5
global V3_traction;%m/s,traction power decreases in the speed of 1/V until the vehicle reaches base speed
global V1_brake;%m/s,braking effort is maintained until the vehicle reaches V1
global V2_brake;%m/s,max braking power is maintained untile the vehicle reaches V2
global V3_brake;%m/s,braking power decreases in the speed of 1/V until the vehicle reaches base speed
global Max_tractive_power; %max tractive power is 3144 (kw), without multiplying the engine efficiency(can be proved by Fig 5) 
global Max_brake_power; %max braking power (w) 
global max_speed;
global co_fric;
global gravity;
global max_traction;%KN
global max_brake; %KN
%MAXIMUM ACCELERATION
global max_accel_trac;%m/s2
global max_accel_brake;%m/s2
global v_init;   % initial speed (m/s) for mid-journey simulation

% addpath(genpath(pwd))
% load Tbilisi_line1_down_section1
% load Oak-birmingham
% load Beijing_Yizhuangline_up2;
% gradient=gradient;
% X=[80	138.8922048	240.4887302	342.4036446	328.7531742	110.7090674	227.6104584	337.4280775	269.2354124	308.8009971	318.0815174	338.2471375	173.3398016	295.7265496	379.8516287	51.50368689	84.16437423	86.36180303	285.1025912	260.1227054	104.2016456	186.6855434	173.5721158	187.5097787	88.50809522	169.6540441	237.3148005	77.74832158	86.97778641	321.0913665]


cruise_spdlmt=X(1:length(X)/2);
coast_spdlmt=X(1+length(X)/2:length(X));
% cruise_spdlmt=[40	76.33560251	55	75.81091082	];
% coast_spdlmt=[34.47982824	67.63422581	24.42063655	58.23632717];
% cruise_spdlmt=[20 20 20 20 ];
% coast_spdlmt=[20 20 20 20];
%% LOAD INPUT FILES:
%% select vehicle Tbilisi new1
% DKZ32_AW2_20230222
% Vehicle_Tbilisi_Metro_new1;
% HS2_plan;
% vehicle_Voyager;
% CRH380A
% Vehicle_high_speed_EN50641
% SUB_intercity_EN50641

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% gradient=gradient_info;%because 'gradient' is with the same name of a inner function of Matlab, in this part 'gradient'in .mat is changed to 'gradient_info'

%% input driving controls
% dwellset=zeros(1,size(station_info,1)-2);          %no dwell time for first and last station
maxspeedset=zeros(1,size(station_info,1)-1);       %Maximum speed
coasting_low=zeros(1,size(station_info,1)-1);      %the lower coasting speed
accrate_fixset=zeros(1,size(station_info,1)-1);    %Maximum acceleration rate
brakerate_fixset=zeros(1,size(station_info,1)-1);  %Maximum braking rate
kdset=zeros(1,size(station_info,1)-1);             %kd, when train_control=2/3
train_controlset=zeros(1,size(station_info,1)-1);  %kd, when train_control=2/3
% cst_high_low_diff=ones(1,length(vel_profile(:,1))-1); %km/h,the difference between coast_high and coast_low
% Coasting_velset=zeros(1,size(station_info,1)-1);


maxspeedset(:)=max_speed;%assume the maximum speed is the maximum speed of the train
% cst_high_low_diff(:)=10/3.6;
accrate_fixset(:)=max_accel_trac;
% brakerate_fixset(:)=2.0;
% brakerate_fixset(:)=0.57;
brakerate_fixset(:)=max_accel_brake;
kdset(:)=0.5;
train_controlset(:)=1;
% Coasting_velset(:)=39/3.6;
brake_reg_efficiency=0.6;%The braking regenration efficiency is 60%
% Coasting=ones(1,size(station_info,1)-1);%set a coasting flag for all inter-stations,'1'means coasting,'0' means no coasting



%% Find the coasting speed and maximum speed that can meet the running time requirement

% inter_running_time=200;%for the test data,set inter-station the running time at 200s


%% run MAIN_SIMULATION
% MAIN_SIMULATION;

% optimise the traction power calculation 2015.03.25
% large down hill is not suitable for this coasting speed motion simulator
% a coasting point motion simulator is more accurate

%2015.03.26 it is stuatable for a steep down hill, but not a perfect solution


%COMPUTE TRACTION CURVES:
% tract

%students to modify code below
%Coasting = 1;
%Coasting_vel=40/3.6;       %unit m/s
%

%DEFINE TRACK DOMAIN S is the distance variable
S_min=0;
S_max=max(vel_profile(:,1))*1000;


del_S=1;
s=S_min:del_S:S_max;
Size=length(s);

%DEFINE ARRAYS
vel_limit=zeros(1, Size);
vel_error=zeros(1, Size);
grad_prof=zeros(1, Size);
TractionF=zeros(1, Size);
TractionB=zeros(1, Size);
EnergyF=zeros(1, Size);
EnergyB=zeros(1, Size);
Notch=zeros(1, Size);
acceleration=zeros(1, Size);
acceler=zeros(1, Size);
accF=zeros(1, Size);
accB=zeros(1, Size);
T=zeros(1, Size);
vel=zeros(1, Size);
del_T=zeros(1, Size);
running_inter=zeros(1,length(station_info(:,1))-1);%running time of every inter-station
cst_flag=zeros(size(coast_spdlmt));%2022.10.22.set a coasting flag for each speed limit section and initial it to 0
%% variables for multiple cruising and coasting speeds in an intersation
% coast_spdlmt=vel_profile;%set a coasting speed for every speed limit sections,initialise the coasting speed as the speed limit
% coast_spdlmt(:,2)=[40;60;55;70;55];
% cruise_spdlmt=vel_profile;%set a cruising speed for every speed limit sections,initialise the cruising speed as the speed limit
% cruise_spdlmt(:,2)=cruise_spdlmt(:,2);

%% 2022.09.07 make sure the cruising speed is higher than the coasting speed
if any(cruise_spdlmt<coast_spdlmt)
    Total_E=100000;
    running_inter=10000000;
    return
end

% for i=1:length(vel_profile)-1
% if cst_high_low_diff(i)+cst_high_lmt_diff(i)>vel_profile(i,2)-20
%     disp('the input data cannot meet the requirement! ');
%     Total_E=100000;
%     running_inter=10000000;
%     return
% end
% end

%DETERMINE VEL LIMIT FROM INPUT FILE
pos=2;
for i=1:Size-1
        %% %%%%% NEW %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    for STSi=1:1:(size(station_info,1)-1)
        if i*del_S/1000>=station_info(STSi,1)&& i*del_S/1000<station_info(STSi+1,1)  % i is distance, in m, but with 10m interval
            break;
        end
    end
    maxspeed=maxspeedset(STSi)/3.6;
    

    
    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
%     vel_limit(1,i)=vel_profile(pos-1,2)/3.6;  %changed to m/s
%     20220906delete, change to the follow equation,change the final speed
%     limit according to the cruising speed
        vel_limit(1,i)=min(vel_profile(pos-1,2)/3.6,cruise_spdlmt(pos-1)/3.6);  %changed to m/s
     %% %%%%% NEW %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if maxspeed<vel_limit(1,i)
        vel_limit(1,i)=maxspeed;
    end
    
    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    
    if vel_limit(1,i)>=max_speed/3.6
        vel_limit(1,i)=max_speed/3.6;
    end
    
    if i*del_S>=fix(vel_profile(pos,1)*1000)
        pos=pos+1;
    end
end
% %2021.12.31 new
% %DETERMINE STATION STOPS FROM INPUT FILE
% if size(station_info,1)>2  %if there are other stations other than the fist and last station
%     for STSi=2:(size(station_info,1)-1)
%         i=fix(1000/del_S*station_info(STSi,1));
%         dwell=dwellset(STSi-1);  %note this is for dwell time only
%         vel_limit(1,i)=1/dwell*del_S;
%         vel_limit(1,i+1)=1/dwell*del_S;
%     end 
% end
%2021.12.31 delete, change to the above lines
% % the station length is 2i(1 meters)
% pos=2;  % no dwell time for first station
% if size(station_info,1)>2  %if there are other stations other than the fist and last station
% % for i=1:fix(1000/del_S*max(station_info(:,1)))  %2021.12.31 delete
% for i=1:fix(1000/del_S*max(station_info(:,1)))-1   %2021.12.31 new, there is no dwell time at the last station
%      %% %%%%% NEW %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%     for STSi=2:1:(size(station_info,1)-1)
% %         if i*del_S/1000>=station_info(STSi,1)&&
% %         i*del_S/1000<station_info(STSi+1,1)  % i is distance, in m, but
% %         with 10m interval,2021.12.31 delete
%         if i>=fix(1000/del_S*station_info(STSi,1))&& i<fix(1000/del_S*station_info(STSi+1,1))%2021.12.31 new 
%             break;
%         end
%     end
%     dwell=dwellset(STSi-1);  %note this is for dwell time only
%     
%     %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%     if i*del_S>=fix(station_info(pos,1)*1000)
% %         vel_limit(1,i)=3/dwell*del_S;               this is wrong
% %         vel_limit(1,i+1)=3/dwell*del_S;
% 
%         vel_limit(1,i)=1/dwell*del_S;
%         vel_limit(1,i+1)=1/dwell*del_S;
%         pos=pos+1;
%     end
% end
% end

%DETERMINE Terminal STATION STOPS FROM INPUT FILE
pos=1;
for i=1:fix(1000/del_S*max(terminal(:,1)))
    if i*del_S>=fix(terminal(pos,1)*1000)
        vel_limit(1,i)=3/(Terminal_time)*del_S;
        vel_limit(1,i+1)=3/(Terminal_time)*del_S;
        pos=pos+1;
    end
end

%DETERMINE GRADIENT PROFILE FROM INPUT FILE
pos=2;
for i=1:fix(1000/del_S*max(gradient(:,1)))
    grad_prof(1,i)=-gradient(pos-1,2)/1000*9.8/(1+lambda);
    if i*del_S>=fix(gradient(pos,1)*1000)
        pos=pos+1;
    end
end

%GRADIENT SMOOTHING - not necessary
for i=5:fix(1000/del_S*max(gradient(:,1)))-4
    grad_prof(1,i)=mean(grad_prof(1,i-3:i+3));
end

%FORWARD VELOCITY CALCULATION
%velF=zeros(1,Size)+0.01;
velF=zeros(1,Size)+0.01;
if ~isempty(v_init)
    velF(1) = max(v_init, 0.01);
end

%%
Traction_power_forward=zeros(1,Size);
%%

for i=1:(Size-1)
    Resistance=(Davis(1)+Davis(2)*velF(1,i)+Davis(3)*(velF(1,i))^2)/inertial_mass;
    %train control (DEFINED in vehicle.m)
    %1 = fast as possible
    %2 = proportional
    %3 = proportional and notched
     %% %%%%% NEW %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    for STSi=1:1:(size(station_info,1)-1)
        if i*del_S/1000>=station_info(STSi,1)&& i*del_S/1000<station_info(STSi+1,1);  % i is distance, in m, but with 10m interval
            break;
        end
    end
    train_control=train_controlset(STSi);
    kd=kdset(STSi);
    accrate_fix=accrate_fixset(STSi); %final speed accerlate
    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    if train_control==1
        vel_error(1,i)=1;
    end
    if train_control==2
        prop
    end
    if train_control==3
        prop_notched
    end
    
    
    
%%%%%%%%%%%%2021.12.15 new,calculate traction according to different stages%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
     Traction = traction_rate(velF(1,i),max_accel_trac(1),Max_tractive_power,inertial_mass,vel_error(1,i),V1_traction,V2_traction);
%%%%%%%%%%%%2021.12.15 new,from the following 'if-else'%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        accF(1,i+1)=Traction - Resistance + grad_prof(1,i);  
        % NEW %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        if accF(1,i+1)>accrate_fix                                               %NEW
            accF(1,i+1)=accrate_fix+(accF(1,i+1)-accrate_fix)*0.1;                   %NEW
            Traction=accF(1,i+1)+Resistance - grad_prof(1,i);
        end                                                                   %NEW 
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    if velF(1,i)<vel_limit(1,i+1)        
% %%%%%%%%%%%2021.12.15 new,this part is same with the else part,move them out of 'if-else'%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%         Traction=Max_tractive_power*vel_error(1,i)/velF(1,i)/(inertial_mass*1000); %Traction is accelerate m/s^2, F/kg
%         if Traction>max_accel_trac(1) %%%make sure the train doesn't exceed the maximum acceleration
%             Traction=max_accel_trac(1);
%         end
%         accF(1,i+1)=Traction - Resistance + grad_prof(1,i);  
%         
%         % NEW %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%         if accF(1,i+1)>accrate_fix                                               %NEW
%             accF(1,i+1)=accrate_fix+(accF(1,i+1)-accrate_fix)*0.1;                   %NEW
%             Traction=accF(1,i+1)+Resistance - grad_prof(1,i);
%         end                                                                   %NEW 
%         % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
        velF(1,i+1)=(velF(1,i).^2+2*accF(1,i+1)*(del_S)).^0.5;
        if velF(1,i+1)>vel_limit(1,i+1)
            velF(1,i+1)=vel_limit(1,i+1);
%             %2022.05.11，if we let velF(1,i+1)=vel_limit(1,i+1), the
%             %acceleration of this section must be recalculated
%             accF(1,i+1)=(vel_limit(1,i+1)^2-velF(1,i)^2)/2/del_S;                   %NEW
%             Traction=accF(1,i+1)+Resistance - grad_prof(1,i);
        end
        Traction_power_forward(1,i)=Traction*inertial_mass*1000*velF(1,i);
        
    else 
% %%%%%%%%%%%2021.12.15 new,this part is same with the else part,move them out of 'if-else'%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%         Traction=Max_tractive_power*vel_error(1,i)/(velF(1,i))/(inertial_mass*1000);
%         if Traction>max_accel_trac(1)             % the max friction provided by rail
%             Traction=max_accel_trac(1);
%         end
%         accF(1,i+1)=Traction - Resistance + grad_prof(1,i);
% 
%         % NEW %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%         if accF(1,i+1)>accrate_fix                                                %NEW
%             accF(1,i+1)=accrate_fix+(accF(1,i+1)-accrate_fix)*0.1;                %NEW
%         end                                                                       %NEW
%         % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
        %This if condition is to allow for deceleration at full power
        %while assending a gradient
        if (velF(1,i)==vel_limit(1,i+1))&&(accF(1,i+1)<0)  %added in 2021.12.17,to deal with speed restriction decrease 
%         if accF(1,i+1)<0    %delete in 2021.12.17 
            velF(1,i+1) = (velF(1,i)^2+2*(accF(1,i+1))*(del_S))^0.5;
            Traction_power_forward(1,i)=Traction*inertial_mass*1000*velF(1,i);
        else    %%%%%%cruising
            accF(1,i+1)=0;
            velF(1,i+1) = vel_limit(1,i+1);
            Traction=Resistance-grad_prof(1,i);
            Traction_power_forward(1,i)=Traction*inertial_mass*1000*velF(1,i);
        end
        
    end
end

%%
Traction_power_backward=zeros(1,Size);
%%

%BACKWARD VELOCITY CALCULATION
velB=zeros(1,Size)+0.01;
for i=(Size-1):-1:1
    if velB(1,i+1)<vel_limit(1,i)
        
        %% %%%%% NEW %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        for STSi=1:1:(size(station_info,1)-1)
            if i*del_S/1000>=station_info(STSi,1)&& i*del_S/1000<station_info(STSi+1,1)
                break;
            end
        end
%         Coasting_vel=Coasting_velset(STSi)/3.6;%20220906 delete       
        %% %%%20220906 multi-coasting speeds for an interstation
        for CSTi=1:1:(size(vel_profile,1)-1)
            if i*del_S/1000>=vel_profile(CSTi,1)&& i*del_S/1000<vel_profile(CSTi+1,1)
                break;
            end
        end
        Coasting_vel=coast_spdlmt(CSTi)/3.6;        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        brakerate_fix=brakerate_fixset(STSi);
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
        
        Resistance=(Davis(1)+Davis(2)*velB(1,i+1)+Davis(3)*(velB(1,i+1))^2)/inertial_mass;
        brake_rate=brake(velB(1,i+1), max_accel_brake, Max_brake_power, inertial_mass,V1_brake,V2_brake);%, Coasting, Coasting_vel);
        
        %% new2015.03.26 only one coasting control in a inter-station 
%         %This part can be replaced by the folowing code on 2022.10.22 for multi crusing and coasting
%         %but the code on 2022.10.22 cannot handle the long steep downhill,
%         %the speed will be reduced to about zero.
%         if velB(1,i+1)<1
%             station_coast=0;
%         end
%         
%         if station_coast==0
% %             if Coasting==1      %changed to the following line,2021.12.21 coasting flag was set for every inter-station
%               if Coasting(STSi)==1%2021.12.21 coasting flag was set for every inter-station
%                 if velB(1,i+1)>Coasting_vel
%                     station_coast=1;
%                 end
%             end
%         end
%         %20220708,add 'velB(1,i+1)>Coasting_vel',for several speed limit sections in an interstation, make sure the other interstation coast only when the speed is above the coasting speed.
%         %20221022,delete'velB(1,i+1)>Coasting_vel',the coasting_vel will
%         %change in different speed limit section, this will control if the
%         %train will coast
%         if station_coast==1 && velB(1,i+1)>Coasting_vel 
%             brake_rate=0;
%         end
        %% new2022.10.22 multi coasting speed
        %the cst_flag is 0 at first, when the speed exceed the coasting speed for the first time,
        %this flag is set to 1.Then the train will keep coasting regardless
        %of whether the speed is smaller than the coasting speed. This is
        %to designed to deal with the speed fluctuation under the coasting speed in steep downhill 
        %but this will cause the speed coasting to 0 when the steep
        %downhill is too long. this problem haven't been solved here
        if cst_flag(CSTi)==0 && velB(1,i+1)>Coasting_vel
            cst_flag(CSTi)=1;
            brake_rate=0;
        end
        if cst_flag(CSTi)==1
            %             if velB(1,i+1)>=Coasting_vel %to avoid speed reduce to 0, let the train cruising when the speed coasting to a value less than coasting speed
            if velB(1,i+1)>=20/3.6%to avoid speed reduce to 0, let the train cruising when the speed coasting to 20km/h

                brake_rate=0;
            else
                brake_rate=grad_prof(1,i+1)-Resistance;%to avoid speed reduce to 0, let the train cruising when the speed coasting to a value less than coasting speed
            end
        end

        
        %% new2015.03.26 only one coasting control in a inter-station

        accB(1,i)=Resistance + brake_rate- grad_prof(1,i+1);
%         %%2021.12.17new, avoid accB<0 in downhill coasting%%%%%%%%%%%%%%%
%         if accB(1,i)<0
%              brake_rate=brake(velB(1,i+1), max_accel_brake, Max_brake_power, inertial_mass,V1_brake,V2_brake);
%              accB(1,i)=Resistance + brake_rate- grad_prof(1,i+1);
%         end
%         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%         %%2022.01.03 new, avoid accB<0 in downhill coasting,change to cruising%%%%%%%%%%%%%%%
%         if accB(1,i)<0
%             accB(1,i)=0;
%             brake_rate=accB(1,i)-Resistance +grad_prof(1,i+1);
%         end
%         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % NEW %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        if accB(1,i)>brakerate_fix                                    %NEW
            accB(1,i)=brakerate_fix+(accB(1,i)-brakerate_fix)*0.1;          %NEW
            brake_rate=accB(1,i)-Resistance +grad_prof(1,i+1);
        end                                                       %NEW
        % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
        
        Traction_power_backward(1,i+1)=brake_rate*inertial_mass*1000*velB(1,i+1);
        velB(1,i)=(velB(1,i+1)^2+2*accB(1,i)*(del_S))^0.5;

        
        % velB reach vel_limit, velB cannot become vel,because of velF can 
        if velB(1,i)>=vel_limit(1,i)
            velB(1,i)=vel_limit(1,i);
            %Traction_power_backward(1,i+1)=(Resistance-grad_prof(1,i+1)) *inertial_mass*1000*velB(1,i+1);

        end
        
    else
        velB(1,i) = vel_limit(1,i);
        %Traction_power_backward(1,i+1)=(Resistance-grad_prof(1,i+1)) *inertial_mass*1000*velB(1,i+1);
    end
end

TractionF_new=zeros(1,Size);
TractionB_new=zeros(1,Size);
%ACTUAL VELOCITY PROFILE %%  select the lower speed
for i=1:Size
    if velF(1,i)<=velB(1,i)
        acceler(1,i)=accF(1,i);
        vel(1,i)=velF(1,i);
        TractionF_new(1,i)=Traction_power_forward(1,i);
        
        if TractionF_new(1,i)<0                          %NEW sometimes it's braking when cruising 
            TractionB_new(1,i)=-TractionF_new(1,i);       %NEW
            TractionF_new(1,i)=0;                        %NEW
        end
 
    else
        acceler(1,i)=-accB(1,i);
        vel(1,i)=velB(1,i);
        TractionB_new(1,i)=Traction_power_backward(1,i);
        
        %% 2022.01.03 new,when there is steep slope during coasting, pulling is needed to change to cruising
        if TractionB_new(1,i)<0
            TractionF_new(1,i)=-TractionB_new(1,i);
            TractionB_new(1,i)=0;       
        end
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 
    end
end

%TIME CALCULATION
for i=1:Size-1
    del_T(1,i+1)=2*del_S/(vel(1,i)+vel(1,i+1));
    if vel(1,i)==0
        T(1,i+1)=T(1,i)+1;
    else
        T(1,i+1)=T(1,i)+del_T(1,i+1);
    end
end

%% 2022.02.18 calculate the number of stations
% to get rid of the '0'station position value which aims to
% fill in the blank in the end of the station info
if station_info(1,1)==0
    station_num=length(nonzeros(station_info(:,1)))+1;
else
    station_num=length(nonzeros(station_info(:,1)));
end

%2021.12.28 inter-station TIME CALCULATION
%undated 2022.02.18 
%get ride of the journey time does not match with the totoal running time plusing the total dwell time 
for STSi=2:1:station_num %(STSi-1)is the inter-station
    if STSi>2 && STSi<station_num
        %this is for inter-stations,not the fist inter-station and not the
        %last inter-station
       %inter-station running time=T(Train reaches the STSi station)-T(Train leaves the STSi-1 station)
       running_inter(STSi-1)=T(1,fix(station_info(STSi,1)*1000/del_S))-T(1,fix(station_info(STSi-1,1)*1000/del_S)+1);
   else
       if STSi==2 && station_num~=2 
           %this is for the first inter-stationand the jouney has more than one inter-station
           running_inter(STSi-1)=T(1,fix(station_info(STSi,1)*1000/del_S)); 
       else
           if STSi==station_num && station_num~=2 
           %for the last inter-station and the jouney has more than
           %one inter-station
            running_inter(STSi-1)=T(1,fix(station_info(STSi,1)*1000/del_S)+1)-T(1,fix(station_info(STSi-1,1)*1000/del_S)+1); 
           else
               %this is for the first inter-stationand the jouney has only one inter-station
               running_inter(STSi-1)=T(1,fix(station_info(STSi,1)*1000/del_S)+1); 
           end
       end
    end
end

%TRACTION (F-forward B-backward) CALCULATION
for i=2:Size-2
    Resistance=(Davis(1)+Davis(2)*vel(1,i)+Davis(3)*(vel(1,i))^2)/inertial_mass;
    Notch(1,i)=((acceler(1,i-1)+acceler(1,i-1))/2+ Resistance - grad_prof(1,i))*vel(1,i)*inertial_mass*1000;
    if Notch(1,i)>0
        TractionB(1,i)=0;
    else
        TractionB(1,i)=-Notch(1,i);
    end
    Notch(1,i)=((acceler(1,i+1)+acceler(1,i+1))/2 + Resistance - grad_prof(1,i))*vel(1,i)*inertial_mass*1000;
    if Notch(1,i)>0
        TractionF(1,i)=Notch(1,i);
    else
        TractionF(1,i)=0;
    end
    del_T(1,i)=2*del_S/(vel(1,i)+vel(1,i+1));
end

EnergyF_new=zeros(1,Size);
EnergyB_new=zeros(1,Size);





%Energy (F-forward B-backward) CALCULATION
for i=2:Size-2
    EnergyF(1,i)=TractionF(1,i)/vel(1,i)*del_S;
    EnergyF_new(1,i)=TractionF_new(1,i)/vel(1,i)*del_S;
    if TractionB(1,i)> Max_brake_power
        EnergyB(1,i)=Max_brake_power/vel(1,i)*del_S;    
    else
        EnergyB(1,i)=TractionB(1,i)/vel(1,i)*del_S;
    end
    EnergyB_new(1,i)=TractionB_new(1,i)/vel(1,i)*del_S;
end



% runs plot files
%plotter_all
altitude_calculate;  %altitude calculation
kWh_Mech_F=sum(EnergyF)/3.6/1000000;
kWh_Mech_B=sum(EnergyB)/3.6/1000000;
journey_time=max(T);


kWh_Mech_F_new=sum(EnergyF_new)/3.6/1000000;
kWh_Mech_B_new=sum(EnergyB_new)/3.6/1000000;


energy_consumed=(cumsum(EnergyF)-brake_reg_efficiency*cumsum(EnergyB))/3.6/1000000;%2021.12.21 add regeneration efficiency
kinetic_energy=1/2*inertial_mass.*vel.*vel*1000/3.6/1000000;
potential_energy=altitude*9.81*(Mass)/3.6/1000;
resistance_energy= cumsum((Davis(1)+Davis(2).*vel+Davis(3).*(vel.^2)).*del_S)*1000/3.6/1000000;
%% output some results

Total_E=sum(EnergyF_new)/1000/3600; %energy consumption(kwh)
obj=(29.43-Total_E)/(29.43-5.07)+(477.79-running_inter)/(477.79-153.13);

s_out = s;              % Data Jarak
v_out = vel;            % Data Kecepatan
vlim_out = vel_limit;   % Data Limit

% figure()
% plot(s,vel)
% figure()
% plot(s/1000,vel_limit*3.6)
% figure()
% plot(s/1000,velB*3.6)
% hold on
% plot(s/1000,velF*3.6)
% hold on
% plot(s/1000,vel_limit*3.6,'--')
% hold on
% plot(s/1000,vel_limit*3.6,'--')
% hold on
% plot(s/1000, cumsum(EnergyF_new)/3.6/1000000, 'r--','LineWidth',2)
% xlabel('distance (km)')
% ylabel('speed (km/h)')
% legend('SpeedB', 'SpeedF','speed limit')
% figure();
% plot(s/1000, TractionF_new/1000000, 'r')
% hold on
% plot(s/1000, -TractionB_new/1000000, 'r')
% title('Traction/Braking Power profile')
% xlabel('distance (km)')
% ylabel('power (MW)')

%% This is for the surrogateopt that don't have constrain function
% if running_inter<199 || running_inter>201
%     return
% end
% A=[Total_E running_inter X];
% if Total_E~=1000
%     writematrix(A,'energy_time_GA.xls','WriteMode','append');
% end
% if ~isreal(Total_E)||~isreal(running_inter)
%     disp('error');
% end
end
function [FA] = traction_rate(vel, max_accel, Power, Mass,vel_error,V1_traction,V2_traction)%here Mass is the effective mass
%2021.12.15 new,calculate traction according to different stages
if vel<=V1_traction
    FA=Power/V1_traction*vel_error/(Mass*1000);
else
    if (vel>V1_traction)&&(vel<=V2_traction)
        FA=Power*vel_error/vel/(Mass*1000);
    else
        FA=Power*V2_traction*vel_error/vel^2/(Mass*1000);
    end
end
if FA>max_accel %%%make sure the train doesn't exceed the maximum acceleration
    FA=max_accel;
end
end
function [b] = brake(vel, max_accel, Power, Mass,V1_brake, V2_brake)%, Coasting, Coasting_vel),Input parameter ('Mass') of this function can be the effective mass.
if vel>1 
    %%%%%%%%%%%%%%%%%%%2021.12.16 new, brake with different stages%%%%%%%%%
    if vel<=V1_brake
        b=Power/V1_brake/(Mass*1000);
    else
        if (vel>V1_brake)&&(vel<=V2_brake)
            b=Power/vel/(Mass*1000);
        else
            b=Power*V2_brake/vel^2/(Mass*1000);
        end
    end
%     b=Power/Mass/1000/vel;
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if b>max_accel;
        b=max_accel;
    end
else
    b=max_accel;
end    
end % (end dari function utama)

