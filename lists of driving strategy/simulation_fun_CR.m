
% function [Total_E] = simulation_fun(X)
% function [obj] = simulation_fun(X)
% function [running_inter] = simulation_fun(X)
function [running_inter, Total_E, s_out, v_out, vlim_out] = simulation_fun_CR(X)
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


s_out = []; v_out = []; vlim_out = []; running_inter = 0; Total_E = 0;

% load downhilltest29
% gradient=gradient;
% X=[17.82933062	20	0	12.64071588	0.127289782	5	0	3.174012006]
cst_high_low_diff=X(1:length(X)/2);
cst_high_lmt_diff=X(1+length(X)/2:length(X));
% cst_high_low_diff=[0 0 0 0];
% cst_high_lmt_diff=[0 0 0 0];
%% LOAD INPUT FILES:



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


maxspeedset(:)=max_speed;
% cst_high_low_diff(:)=10/3.6;
accrate_fixset(:)=max_accel_trac;
% brakerate_fixset(:)=2.0;
% brakerate_fixset(:)=0.57;
brakerate_fixset(:)=max_accel_brake;
kdset(:)=0.5;
train_controlset(:)=1;
% Coasting_velset(:)=39/3.6;
brake_reg_efficiency=0.6;%The braking regenration efficiency is 60%
Coasting=ones(1,size(station_info,1)-1);%set a coasting flag for all inter-stations,'1'means coasting,'0' means no coasting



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

%% 2022.02.23 make sure the input 'cst_high_low_diff'and 'cst_high_lmt_diff' can meet the requirement
for i=1:length(vel_profile)-1
    if cst_high_low_diff(i)+cst_high_lmt_diff(i)>vel_profile(i,2)-20
        disp('the input data cannot meet the requirement! ');
        Total_E=100000;
        running_inter=10000000;
        return
    end
end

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
    
    vel_limit(1,i)=vel_profile(pos-1,2)/3.6;  %changed to m/s
    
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
% %2021.12.31 delete, change to the above lines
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
coast_start_flag=0; 
Traction_power_forward=zeros(1,Size);
coasting_high=vel_limit;
coasting_low=coasting_high;%make sure coasting_low is equal to coasting_high at stations
%set the value of coasting_low for every inter-station
for i=1:length(vel_profile(:,1))-1   
    speed_limit_start=fix(vel_profile(i,1)*1000)+1;
    speed_limit_end=fix(vel_profile(i+1,1)*1000);
    %calculate coasting_high according to its difference with vel_limit 
    coasting_high(speed_limit_start:speed_limit_end)=vel_limit(speed_limit_start:speed_limit_end)-cst_high_lmt_diff(i)/3.6;
    %calculate coasting_low according to its difference with coasting_high 
    coasting_low(speed_limit_start:speed_limit_end)=coasting_high(speed_limit_start:speed_limit_end)-cst_high_low_diff(i)/3.6;
end

%%
for i=1:(Size-1)
    Resistance=(Davis(1)+Davis(2)*velF(1,i)+Davis(3)*(velF(1,i))^2)/inertial_mass;
    %train control (DEFINED in vehicle.m)
    %1 = fast as possible
    %2 = proportional
    %3 = proportional and notched
     %% %%%%% NEW %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    for STSi=1:1:(size(station_info,1)-1)
        if i*del_S/1000>=station_info(STSi,1)&& i*del_S/1000<station_info(STSi+1,1)  % i is distance, in m, but with 10m interval            break;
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
 %%%%%%%%%%%%%%%%%%%%2022.01.05 new two coasting speed%%%%%%%%%%%%%%%
 if Coasting(STSi)==1
     if (velF(1,i)<vel_limit(1,i+1) && velF(1,i)<coasting_high(1,i+1) && coast_start_flag==0 )||...
            velF(1,i)<coasting_low(1,i+1) %&& coasting_low(1,i+1)~=coasting_high(1,i+1))%||...
%            velF(1,i)<vel_limit(1,i+1) && velF(1,i)<coasting_high(1,i+1) && coast_start_flag==0 && coasting_low(1,i+1)==coasting_high(1,i+1) %traction
         Traction = traction_rate(velF(1,i),max_accel_trac(1),Max_tractive_power,inertial_mass,vel_error(1,i),V1_traction,V2_traction);
         accF(1,i+1)=Traction - Resistance + grad_prof(1,i);
         coast_start_flag=0;
         if accF(1,i+1)>accrate_fix
             accF(1,i+1)=accrate_fix+(accF(1,i+1)-accrate_fix)*0.1;
             Traction=accF(1,i+1)+Resistance - grad_prof(1,i);
         end
         velF(1,i+1)=(velF(1,i).^2+2*accF(1,i+1)*(del_S)).^0.5;
         if velF(1,i+1)>=vel_limit(1,i+1)&& coasting_low(1,i+1)~=coasting_high(1,i+1)%start coasting form the next vel_limit
             velF(1,i+1)=vel_limit(1,i+1);
%              velF(1,i+1)=coasting_high(1,i+1);
             coast_start_flag=1;
         end
         if velF(1,i+1)>=coasting_low(1,i+1)&& coasting_low(1,i+1)==coasting_high(1,i+1)%the next step of acceleration will cause vel>coasting speed
             velF(1,i+1)=coasting_low(1,i+1);
             
         end
         if velF(1,i+1)>=coasting_high(1,i+1) && coasting_low(1,i+1)~=coasting_high(1,i+1)  %start coasting from coasting up bound
             coast_start_flag=1;
         end
     else
         if velF(1,i)<=coasting_low(1,i+1) && coasting_low(1,i+1)==coasting_high(1,i+1)%2022.02.25 new,this will cause cruising at speed coasting_low(1,i+1)/coasting_high(1,i+1)
                Traction = Resistance - grad_prof(1,i);
             %add 2022.05.30,to deal with the needed cruising traction is
             %higer than the maximum traction.
             if Traction<=traction_rate(velF(1,i),max_accel_trac(1),Max_tractive_power,inertial_mass,vel_error(1,i),V1_traction,V2_traction)
                 accF(1,i+1)=0;
                 %only when the speed limit is smaller than coasting speed,set vel=speed limit
                 velF(1,i+1)=min(vel_limit(1,i+1),coasting_low(1,i+1)); 
             else
                 Traction=traction_rate(velF(1,i),max_accel_trac(1),Max_tractive_power,inertial_mass,vel_error(1,i),V1_traction,V2_traction);
                 accF(1,i+1)=Traction - Resistance + grad_prof(1,i);
                 velF(1,i+1)=(velF(1,i).^2+2*accF(1,i+1)*(del_S)).^0.5;
             end       
             %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                 accF(1,i+1)=0;
% %                 velF(1,i+1)=coasting_high(1,i+1);
%                 velF(1,i+1)=coasting_high(1,i+1);
                coast_start_flag=0;
         else    %coasting_high ~=coasting_low
         %normal coasting, after traction to the speed limit or
         %coasting_high
         if velF(1,i)<vel_limit(1,i+1) && coast_start_flag==1
             
             Traction = 0;
             accF(1,i+1)= - Resistance + grad_prof(1,i);
             velF(1,i+1)=(velF(1,i).^2+2*accF(1,i+1)*(del_S)).^0.5;%add 20220504,must be assigned before use

             %encounter steep slope when coasting,use brake force to
             %keep to the speed limit
             if velF(1,i+1)>=vel_limit(1,i+1)
                 Traction =  Resistance - grad_prof(1,i);
                 accF(1,i+1)=0;
             end
             velF(1,i+1)=(velF(1,i).^2+2*accF(1,i+1)*(del_S)).^0.5;
             %%%coasting to the lower coasting speed, then stop coasting
             if velF(1,i+1)<=coasting_low(i+1)
                 coast_start_flag=0;
             end
         else
             if vel_limit(1,i+1)<1 %arrive the station,cruising untile depart
                 Traction= Resistance - grad_prof(1,i);
                 accF(1,i+1)=0;
                 velF(1,i+1)=vel_limit(1,i+1);
                 coast_start_flag=0; %set coasting flag=0 after the station
                 %                   end
             else
                 % This including two situations caused by speed limit decrease
                 %one is:after decrease,v(i)>v_limit(i+1)
                 %Another situation : when train coasting to coasting_low,speed
                 %limit decrease at this position. the speed is lower
                 %than speed limit of the next section and higher than
                 % coasting_high of the next section.then we let the
                 %train continue coasting to coasting_low of the next
                 %speed limit section
                 Traction = 0;
                 accF(1,i+1)= - Resistance + grad_prof(1,i);
                 %encounter steep slope when coasting,use brake force to
                 %keep to the speed limit
                 if accF(1,i+1)>0
                     Traction =  Resistance - grad_prof(1,i);%20220512 revised, the former one the wrong as ' Traction = -Resistance + grad_prof(1,i)'
                     accF(1,i+1)=0;
                 end
                 velF(1,i+1)=(velF(1,i).^2+2*accF(1,i+1)*(del_S)).^0.5;
                 if velF(1,i+1)>vel_limit(1,i+1)
                     velF(1,i+1)=vel_limit(1,i+1);
                 end
                 if  coast_start_flag==0 
                     coast_start_flag=1; %when the steep slope disappear, continue coasting
                 end
                 
             end
         end
        end
     end

 else%coasting mode hasn't been set
         if velF(1,i)<vel_limit(1,i+1) %traction
         Traction = traction_rate(velF(1,i),max_accel_trac(1),Max_tractive_power,inertial_mass,vel_error(1,i),V1_traction,V2_traction);
         accF(1,i+1)=Traction - Resistance + grad_prof(1,i);

         if accF(1,i+1)>accrate_fix
             accF(1,i+1)=accrate_fix+(accF(1,i+1)-accrate_fix)*0.1;
             Traction=accF(1,i+1)+Resistance - grad_prof(1,i);
         end
         velF(1,i+1)=(velF(1,i).^2+2*accF(1,i+1)*(del_S)).^0.5; 
         else%cruising
             
             accF(1,i+1)=0;
             Traction=accF(1,i+1)+Resistance - grad_prof(1,i);
             velF(1,i+1)=vel_limit(1,i+1);
         end
 end
  Traction_power_forward(1,i)=Traction*inertial_mass*1000*velF(1,i);
         if ~isreal(velF(1,i))
             a=1;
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
        brakerate_fix=brakerate_fixset(STSi);
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%  
        
        Resistance=(Davis(1)+Davis(2)*velB(1,i+1)+Davis(3)*(velB(1,i+1))^2)/inertial_mass;
        %% 2022.1.7 new two coasting speed
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%         if Coasting(STSi)==1
%             %coasting control, 'velB<1' represents the last distance step of the last station
%             %if 'velB(1,i+1)<1 'is not added in this condition, the last
%             %distance step will cost a great amount of time, because the
%             %speed limit at the stations are low
%             if velB(1,i+1)<coasting_low(i+1)||velB(1,i+1)<1 
%                 brake_rate=brake(velB(1,i+1), max_accel_brake, Max_brake_power, inertial_mass,V1_brake,V2_brake);%, Coasting, Coasting_vel);
%                 accB(1,i)=Resistance + brake_rate- grad_prof(1,i+1);
%             else
%                 if vel_limit(i+1)<1 && vel_limit(i)<1||...% at a station ,keep the speed
%                    coasting_low(1,i+1)==coasting_high(1,i+1) %high and low coasting speed are the same and velB(i+1)>=coasting_low(i+1), cruising
%                     accB(1,i)=0;
%                     brake_rate=accB(1,i)-Resistance +grad_prof(1,i+1);
%                 else
%                     brake_rate=0;
%                     accB(1,i)=Resistance + brake_rate- grad_prof(1,i+1);
%                     velB(1,i)=(velB(1,i+1)^2+2*accB(1,i)*(del_S))^0.5;
%                     %the train is about to arrived at the staion but slope make the
%                     %train speed up(this is the situation that the minimum value ofcst_low can be 0 )
%                     if accB(1,i)<0 && velB(1,i+1)<=1
%                         brake_rate=brake(velB(1,i+1), max_accel_brake, Max_brake_power, inertial_mass,V1_brake,V2_brake);%, Coasting, Coasting_vel);
%                         accB(1,i)=Resistance + brake_rate- grad_prof(1,i+1);
%                     else
%                         %when there is steep slope during coasting,coasting untile reaches the lower coasting speed,
%                         %and then cruising untile the slope end
%                         %this is to avoid oscilation between coasting and
%                         %full braking
%                         if accB(1,i)<0 && velB(1,i)<=coasting_low(i) && velB(1,i+1)>=coasting_low(i)
% %                        if accB(1,i)<0 && velB(1,i)<=20/3.6
%                            
%                             accB(1,i)=0;
%                             brake_rate=accB(1,i)-Resistance +grad_prof(1,i+1);
%                         end
%                     end
%                     
%                 end
%             end
%         else
%                 brake_rate=brake(velB(1,i+1), max_accel_brake, Max_brake_power, inertial_mass,V1_brake,V2_brake);%, Coasting, Coasting_vel);
%                 accB(1,i)=Resistance + brake_rate- grad_prof(1,i+1);
%         end
%         
%  
%         if accB(1,i)>brakerate_fix                                   
%             accB(1,i)=brakerate_fix+(accB(1,i)-brakerate_fix)*0.1;         
%             brake_rate=accB(1,i)-Resistance +grad_prof(1,i+1);
%         end                                                     
%         
%         Traction_power_backward(1,i+1)=brake_rate*inertial_mass*1000*velB(1,i+1);
%         velB(1,i)=(velB(1,i+1)^2+2*accB(1,i)*(del_S))^0.5;
% %         % velB reach high and low coasting speed 
% %        %delete in 2022.04.04, this can cause cruising, the energy
% %        consumption will not be calculated in forward calculation
% 
% %         if velB(1,i)>=coasting_high(1,i)
% %             velB(1,i)=coasting_high(1,i);
% %         end
%         % velB reach vel_limit, velB cannot become vel,because of velF can 
%         if velB(1,i)>=vel_limit(1,i)
%             velB(1,i)=vel_limit(1,i);
%         end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
             %% 2023.5.3 do not consider the coasting speed when calculated from backward to forward
             %because when the coasting_low is considered, cruising regime
             %will be used when the speed reduce to the coasting_low.
             brake_rate=brake(velB(1,i+1), max_accel_brake, Max_brake_power, inertial_mass,V1_brake,V2_brake);%, Coasting, Coasting_vel);
             accB(1,i)=Resistance + brake_rate- grad_prof(1,i+1);
             Traction_power_backward(1,i+1)=brake_rate*inertial_mass*1000*velB(1,i+1);
             velB(1,i)=(velB(1,i+1)^2+2*accB(1,i)*(del_S))^0.5;
             if velB(1,i)>=vel_limit(1,i)
                 velB(1,i)=vel_limit(1,i);
             end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%   
    else
        velB(1,i) = vel_limit(1,i);
    end
         if ~isreal(velB(1,i))
             a=1;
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
       running_inter(STSi-1)=T(1,fix(station_info(STSi,1)*1000))-T(1,fix(station_info(STSi-1,1)*1000)+1);
   else
       if STSi==2 && station_num~=2 
           %this is for the first inter-stationand the jouney has more than one inter-station
           running_inter(STSi-1)=T(1,fix(station_info(STSi,1)*1000)); 
       else
           if STSi==station_num && station_num~=2 
           %for the last inter-station and the jouney has more than
           %one inter-station
            running_inter(STSi-1)=T(1,fix(station_info(STSi,1)*1000)+1)-T(1,fix(station_info(STSi-1,1)*1000)+1); 
           else
               %this is for the first inter-stationand the jouney has only one inter-station
               running_inter(STSi-1)=T(1,fix(station_info(STSi,1)*1000)+1); 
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
altitude_calculate  %altitude calculation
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

Total_E=sum(EnergyF_new)/1000/3600;%energy consumption(kwh)
obj=15*Total_E+running_inter;

s_out = s;              % Data Jarak
v_out = vel;            % Data Kecepatan
vlim_out = vel_limit;   % Data Limit


% figure()
% plot(s,velF);
% hold on
% plot(s,velB);
% figure()
% plot(T,vel);
% figure()
% plot(s/1000,vel_limit*3.6)
% figure()
% plot(s/1000,velB*3.6)
% hold on
% plot(s/1000,velF*3.6)
% hold on
% plot(s/1000,vel_limit*3.6,'--')
% hold on
% plot(s/1000,coasting_high*3.6,'--')
% hold on
% plot(s/1000,coasting_low*3.6,'--')
% xlabel('distance (km)')
% ylabel('speed (km/h)')
% legend('SpeedB', 'SpeedF','speed limit','upper bound of coasting','lower bound of coasting')
% A=[Total_E running_inter X];
% 
% if Total_E~=100000
%     writematrix(A,'energy_time_GA_CR.xls','WriteMode','append');
% end
%% This is for the surrogateopt that don't have constrain function
% if running_inter<199 || running_inter>201
%     return
% end
% A=[Total_E running_inter X];
% if Total_E~=1000
%     writematrix(A,'energy_time_GA.xls','WriteMode','append');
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
end

