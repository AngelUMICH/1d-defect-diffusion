%Author: Angel Chavira Start Date: 10/26/2020 End Date: 
%MATSCIE 550 Final Project Diffusivity
%MATLAB R2020a

%% Part a. Plotting a few curves of the solution to thin film diffusion. I
% will be plotting silicon in aluminum diffusivity.
global D
kb   = 8.625e-5;%eV/K - Boltzman Constant
beta = 1;%nm^2 this was chosen arbitrarily
a    = 1;%nm - jump distance
v0   = 1e12;%Hz - Debye Frequency
T    = 1300;%K - temperature of system
D    = 1/2*a^2*v0*exp(-0.33/(kb*T));% Diff at 300K and Hm = 1eV %nm^2/s
D    = D/1e9; %nm^2/ns %I am doing this to convert to nanoseconds 1s = 1e9ns
x    = -1000:a:1000; %nm - domain range of concentration calcs
c    = zeros(5,numel(x));%nm^-3 - initializing concentration matrix
max_x= 500; %this is the width of the pdf functions that will be calculated
counter = 1;
for t = linspace(200,2000,5)%ns
    c(counter,:)= beta/(2*sqrt(pi*D*t))*exp(-x.^2/(4*D*t));
    counter = counter+1;
end

t = linspace(200,2000,5);

figure(1)
hold on
leg = {};
for curve = 1:size(c,1)
    plot(x,c(curve,:))
    leg{curve} = append(num2str(t(curve)),' ns'); 
end
legend(leg)
hold off
xlabel('Distance from Center (nm)')
ylabel('Concentration (nm^3)')
% title('Analytically Solved Concentration vs Distance')
%Getting pdf for the analytical solution at integer values and [-50,50]
%and t = 2000ns
ana_probs = c(end,abs(x)<=max_x)./(sum(c(end,abs(x)<=max_x))*1);%where 1 is the dx
% ana_probs = ana_probs(abs(x)<=max_x);
% plot(-50:50,ana_probs)
%% Part b. Using a numerical solver to solve fick's second law using pdepe
xmesh = -1000:0.5:1000;
t     = 0:2000;%ns
sol = pdepe(0,@pdefun,@icfun,@bcfun,xmesh,t); %rows in sol are different times
%the initial concentration at x=0 was set to 12 arbitrarily, so that graphs
%can look as similar as possible to analytical solution. Please refer to
%intial conditions function near the end of this script.

t = linspace(200,2000,5);%restated to plot same curves as in figure 1

figure(2)
hold on
for i = 1:size(t,2)
    plot(xmesh, sol(t(i),:))
    leg{i} = append(num2str(t(i)),' ns'); 
end
hold off
legend(leg)
xlabel('Distance from Center (nm)')
ylabel('Concentration (nm^3)')
% title('Numerically Solved Concentration vs Distance')
% xlim([-50 50])
% ylim([0 0.35])

%I need to convert 'sol' to probability density function (pdf). I only need
% the pdf for when t = 2000ns
num_probs = sol(end,:)./(sum(sol(end,and(mod(xmesh,1)==0, abs(xmesh)<=max_x)))*1); %converted entire curve
num_probs = num_probs(and(mod(xmesh,1)==0, abs(xmesh)<=max_x));%b/w [-50,50]

rms_sim1 = zeros(1,10);
rms_sim2 = zeros(1,10);
for q = 1:10
%% Part c Kinetic Monte Carlo Simulation
%The amount of particles that are created is determined by the number of
%particles whose 1D positions I track using matrix 'particle_pos'.

num_particles = 500; %number of particles that are created
time = 2e6; %picoseconds = 1e-3ns = 1e-12 s
particle_pos = zeros(num_particles,1); %ten particles created. all start at x=0

%kmc loop
for step = 1:time %1 step is equal to one 1ps. 2e6 steps equals 2000ns.
    rand_nums = rand(size(particle_pos));
    for particle = 1:size(particle_pos,1)
        if rand_nums(particle) < 0.5
            particle_pos(particle) = particle_pos(particle) - a ;
        elseif rand_nums(particle) > 0.5
            particle_pos(particle) = particle_pos(particle) + a ;
        end
    end
end

figure (3)
% h = histogram(particle_pos,'BinMethod','scott', 'Normalization','pdf');%this converts to a pdf curve
h = histogram(particle_pos,'BinWidth',25);
% title('KMC : Particle Locations w/o Hm')
xlabel('Distance from Center (nm)')
ylabel('# of particles at same position')

%Creating vector for pdf comparison
yvalues = h.Values; %these are retrieved from the histogram object 'h'
xvalues = h.BinEdges;
hy = zeros(1,numel(xvalues)-1);
hx = zeros(1,numel(xvalues)-1);
count = 1;
%this has to be done because I want to compare y values at the exact x value
for i = 1:((xvalues(end) - xvalues(1))/a) %from left to right
    xpos = xvalues(1) + (i-1)*a;
    hx(i) = xpos;
    hy(i) = yvalues(count);
    
    if xpos == xvalues(count+1)
        count = count + 1;
    end
end %by this point deltaX is the same as in other vectors I wish to compare

%Creating pdf for simulation but only for [-100,100]
if sum(hy(and(mod(hx,1)==0, abs(hx)<=max_x))) == 0
    sim_probs = zeros(1,numel(hy));
else
    sim_probs = hy./(sum(hy(and(mod(hx,1)==0, abs(hx)<=max_x)))*1); 
end
sim_probs = sim_probs(abs(hx)<=max_x);

%% Kinetic Monte Carlo Simulation With Activation Energy
% We get Hm (migration enthalpy) then we get prob. exp(-Hm/kT). If previous
% prob. is greater than the random number [0,1] then defect will be able to
% move. We then get another random number, if new random number is less
% than or equal to 0.5 defect moves to the left and if more, moves right.

%number of particles that are created is the same as in the first kmc
%picoseconds = 1e-3ns = 1e-12 s --- same is in previous kmc
Hm = 0.33;%eV
Hm_prob = exp(-Hm/(kb*T));%defect migration prob
particle_pos_2 = zeros(num_particles,1); %ten particles created. all start at x=0

%kmc loop
for step = 1:time %1 step is equal to one 1ps. 2e6 steps equals 2000ns.
    rand_nums = rand(size(particle_pos_2,1),2);%we need two rand for defects
    for particle = 1:size(particle_pos_2,1)
        if rand_nums(particle,1) < Hm_prob %checking for jump (yes or no)
            if rand_nums(particle,2) <= 0.5 %jump left
                particle_pos_2(particle) = particle_pos_2(particle) - a ;
            elseif rand_nums(particle,2) > 0.5 %jump right
                particle_pos_2(particle) = particle_pos_2(particle) + a ;
            end
        end
    end
end

figure (4)
% h = histogram(particle_pos,'BinMethod','scott', 'Normalization','pdf');%this converts to a pdf curve
h2 = histogram(particle_pos_2,'BinWidth',25);
str = "KMC : Particle Locations with Hm = " + num2str(Hm) + "eV";
% title(str)
xlabel('Distance from Center (nm)')
ylabel('# of particles at same position')

%getting pdf for this simulation to then calculate RMS against analytical
yvalues = h2.Values; %these are retrieved from the histogram object 'h'
xvalues = h2.BinEdges;
hy2 = zeros(1,numel(xvalues)-1);
hx2 = zeros(1,numel(xvalues)-1);
count = 1;
%this has to be done because I want to compare y values at the exact x value
for i = 1:((xvalues(end) - xvalues(1))/a) %from left to right
    xpos = xvalues(1) + (i-1)*a;
    hx2(i) = xpos;
    hy2(i) = yvalues(count);
    
    if xpos == xvalues(count+1)
        count = count + 1;
    end
end 

%Creating pdf for simulation but only for [-100,100]
if sum(hy2(and(mod(hx2,1)==0, abs(hx2)<=max_x))) == 0
    sim_probs2 = zeros(1,numel(hy2));
else
    sim_probs2 = hy2./(sum(hy2(and(mod(hx2,1)==0, abs(hx2)<=max_x)))*1); 
end
sim_probs2 = sim_probs2(abs(hx2)<=max_x);

% figure(5)
% plot(hx2(abs(hx2)<=max_x), sim_probs2)

%% Calculating RMS
%Calculating RMS error b/w previous KMC simulation and both numerical and
%analytical solutions. I will compare probability distribution functions
%because I do not have a volume to calculate concentration from the kmc
%simulation.


%Here we compare using RMS error at t=2000ns
%Note all pdf were created correctly for [-100,100]
%However, they were only compared for [-50,50]

rms_KMC_ana = root_mean_sq(sim_probs, ana_probs); 

rms_KMC_num = root_mean_sq(sim_probs, num_probs);

rms_num_ana = root_mean_sq(num_probs, ana_probs);

rms_KMC2_ana= root_mean_sq(sim_probs2,ana_probs);

sprintf('RMS for: \n KMC&Analytical = %.3e \n KMC&Numerical = %.3e \n Numerical&Analytical = %.3e \n KMC with Activation&Analytical = %.3e' ...
        , rms_KMC_ana, rms_KMC_num, rms_num_ana, rms_KMC2_ana)
    
sprintf('RMS ratio for: \n KMC&Analytical = %.3e \n KMC2&Analytical = %.3e', ...
        rms_KMC_ana/sqrt(mean(ana_probs.^2)), rms_KMC2_ana/sqrt(mean(ana_probs.^2)))

rms_sim1(q) = rms_KMC_ana/sqrt(mean(ana_probs.^2));
rms_sim2(q) = rms_KMC2_ana/sqrt(mean(ana_probs.^2));
end    
sprintf('KMC without Hm %.3e \n KMC with Hm %.3e', mean(rms_sim1), mean(rms_sim2))
%% Functions
%the function to solve is: dc/dt = D*(dc^2/d^2x)
function [c,f,s] = pdefun(x,t,u,dudx)
    global D
    c = 1;
    f = D*dudx;
    s = 0;
end

%initially there is nothing except at peak at x=0
function c0 = icfun(x)
    c0 = 0;
    if x == 0
        c0 = 1; %this was set to 12 to best match analytical solution
    end
end

%boundary conditions: c(-inf,t) = 0 and c(inf,t) = 0
%the actual distance from infinity is determined by the xmesh vector.
function [pL,qL,pR,qR] = bcfun(xL,uL,xR,uR,t)
    pL = uL;
    qL = 0;
    pR = uR;
    qR = 0;
end

function [RMS] = root_mean_sq(v1, v2)
    dif_2 = (v1-v2).^2;
    RMS = sqrt(mean(dif_2));
end