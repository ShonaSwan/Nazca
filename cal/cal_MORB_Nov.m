% specify petrological model composition parameters
% compositions specified as oxides (oxd) -> mineral endmembers (mem) 
% -> mineral systems (msy) -> melting model components (cmp)
clear cal;

% number of oxides, mineral end-members, mineral systems, model components
cal.noxd   = 10;
cal.nmem   = 17;
cal.nmsy   = 7;
cal.ncmp   = 6;

% label strings for all compositional representations
cal.oxdStr = {'SiO$_2$','TiO$_2$','Al$_2$O$_3$','Cr$_2$O$_3$','FeO','MgO','CaO','Na$_2$O','K$_2$O','H$_2$O'};
     elStr = {'Si','Ti','Al','Cr','Fe','Mg','Ca','Na','K','H'};
cal.memStr = {'for','fay','opx1','opx2','opx3','cpx1','cpx2','cpx3','cpx4','spl1','spl2','fsp1','fsp2','fsp3','phl','bio','qtz'};
cal.msyStr = {'olv','opx','cpx','spn','fsp','mic','qtz'};
cal.cmpStr = {'hrz','spx','bas','try','pgr','hab'};


for i = 1:cal.ncmp; cal.(cal.cmpStr{i}) = i; end
for i = 1:cal.nmsy; cal.(cal.msyStr{i}) = i; end
for i = 1:cal.nmem; cal.(cal.memStr{i}) = i; end
for i = 1:cal.noxd; cal.(elStr{i}) = i; end

%           SiO2 TiO2 Cr2O3 Al2O3 FeO MgO CaO Na2O K2O H2O
cal.ioxd = [   1    2    3   4   5   6   7    8    9  ]; % oxide indices for viscosity, density functions

%           plg  olv  cpx  qtz
cal.imsy = [ 5    2    1    6];  % mineral system indices for plotting basalt tetrahedron

% oxide composition of mineral end-members
%                SiO2       TiO2      Al2O3      Cr2O3     FeO       MgO        CaO       Na2O      K2O      H2O       
cal.mem_oxd = [    41.0700         0         0         0    9.3600   49.5700         0         0         0         0
                   30.8700         0         0         0   63.4000    5.7300         0         0         0         0
                  
                   53.5400         0    7.0800         0    6.4200   30.9400    2.0200         0         0         0
                   54.6600         0    5.6600         0    5.8200   32.1100    1.7500         0         0         0
                   55.2300         0    3.8500         0    6.1900   31.8900    2.8400         0         0         0
                  
                   53.3600    0.6100    6.5500         0    4.6500   23.9000   10.0600    0.8000         0         0
                   53.8300    0.1000    2.8000         0    3.7000   19.9900   19.5800         0         0         0
                   53.0200    0.4900    3.0700         0    4.2500   18.5600   20.2300    0.3800         0         0
                   50.7700    1.1700    0.6300         0   27.0800    5.8300   12.8800    1.6400         0         0
                        
                         0         0   41.9800   28.0400   10.3700   19.6100         0         0         0         0
                         0   27.7400         0         0   71.5500    0.7100         0         0         0         0
                  
                   47.7600         0   33.5400         0         0         0   16.5300    2.0400    0.1300         0
                   64.1400         0   22.4100         0         0         0    3.5200    9.3300    0.6000         0
                   66.1100         0   19.7300         0         0         0    0.8500    5.7000    7.6100         0
                  
                   39.0000    2.0000   11.0000    1.0000    4.0000   24.0000         0         0   11.0000    8.0000
                   35.9500    3.4000   11.6900         0   30.3400    5.9800         0         0    9.7000    2.9400
                 
                   100.0000         0         0         0         0         0         0         0         0         0];     

cal.mem_oxd = cal.mem_oxd./sum(cal.mem_oxd,2)*100; 

% mineral end-members in mineral systems
cal.msy_mem = [1  1  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0     % olivine (olv) 
               0  0  1  1  1  0  0  0  0  0  0  0  0  0  0  0  0     % orthopyroxene(opx) 
               0  0  0  0  0  1  1  1  1  0  0  0  0  0  0  0  0     % clinopyroxene (cpx) 
               0  0  0  0  0  0  0  0  0  1  1  0  0  0  0  0  0     % spinel (spn) 
               0  0  0  0  0  0  0  0  0  0  0  1  1  1  0  0  0     % feldspar (fsp)
               0  0  0  0  0  0  0  0  0  0  0  0  0  0  1  1  0     % Mica (mic)
               0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  1   ];   % quartz (qtz)
         


% mineral end-member composition of melting model components

%Need to populate this table once I have finished MCMC

%              for     fay	   opx1    opx2  opx3  cpx1  cpx2  cpx3	  cpx4  spl1	spl2  fsp1	fsp2  fsp3	phl	  bio	 qtz
cal.cmp_mem = [ 76     1.3     22.6     0     0      0     0     0      0     0.1     0     0     0      0     0     0      0         % Harzburgite (hrz)
               
                48.5   0.6	    0.1	   23.2	  0.1   19	  6.7	 0	    0	  1.8	  0	    0	  0	     0	   0	 0	    0         % Spinel pyroxenite (spx)
               
                 1.81  8.76	    0	    0	 16.04   0	  0	    25.93	4.12   0	  0	   38.27  5.07	 0	   0	 0	    0         % Basalt (bas)
                 
                 0	   0	    0	    0	  0	     0	  0	     0	   36.6	   4.6	 12.9	0	 45.7	0.2	   0	 0	    0         % Trachyte (try)
                 
                 0	   0	    0	    0	  0	     0	  0	     0	    5.31   0	  0.4	0	  0	   66.06   0	 5.31  22.92      % Plagiogranite (pgr)
               
                27.13  3.6	    0.1	    0	  0	    16.22 9.01	 0	    0	   3.6	  0	   21.72  0	    0	  18.62	 0	    0 ];      % Hydrous alkaline basalt (hab)
                  

cal.cmp_mem = cal.cmp_mem./sum(cal.cmp_mem,2)*100;


% mineral systems composition of melting model components
cal.cmp_msy = cal.cmp_mem*cal.msy_mem.';

% oxide composition of melting model components
cal.cmp_oxd = cal.cmp_mem*cal.mem_oxd./100;

% oxide composition of mineral systems in melting model components
for i=1:cal.ncmp
    for j=1:cal.nmsy
        cal.cmp_msy_oxd(i,j,:) = cal.cmp_mem(i,cal.msy_mem(j,:)==1)*cal.mem_oxd(cal.msy_mem(j,:)==1,:)./sum(cal.cmp_mem(i,cal.msy_mem(j,:)==1)+1e-32);
    end
end

% set pure component melting points T_m^i at P=0
cal.T0  = [1850  1600    1120    950     760    700];

% set first coeff. for P-dependence of T_m^i [GPa]
cal.A   = [7.5  7.0     2.90    2.00    2.00   4.0];

% set second coeff. for P-dependence of T_m^i [1]
cal.B   = [7.   7.0     2.50    2.20    1.70   4.6];

% set coeff. for T-dependence of partition coefficients K^i [1/K]
cal.r  = [30    10     1.80    7.7      12    10.0 ];

% set entropy gain of fusion DeltaS [J/K]
cal.Dsx = 300;

% specify geochemical model parameters
cal.ntrc     = 6;                    % number of trace elements
cal.trcStr   = {'K 0.01','K 0.10','K 0.5','K 3.00','K 10.0','K 0.5'};
cal.Ktrc_mem = [0.01;0.10;0.5;3.0;10.0;0.5].*ones(cal.ntrc,cal.nmem);
cal.ElRatio  = [1,4;2,5;3,6];

% specify density parameters
% %               for  fay  ant  san  dps  aug  ulv  crm  phl  dol  qtz
% cal.rhox0   = [3200,4000,2680,2550,3210,3520,3930,4730,2700,2700,2540]; % mem ref densities [kg/m3]

              %for  fay	 opx1 opx2 opx3 cpx1 cpx2 cpx3 cpx4 spl1 spl2 fsp1 fsp2 fsp3 phl  bio  qtz
cal.rhox0 = [ 3200,4000,3200,3400,4000,3210,3280,3450,3580,3520,3930,2680,2650,2550,2700,2700,2540 ];


% % specify three-phase coefficient model parameters
% %              for  fay  ant  alb   dps  aug  ulv  crm  phl  dol  qtz
% cal.etax0   = [1e19,1e19,1e17,1e17,1e20,1e20,1e17,1e17,1e15,1e16,1e19]; % mem ref viscosities [Pas]

%             %for  fay	 opx1 opx2 opx3 cpx1 cpx2 cpx3 cpx4 spl1 spl2 fsp1 fsp2 fsp3 phl  bio  qtz
cal.etax0 = [ 1e19,1e15, 1e19,1e19,1e17,1e17,1e17,1e20,1e20,1e17,1e17,1e17,1e17,1e17,1e15,1e17,1e16 ];

cal.Eax     = 300e3;                  % solid viscosity activation energy [J/mol]
cal.AA      =[ 0.5989, 0.1772; ...    % permission slopes
               0.0397, 0.1182 ];      % increases permission slopes away from step function 

cal.BB      =[ 0.6870, 0.3130; ...  % permission step locations
               0.9998, 0.0002;];        % sets midpoint of step functions

cal.CC      =[[0.9826, 0.0174]*9.1697; ... % permission step widths
              [0.1695, 0.8305]*4.2773;];   % factor increases width of step functions

% convergence tolerance
cal.tol     = 1e-9;
cal.alpha   = 0.5;