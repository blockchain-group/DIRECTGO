function [ret_minval, final_xatmin, history] = parallel_dDirect_L1...
    (Problem, opts, bounds)
%--------------------------------------------------------------------------
% Function   : parallel_dDirect
% Author 1   : Linas Stripinis          (linas.stripinis@mif.vu.lt)
% Author 2   : Remigijus Paualvicius    (remigijus.paulavicius@mif.vu.lt)
% Created on : 04/19/2020
% Purpose    : DIRECT optimization algorithm for box constraints.
%--------------------------------------------------------------------------
% [minima, xatmin, history] = parallel_dDirect(Problem, opts, bounds)
%       parallel  - parallel version of the algorithm
%       d         - dynamic memory management in data structure
%       DIRECT    - DIRECT(DIvide a hyper-RECTangle) algorithm
%       L1        - Exact L1 Penalty Functions
%
% Input parameters:
%       Problem - Structure containing problem
%                 Problem.f       = Objective function handle
%
%       bounds  - (n x 2) matrix of bound constraints LB <= x <= UB
%                 The first column is the LB bounds and the second
%                 column contains the UB bounds
%
%       opts    - MATLAB structure which contains options.
%                 opts.maxevals  = max. number of function evals
%                 opts.maxits    = max. number of iterations
%                 opts.maxdeep   = max. number of rect. divisions
%                 opts.testflag  = 1 if globalmin known, 2 stop when
%                                  fmin <= opts.ftarget, 0 otherwise
%                 opts.globalmin = globalmin (if known)
%                 opts.showits   = 1 print iteration status
%                 opts.ep        = global/local weight parameter
%                 opts.tol       = tolerance for termination if
%                                  testflag = 1
%                 opts.ftarget   = target value, stop when fmin <= ftarget
%                                  if testflag = 2 (default: -inf)
%                 opts.penalty   = penalty for constraint functions
%
% Output parameters:
%       minima  -  best minimum value which was founded
%
%       xatmin  - coordinate of minimal value
%
%       history - (iterations x 4) matrix of iteration history
%                 First column coresponds iterations
%                 Second column coresponds number of objective function
%                 evaluations
%                 Third column coresponds minima value of objecgtive
%                 function which was founded at iterations
%                 Third column coresponds time cost of the algorithm
%
% Original DIRECT implementation taken from:
%--------------------------------------------------------------------------
% D.R. Jones, C.D. Perttunen, and B.E. Stuckman. "Lipschitzian
% Optimization Without the Lipschitz Constant". Journal of Optimization
% Theory and Application, 79(1):157-181, (1993). DOI 10.1007/BF00941892
%
% D. E. Finkel, Global optimization with the Direct algorithm,
% Ph.D. thesis, North Carolina State University (2005).
%
% Constraint handling strategie taken from:
%--------------------------------------------------------------------------
% D. E. Finkel. 2005. Global Optimization with the Direct Algorithm. 
% Ph.D. Dissertation. North Carolina State University.
%
% Parallel scheme taken from:
%--------------------------------------------------------------------------
% Linas Stripinis, Julius Žilinskas, Leocadio G. Casado, and Remigijus 
% Paulavičius. 2021. On MATLAB experience in accelerating DIRECT-GLce
% algorithm for constrained global optimization through dynamic data 
% structures and parallelization. Appl. Math. Comput. 390 (2021), 1–17.
% https://doi.org/10.1016/j.amc.2020.125596
%--------------------------------------------------------------------------
if nargin == 2, bounds = []; end
if nargin == 1, bounds = []; opts = []; end

% Get options
[SS, VAL, Problem] = Options(opts, nargout, Problem, bounds);

spmd                              % Execute code in parallel on labs
%--------------------------------------------------------------------------
    for i = 1:10000
        if labindex == 1 
            labSend([], 2:SS.workers)
        else
            labReceive(1);
        end         
    end
    % Alocate sets and create initial variables
    [MSS, CE, third, VAL, MD, SS] = Alocate(SS, VAL);
    
    if labindex == 1 
        [MSS, CE, DT, VAL, SS, fmin, xmin] = Initialization(Problem,...
            MSS, CE, VAL, SS);
    else        
        DT = labReceive(1);
    end
    while VAL.perror > SS.TOL       % Main loop
        [MSS, CE, DT, MD] = subdivision(VAL, Problem,...
            DT, MSS, CE, third, SS, MD);
        if labindex == 1            % Gather information from workers
            [DT, fmin, VAL, SS, xmin] = Master(VAL, SS, DT);
        else                        % Receive information from master
            [DT, ~, TAG] = labReceive(1); 
            if TAG == 1
                VAL.perror = -1; 
            end
        end
    end                              % End of while
%--------------------------------------------------------------------------
end                                 % End of SPMD block
ret_minval      = fmin{1};          % Return value
final_xatmin    = xmin{1};       	% Return point
TT              = SS{1};
VAL             = VAL{1};
history         = TT.history(1:(VAL.itctr), 1:4); % Return history
%--------------------------------------------------------------------------
return

%--------------------------------------------------------------------------
% AUXILIARY FUNCTION BLOCK
%--------------------------------------------------------------------------

%--------------------------------------------------------------------------
% Function  : SS
% Purpose   : Get options from inputs
%--------------------------------------------------------------------------
function [OPTI, VAL, Problem] = Options(opts, narg, Problem, bounds)
%--------------------------------------------------------------------------
% Determine option values
if nargin < 3 && isempty(opts)
    opts = [];
end
getopts(opts, 'maxits', 1000,'maxevals', 100000, 'maxdeep', 1000,...
    'testflag', 0, 'tol', 0.01, 'showits', 1, 'dimension', 1, 'ept',...
    1e-8, 'globalmin', 0, 'globalxmin', 0, 'ep', 1e-4, 'penalty', 1000, 'ftarget', -inf);

if isempty(bounds)

% Return the problem information.
getInfo = feval(Problem.f);

if getInfo.ng ~= 0 || getInfo.nh ~= 0
    Problem.constraint = getInfo.confun;
end
    
% dimension
    if getInfo.nx == 0
        VAL.n = dimension;
    else
        VAL.n = getInfo.nx;
    end
    
    VAL.a = arrayfun(@(i) getInfo.xl(i), 1:VAL.n)'; % left bound
    VAL.b = arrayfun(@(i) getInfo.xu(i), 1:VAL.n)'; % right bound
    
    if testflag == 1
% minimum value of function
        OPTI.globalMIN  = getInfo.fmin(VAL.n);
% minimum point of function
        OPTI.globalXMIN = getInfo.xmin(VAL.n);
    end
else
    VAL.a = bounds(:, 1);               % left bound
    VAL.b = bounds(:, 2);               % right bound
    VAL.n = size(bounds, 1);            % dimension
    if testflag == 1
        OPTI.globalMIN = globalmin;     % minimum value of function
        OPTI.globalXMIN = globalxmin;   % minimum point of function
    end
end

OPTI.G_nargout = narg;     % output arguments
OPTI.MAXits    = maxits;   % Fmax of iterations
OPTI.MAXevals  = maxevals; % Fmax # of function evaluations
OPTI.MAXdeep   = maxdeep;  % Fmax number of side divisions
OPTI.TESTflag  = testflag; % terminate if global minima is known
OPTI.showITS   = showits;  % print iteration stat
OPTI.TOL       = tol;      % allowable relative error if f_reach is set
OPTI.ftarget = ftarget; % target value if testflag = 2
OPTI.ept       = ept;      % tollerance for constraints
OPTI.ep        = ep;       % global/local weight parameter
OPTI.penalty   = penalty;  % penalty for constraint functions

workers = gcp();
OPTI.workers = workers.NumWorkers;
%--------------------------------------------------------------------------
return

%--------------------------------------------------------------------------
% Function  : BEGIN
% Purpose   : Create necessary data accessible to all workers
%--------------------------------------------------------------------------
function [MSS, CE, third, VAL, MD, SS] = Alocate(SS, VAL)
%--------------------------------------------------------------------------
% Create Initial values
tic                                     % Mesure time
SS.MAXdeep = SS.MAXdeep*VAL.n;
VAL.count = 1;
VAL.perror = SS.TOL + 1;                  % initial perror (> TOL so the main loop starts)
CE = zeros(1, VAL.n*SS.MAXdeep);        % collum counter

% Create and allocating empty sets
MSS = struct('F', zeros(1), 'E', zeros(1), 'C', zeros(VAL.n, 1),...
    'L', zeros(VAL.n, 1), 'X', zeros(1));
MSS(1).Diam = 1/2*norm((1/3*(ones(VAL.n, 1))).^zeros(VAL.n, 1));
MD = {1};
L = zeros(VAL.n, 1);
for i = 1:SS.MAXdeep
    k = VAL.n*(i - 1);
    for j = 1:VAL.n
        L(j) = L(j) + 1;
        MSS(k + j + 1).Diam = 1/2*norm((1/3*(ones(VAL.n, 1))).^L);
    end
end

third           = zeros(1, SS.MAXdeep);     % delta values
third(1)        = 1/3;                      % first delta
for i = 2:SS.MAXdeep                        % all delta
    third(i)    = (1/3)*third(i - 1);
end
%--------------------------------------------------------------------------
return

%--------------------------------------------------------------------------
% Function  : Initialization
% Purpose   : Create necessary data for master
%--------------------------------------------------------------------------
function [MSS, CE, DATA, VAL, SS, fmin, xmin] = Initialization(Problem,...
    MSS, CE, VAL, SS)
%--------------------------------------------------------------------------
% Create and allocating empty sets
SS.history = zeros(SS.MAXdeep, 4);              % allocating history
VAL.fcount = 1;                                 % first fcnc counter
VAL.itctr = 1;                                  % initial iteration
VAL.time = 0;                                   % initial time
CE(1) = 1;                                      % \# in column.

% First evaluation
MSS(1).L(:, 1) = zeros(VAL.n,1);                % Lengths
MSS(1).C(:, 1) = ones(VAL.n,1)/2;               % Center point
MSS(1).E(1) = 1;                                % Index
[point, xmin] = deal(abs(VAL.b-VAL.a).*MSS(1).C(:, 1) + VAL.a);
MSS(1).F(1) = deal(feval(Problem.f, point)); 
MSS(1).X(1) = CallC(Problem, point, SS);

fmin(1) = MSS(1).X(1) + MSS(1).F(1);
fmin(2) = MSS(1).X(1);
% Divide values for workers
[KK, TT, I, DEL, VAL.fcount] = DIVas(VAL, SS, {1; 1; 1; 1; 1});
% work for master
DATA = {KK, TT, I, size(I,1), DEL, MSS(1).F(1)};

% Store History
if SS.G_nargout == 3
    SS.history(VAL.itctr, 1) = VAL.itctr;
    SS.history(VAL.itctr, 2) = VAL.fcount;
    SS.history(VAL.itctr, 3) = fmin(1);
    SS.history(VAL.itctr, 4) = VAL.time;
end
%--------------------------------------------------------------------------
labSend(DATA, 2:SS.workers);               % Send jobs to workers
%--------------------------------------------------------------------------
return

%--------------------------------------------------------------------------
% Function  : subdivision
% Purpose   : Calculate; new points, function values, lengths and indexes
%--------------------------------------------------------------------------
function [MSS, CE, DATA, MD] = subdivision(VAL, Problem,...
    DT, MSS, CE, third, SS, MD)
%--------------------------------------------------------------------------
% Create sets
excess = find(~cellfun(@isempty, DT{2}));       % excess work on Workers
lack = find(cellfun(@isempty, DT{2}));          % lack work on Workers
MAIN.FF = [];                                   % create set MAIN

if ~isempty(excess)                            % Is any excess POH on Worker
    if ~isempty(DT{2}{labindex})
        % Create and allocating empty sets
        DO = size(DT{2}{labindex}, 2);
        [MM.F, MM.X, MM.O, MM.E, MM.fef] = deal(zeros(1, DO));
        [MM.C, MM.L] = deal(zeros(VAL.n, DO));
        for j = 1:DO
            % Write information which be send
            MM.F(j) = MSS(DT{2}{labindex}(1, j)).F(DT{2}{labindex}(2, j));
            MM.X(j) = MSS(DT{2}{labindex}(1, j)).X(DT{2}{labindex}(2, j));
            MM.E(j) = MSS(DT{2}{labindex}(1, j)).E(DT{2}{labindex}(2, j));
            MM.C(:, j) = MSS(DT{2}{labindex}(1, j)).C(:, DT{2}{labindex}(2, j));
            MM.L(:, j) = MSS(DT{2}{labindex}(1, j)).L(:, DT{2}{labindex}(2, j));
            MM.fef(j) = DT{2}{labindex}(3, j);
            MM.O(j) = DT{2}{labindex}(1, j);
        end
        labSend(MM, lack(1));       	 % Send information to other labs
    else
        % Receive information
        if labindex == lack(1)
            [MO.F, MO.X, MO.O, MO.E, MO.fef, MO.L, MO.C] = deal([]);
            for j = 1:size(excess, 2)
                MOM = labReceive('any');
                MO.F = [MO.F, MOM.F];
                MO.X = [MO.X, MOM.X];
                MO.O = [MO.O, MOM.O];
                MO.C = [MO.C, MOM.C];
                MO.L = [MO.L, MOM.L];
                MO.E = [MO.E, MOM.E];
                MO.fef = [MO.fef, MOM.fef];
            end
        else
            MO = labReceive('any');
        end
        jj = find(lack == labindex);
        xc = DT{3}(lack(jj)) - size(DT{1}{lack(jj)}, 2);
        MAIN.FF = MO.F(1:xc); MO.F = MO.F(xc + 1:end);
        MAIN.XX = MO.X(1:xc); MO.X = MO.X(xc + 1:end);
        MAIN.CC = MO.C(:, 1:xc); MO.C = MO.C(:, xc + 1:end);
        MAIN.EE = MO.E(1:xc);   MO.E = MO.E(xc + 1:end);
        MAIN.LL = MO.L(:, 1:xc); MO.L = MO.L(:, xc + 1:end);
        MAIN.OO = MO.O(1:xc);   MO.O = MO.O(xc + 1:end);
        MAIN.ISS = MO.fef(1:xc); MO.fef = MO.fef(xc + 1:end);
        if size(lack, 2) ~= jj
            labSend(MO, lack(jj + 1));
        end
    end
end

% STORAGE of new rectangles
[MSS, CE] = STORAGE(Problem, MSS, CE, third, VAL, DT, MAIN, MD, SS);

% Find minima values
[xmin, fmin, hul] = find_min(CE, MSS, VAL.n, SS, DT{6});
DATA = {xmin, fmin, hul};
MD = hul(1, :);
%--------------------------------------------------------------------------
labBarrier
if labindex ~= 1                        % Send info to master
    labSend(DATA, 1);
end
%--------------------------------------------------------------------------
return

%--------------------------------------------------------------------------
% Function  : STORAGE
% Purpose   : Store information wrom workers
%--------------------------------------------------------------------------
function [MSS,CE] = STORAGE(Problem, MSS, CE, third, VAL, DATA, MAIN, MV, SS)
%--------------------------------------------------------------------------
[DD, LIMIT] = Calulcs(Problem, DATA, MSS, third, VAL, MAIN, SS);

for i = 1:LIMIT
    for h = 1:DD{i}.S
        II = DD{i}.mdx + h;
        if II > length(CE), CE(II) = 0; end
        if CE(II) == 0
            [MSS(II).L, MSS(II).C] = deal(zeros(VAL.n, 100));
            [MSS(II).F, MSS(II).X, MSS(II).E] = deal(zeros(1, 100));
        end
        IL           = CE(II) + 1;              % Left index
        IR           = CE(II) + 2;              % Right index
        CE(II)       = IR;                      % Colum index
        if CE(II) > size(MSS(II).F,2)
            MSS(II).L = [MSS(II).L, zeros(VAL.n, 100)];
            MSS(II).F = [MSS(II).F, nan(1, 100)];
            MSS(II).X = [MSS(II).X, nan(1, 100)];
            MSS(II).E = [MSS(II).E, zeros(1, 100)];
            MSS(II).C = [MSS(II).C, zeros(VAL.n, 100)];
        end
        MSS(II).F(IL) = DD{i}.L(DD{i}.lsx(h));          % Left f(x)
        MSS(II).F(IR) = DD{i}.R(DD{i}.lsx(h));          % Right f(x)
        MSS(II).X(IL) = DD{i}.Lx(DD{i}.lsx(h));         % Left f(x)
        MSS(II).X(IR) = DD{i}.Rx(DD{i}.lsx(h));         % Right f(x)
        MSS(II).E(IL) = DD{i}.eL(h);                    % Left fcn counter
        MSS(II).E(IR) = DD{i}.eR(h);                    % Right fcn counter
        MSS(II).L(:, IL) = DD{i}.lL(:, h);              % Left lenght
        MSS(II).L(:, IR) = DD{i}.lL(:, h);              % Right lenght
        MSS(II).C(:, IL) = DD{i}.cL(:, DD{i}.lsx(h));   % Left x
        MSS(II).C(:, IR) = DD{i}.cR(:, DD{i}.lsx(h));   % Right x
    end
    II = DD{i}.mdx + DD{i}.S;                       % SET index
    CE(II) = CE(II) + 1;                            % Colum index
    MSS(II).F(CE(II)) = DD{i}.O;                    % Center f(x)
    MSS(II).X(CE(II)) = DD{i}.Ox;                   % Center f(x)
    MSS(II).E(CE(II)) = DD{i}.eO;                   % Center fcn counter
    MSS(II).C(:, CE(II)) = DD{i}.cO;                % Center x
    MSS(II).L(:, CE(II)) = DD{i}.lL(:, DD{i}.S);    % Center lenght
end

D_O = DATA{5}{labindex};                % Indexes which can be replaced
remm = unique(D_O);

if isempty(remm) == 0
    for i = 1:size(remm, 2)
        I = remm(i);
        remov = cell2mat(MV(I));
        if (CE(I) - size(remov, 2)) == 0
            if find(CE ~= 0, 1, 'first') == I
                [MSS(I).E, MSS(I).L, MSS(I).F, MSS(I).X, MSS(I).C] = deal([]);
            end
        else
            C = setdiff(1:CE(I), remov);
            MSS(I).E(1:length(C)) = MSS(I).E(C);
            MSS(I).L(:, 1:length(C)) = MSS(I).L(:, C);
            MSS(I).F(1:length(C)) = MSS(I).F(C);
            MSS(I).X(1:length(C)) = MSS(I).X(C);
            MSS(I).C(:, 1:length(C)) = MSS(I).C(:, C);
        end
        CE(I) = CE(I) - size(remov, 2);
    end
end
%--------------------------------------------------------------------------
return

%--------------------------------------------------------------------------
% Function  : Calulcs
% Purpose   : Calculate; new points, function values, lengths and indexes
%--------------------------------------------------------------------------
function [A, LIMIT] = Calulcs(PR, DATA, MSS, third, VAL, MAIN, SS)
%--------------------------------------------------------------------------
LIMIT_w = size(DATA{1}{labindex},2);
LIMIT_s = size(MAIN.FF, 2);
LIMIT = LIMIT_s + LIMIT_w;
A = cell(1, LIMIT);
fc = zeros(1, LIMIT);
LL = zeros(VAL.n, LIMIT);

for i = 1:LIMIT_w
    A{i}.mdx = DATA{1}{labindex}(1, i);
    A{i}.O = MSS(A{i}.mdx).F(DATA{1}{labindex}(2, i));
    A{i}.Ox = MSS(A{i}.mdx).X(DATA{1}{labindex}(2, i));
    A{i}.eO = MSS(A{i}.mdx).E(DATA{1}{labindex}(2, i));
    A{i}.cO = MSS(A{i}.mdx).C(:, DATA{1}{labindex}(2, i));
    LL(:, i) = MSS(A{i}.mdx).L(:, DATA{1}{labindex}(2, i));
    fc(i) = DATA{1}{labindex}(3, i);
end

for i = 1:LIMIT_s
    j = LIMIT_w + i;
    A{j}.mdx = MAIN.OO(i);
    A{j}.O = MAIN.FF(i);
    A{j}.Ox = MAIN.XX(i);
    A{j}.eO = MAIN.EE(i);
    A{j}.cO = MAIN.CC(:, i);
    LL(:, j) = MAIN.LL(:, i);
    fc(j) = MAIN.ISS(i);
end

for i = 1:LIMIT
    DIVIS = find(LL(:, i) == min(LL(:, i)));
    DELTA = third(min(LL(:, i)) + 1);
    A{i}.S = length(DIVIS);
    [A{i}.L, A{i}.R, A{i}.Lx, A{i}.Rx, A{i}.eL, A{i}.eR] = deal(zeros(1, A{i}.S));
    A{i}.lL = LL(:, i)*ones(1, A{i}.S);
    A{i}.cL = A{i}.cO*ones(1, A{i}.S); A{i}.cR = A{i}.cL;
    
    for g = 1:A{i}.S
        A{i}.cL(DIVIS(g), g) = A{i}.cL(DIVIS(g), g) - DELTA;
        Point = abs(VAL.b - VAL.a).*A{i}.cL(:, g) + VAL.a;
        A{i}.L(g) = feval(PR.f, Point);
        A{i}.Lx(g) = CallC(PR, Point, SS);
        A{i}.cR(DIVIS(g), g) = A{i}.cR(DIVIS(g), g) + DELTA;
        Point = abs(VAL.b - VAL.a).*A{i}.cR(:, g) + VAL.a;
        A{i}.R(g) = feval(PR.f, Point);
        A{i}.Rx(g) = CallC(PR, Point, SS);
    end
    [~, A{i}.lsx] = sort([min(A{i}.L + A{i}.Lx, A{i}.R + A{i}.Rx)' DIVIS], 1);
    for g = 1:A{i}.S
        A{i}.lL(DIVIS(A{i}.lsx(1:g, 1)), g) =...
                                   A{i}.lL(DIVIS(A{i}.lsx(1:g, 1)), g) + 1;
        A{i}.eL(g) = fc(i) + 1;
        A{i}.eR(g) = fc(i) + 2;
        fc(i) = fc(i) + 2;
    end
end
%--------------------------------------------------------------------------
return

%--------------------------------------------------------------------------
% Function   :  CallConstraints
% Purpose    :  Evaluate Constraints at pointed specified
%--------------------------------------------------------------------------
function ret_value = CallC(Problem, point, OPTI)
%--------------------------------------------------------------------------
ret_value = 0;
if isfield(Problem, 'constraint')
    [con_g, con_h] = feval(Problem.constraint, point);
    % inequality
    for i = 1:length(con_g)
        if con_g(i) > OPTI.ept
            ret_value = ret_value + con_g(i)*OPTI.penalty;
        end
    end
    % equality
    for i = 1:length(con_h)
        if abs(con_h(i)) > OPTI.ept
            ret_value = ret_value + abs(con_h(i))*OPTI.penalty;
        end
    end
end
%--------------------------------------------------------------------------
return

%--------------------------------------------------------------------------
% Function   :  find_min
% Purpose    :  Find min value
%--------------------------------------------------------------------------
function [xmin, fmin, hul] = find_min(CE, MSS, n, SS, minval)
%--------------------------------------------------------------------------
if isempty(find(CE ~= 0, 1)) == 0
    % Create sets   
    length_of_MSS = find(CE ~= 0, 1, 'last');
    MV = nan(2, length_of_MSS);
    nonsize  = [MSS.Diam];
    [hulls, hul] = deal(cell(5, length_of_MSS));
    
    for i = 1:length_of_MSS
        if CE(i) ~= 0
            [MV(1, i), MV(2, i)] = min(MSS(i).F(1:CE(i)) + MSS(i).X(1:CE(i)));
            ties = find(MSS(i).F(1:CE(i)) + MSS(i).X(1:CE(i)) ==...
                min(MSS(i).F(1:CE(i)) + MSS(i).X(1:CE(i))));
            if ~isempty(ties)
                hulls{1, i} = ties;
                hulls{2, i} = nonsize(i)*ones(1, size(ties, 2));
                hulls{3, i} = MSS(i).F(ties) + MSS(i).X(ties);
                hulls{4, i} = labindex*ones(1, size(ties, 2));
                hulls{5, i} = i*ones(1, size(ties, 2));
            end
        end
        
    end

    [fmin(1), index] = min(MV(1, :));
    xmin = MSS(index).C(:,MV(2, index));
    fmin(2) = MSS(index).X(MV(2, index));
    minval = min([fmin(1), minval]);
    POH = Find_po(SS, minval, hulls);
    for i = 1:length(POH)
        hul{1, POH(i)} = hulls{1, POH(i)};
        hul{2, POH(i)} = hulls{2, POH(i)};
        hul{3, POH(i)} = hulls{3, POH(i)};
        hul{4, POH(i)} = hulls{4, POH(i)};
        hul{5, POH(i)} = hulls{5, POH(i)};
    end    
else
    xmin = zeros(n, 1);
    fmin = nan(1, 2);
    hul = cell(5, 1);
end
%--------------------------------------------------------------------------
return

%--------------------------------------------------------------------------
% Function   :  Split scalar
% Purpose    :  Divides rectangle i that is passed in
%--------------------------------------------------------------------------
function integerPerTask = split_scalar(intVal, numTasks)
%--------------------------------------------------------------------------
if intVal < numTasks
    numTasks = intVal;
end

split                         = fix(intVal / numTasks);
remainder                     = intVal - numTasks * split;
integerPerTask                = zeros(numTasks, 1);
integerPerTask(:)             = split;
integerPerTask(1:remainder)   = integerPerTask(1:remainder) + 1;
%--------------------------------------------------------------------------
return

%--------------------------------------------------------------------------
% Function  : Master
% Purpose   : last calculs of master
%--------------------------------------------------------------------------
function [DATA, fmin, VAL, SS, xmin] = Master(VAL, SS, D)
%--------------------------------------------------------------------------
% Block any action until all workers reach this point
[count, LB, MN, CC]  = deal(ones(1, SS.workers));
XR = zeros(VAL.n,SS.workers);
[Md, Mz, Mx, My, Mt] = deal(cell(1, VAL.count + VAL.n));
for i=1:SS.workers
    if i ~= labindex
        [D, L] = labReceive('any');     % Receive info from workers
        LB(i) = L;                      % labindex
    end
    count(i) = size(D{3}, 2);
    XR(:, i) = D{1}(:, 1);              % x
    MN(i) = D{2}(1);                    % minval
    CC(i) = D{2}(2);
    for j = 1:count(i)
        Md{1, j} = [cell2mat(Md(1, j)), cell2mat(D{3}(1, j))];
        Mz{1, j} = [cell2mat(Mz(1, j)), cell2mat(D{3}(2, j))];
        Mx{1, j} = [cell2mat(Mx(1, j)), cell2mat(D{3}(3, j))];
        My{1, j} = [cell2mat(My(1, j)), cell2mat(D{3}(4, j))];
        Mt{1, j} = [cell2mat(Mt(1, j)), cell2mat(D{3}(5, j))];
    end
end

% Update f_min and x_min
[fmin, fminindex] = min(MN);                         % f_min
constraint = CC(fminindex);
xmin = abs(VAL.b-VAL.a).*XR(:, fminindex) + VAL.a;
VAL.count = max(count);

for i = 1:VAL.count                     % Find min values
    if ~cellfun(@isempty, Mx(i))
        ties = find(abs(cell2mat(Mx(i)) - min(cell2mat(Mx(i)))) <= 1e-13);
        Md{i} = Md{i}(ties);
        Mz{i} = Mz{i}(ties);
        Mx{i} = Mx{i}(ties);
        My{i} = My{i}(ties);
        Mt{i} = Mt{i}(ties);
    end
end

hul = cell(5, VAL.count);
POH = Find_po(SS, fmin, [Md; Mz; Mx]);
for i = 1:length(POH)
    hul{1, POH(i)} = Md{1, POH(i)};
    hul{2, POH(i)} = Mz{1, POH(i)};
    hul{3, POH(i)} = Mx{1, POH(i)};
    hul{4, POH(i)} = My{1, POH(i)};
    hul{5, POH(i)} = Mt{1, POH(i)};
end

[KK, TT, I, DEL, fcnc] = DIVas(VAL, SS, hul);
DATA = {KK, TT, I, size(I, 1), DEL, fmin};

VAL.time = toc;

% Show iteration stats
if SS.showITS == 1    
    if constraint ~= 0
        fprintf(...
            'Iter: %4i   f_min: %15.10f*    time(s): %10.05f    fn evals: %8i\n',...
            VAL.itctr, fmin(1), VAL.time, VAL.fcount);
    else
        fprintf(...
            'Iter: %4i   f_min: %15.10f    time(s): %10.05f    fn evals: %8i\n',...
            VAL.itctr, fmin(1), VAL.time, VAL.fcount);
    end
end
% Check for stop condition
if SS.TESTflag == 1
    % Calculate error if globalmin known
    if SS.globalMIN ~= 0
        
        VAL.perror = 100*(fmin - SS.globalMIN)/abs(SS.globalMIN);
    else
        VAL.perror = 100*fmin;
    end
    
    if VAL.perror <= SS.TOL
        fprintf('Minima was found with Tolerance: %g\n', SS.TOL);
        VAL.perror = -1;
    end
elseif SS.TESTflag == 2
    % Stop when the target function value is reached
    if fmin <= SS.ftarget
        fprintf('Target value was reached: f_min = %g <= ftarget = %g\n',...
            fmin, SS.ftarget);
        VAL.perror = -1;
    else
        VAL.perror = 10;
    end
else
    VAL.perror = 10;
end
% Have we exceeded the maxits?
if VAL.itctr >= SS.MAXits
    disp('Exceeded max iterations. Increase maxits'); VAL.perror = -1;
end
% Have we exceeded the maxevals?
if VAL.fcount > SS.MAXevals
    disp('Exceeded max fcn evals. Increase maxevals'); VAL.perror = -1;
end
% Have we exceeded max deep?
if SS.MAXdeep <= VAL.count + VAL.n
    disp('Exceeded Max depth. Increse maxdeep'); VAL.perror = -1;
end
if VAL.perror == -1
    labSend(DATA, 2:SS.workers,1);
else
    labSend(DATA, 2:SS.workers,2);
end

% Store History
if SS.G_nargout == 3
    SS.history(VAL.itctr, 1) = VAL.itctr;
    SS.history(VAL.itctr, 2) = VAL.fcount;
    SS.history(VAL.itctr, 3) = fmin(1);
    SS.history(VAL.itctr, 4) = VAL.time;
end

% Update iteration number
VAL.fcount = fcnc;
% Update iteration number
if VAL.perror > SS.TOL
    VAL.itctr = VAL.itctr + 1;
end
%--------------------------------------------------------------------------
return

%--------------------------------------------------------------------------
% Function  : Decision
% Purpose   : Decide which workers whould delete theirs rectnagles
%--------------------------------------------------------------------------
function [KK, TT, I, HH, fnc] = DIVas(VAL, SS, HUL)
%--------------------------------------------------------------------------
K = cell2mat(HUL(5, :));
MSV = cell2mat(HUL(4, :));
Main  = [K; cell2mat(HUL(1, :)); VAL.fcount, zeros(1, size(K, 2) - 1)];

I = flipud(split_scalar((size(Main, 2)), SS.workers));
[HH, KK, II, TT] = deal(cell(1, SS.workers));
I(size(I, 1) + 1:SS.workers) = 0;

for i = 2:size(Main, 2)
    [Main(3, i), VAL.fcount] = deal(VAL.fcount + (VAL.n -...
                                    mod(Main(1, i - 1) - 1, VAL.n))*2);
end
fnc = (VAL.fcount + (VAL.n - mod(Main(1, end) - 1, VAL.n))*2);

% Calculations
for i=1:SS.workers
    II{i} = find(MSV == i);
    HH{i} = K(MSV == i);
    if size(II{i}, 2) ~= 0
        if size(II{i}, 2) < (I(i)+1)
            KK{i} = Main(:, II{i});
        else
            TT{i} = Main(:, II{i}(I(i) + 1:size(II{i}, 2)));
            KK{i} = Main(:, II{i}(1:I(i)));
        end
    end
end
%--------------------------------------------------------------------------
return

%--------------------------------------------------------------------------
% Function  : Find_poh
% Purpose   : Return list of PO hyperrectangles
%--------------------------------------------------------------------------
function final_pos = Find_po(SS, minval, hulls)
% Find all rects on hub
index    = size(hulls, 2);

fc   = cell2mat(hulls(3, :));
szes = cell2mat(hulls(2, :));

% Compute lb and ub for rects on hub
ubound = calc_ubound(fc, hulls, szes, index);
lbound = calc_lbound(fc, hulls, szes, index);

% Find indeces of hull who satisfy
[maybe_po, final_pos] = deal(cell(1, index));
for i = 1:index
    if ~isempty(hulls{1, i})
        maybe_po{i} = find(lbound{i} - ubound{i} <= 0);
    end
end

if minval ~= 0
    for i = 1:index
        if ~isempty(maybe_po{i})
            po = (minval - hulls{3, i}(maybe_po{i}))./abs(minval) +...
                hulls{2, i}(maybe_po{i}).*ubound{i}...
                (maybe_po{i})./abs(minval) >= SS.ep;
            final_pos{i} = hulls{1, i}(po);
        end
    end
else
    for i = 1:index
        if ~isempty(maybe_po{i})
            po = (hulls{3, i}(maybe_po{i})) -...
                (hulls{2, i}(maybe_po{i})).*ubound{i}(maybe_po{i}) <= 0;
            final_pos{i} = hulls{1, i}(po);
        end
    end
end
final_pos = find(~cellfun(@isempty, final_pos));
return

%--------------------------------------------------------------------------
% Function   :  calc_ubound
% Purpose    :  calculate the ubound used in determing potentially
%               optimal hrectangles
%--------------------------------------------------------------------------
function ub = calc_ubound(fc, hull, szes, index)
hull_lengths = szes;
ub           = cell(1, index);

for i = 1:index
    if ~isempty(hull{1, i})
        for j = 1:size(hull{1, i}, 2)
            tmp_rects = find(hull_lengths > hull{2, i}(j));
            if ~isempty(tmp_rects)
                tmp_f    = fc(tmp_rects);
                tmp_szes = szes(tmp_rects);
                tmp_ubs  = (tmp_f - hull{3, i}(j))./...
                    (tmp_szes - hull{2, i}(j));
                ub{i}(j) = min(tmp_ubs);
            else
                ub{i}(j) = 1.976e14;
            end
        end
    end
end
return

%--------------------------------------------------------------------------
% Function   :  calc_lbound
% Purpose    :  calculate the lbound used in determing potentially
%               optimal hrectangles
%--------------------------------------------------------------------------
function lb = calc_lbound(fc, hull, szes, index)
hull_lengths = szes;
lb           = cell(1, index);

for i = 1:index
    if ~isempty(hull{1, i})
        for j = 1:size(hull{1, i}, 2)
            tmp_rects = find(hull_lengths < hull{2, i}(j));
            if ~isempty(tmp_rects)
                tmp_f    = fc(tmp_rects);
                tmp_szes = szes(tmp_rects);
                tmp_ubs  = (hull{3, i}(j) - tmp_f)./...
                    (hull{2, i}(j) - tmp_szes);
                lb{i}(j) = max(tmp_ubs);
            else
                lb{i}(j) = -1.976e14;
            end
        end
    end
end
return

%--------------------------------------------------------------------------
% GETOPTS Returns options values in an options structure
%--------------------------------------------------------------------------
function varargout = getopts(options, varargin)
K = fix(nargin/2);
if nargin/2 == K
    error('fields and default values must come in pairs')
end
if isa(options,'struct')
    optstruct = 1;
else
    optstruct = 0;
end
varargout = cell(K, 1);
k = 0; ii = 1;
for i = 1:K
    if optstruct && isfield(options, varargin{ii})
        assignin('caller', varargin{ii}, options.(varargin{ii}));
        k = k + 1;
    else
        assignin('caller', varargin{ii}, varargin{ii + 1});
    end
    ii = ii + 2;
end
if optstruct && k ~= size(fieldnames(options), 1)
    warning('options variable contains improper fields')
end
return
%--------------------------------------------------------------------------
% END of BLOCK
%--------------------------------------------------------------------------