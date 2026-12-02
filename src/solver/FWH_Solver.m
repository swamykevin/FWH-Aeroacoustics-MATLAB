function FWH_Solver(caseName)
%FWH_SOLVER Serial MATLAB port of the OpenCFD-FWH surface solver.
%
%   FWH_SOLVER(CASENAME) processes 'monopole', 'dipole', or 'quadrupole'.
%   The corresponding data generator must be run first.
%
%   This solver is derived from the OpenCFD-FWH Fortran 90 implementation:
%     Keli Zhang, Changping Yu, Peiqing Liu, and Xinliang Li,
%     "An MPI-OpenMP mixing parallel open source FW-H code for
%     aeroacoustics calculation," arXiv:2312.16263, 2023.
%     https://github.com/Z-K-L/OpenCFD-FWH (MIT License)
%
%   MATLAB port: Swamy Kevin Savio, 2025-2026. This port is serial and does
%   not reproduce the upstream MPI/OpenMP implementation. See NOTICE,
%   LICENSE, and CITATION.cff for complete attribution.

    if nargin < 1
        caseName = 'monopole';
    end
    caseName = validatestring(lower(char(caseName)), ...
        {'monopole', 'dipole', 'quadrupole'});

    close all;
    format compact;
    t_start = tic;

    %% ---- 1a. Project path ----------------------------------------------
    cfg = fwh_case_config(caseName);
    projectDir = cfg.projectDir;
    resultDir = fullfile(projectDir, 'FWH_result');
    assert(isfolder(projectDir), ...
        'Project data not found: %s. Run %sData first.', ...
        projectDir, [upper(caseName(1)) caseName(2:end)]);

%% ---- 1b. Read parameters -----------------------------------------------
params = fwh_read_parameter(projectDir);

fprintf('-------------------------------------------------------------\n');
fprintf(' Ma, AoA, delta_t       = %.4f, %.2f, %.8f\n', ...
        params.Ma, params.AoA, params.delta_t);
fprintf(' NUM_Obs, NUM_Frame, NUM_THREADS = %d, %d, %d\n', ...
        params.NUM_Obs, params.NUM_Frame, params.NUM_THREADS);
fprintf('-------------------------------------------------------------\n');

%% ---- 2. Read geometry --------------------------------------------------
fprintf('read FWH_Surface_Geo.dat...\n');
fid = fopen(fullfile(projectDir,'FWH_Surface_Geo.dat'),'r');
if fid == -1, error('Cannot open FWH_Surface_Geo.dat'); end

header_line = fgetl(fid);
if ~ischar(header_line) || isempty(regexp(header_line,...
                '^\s*variables\s*=', 'once', 'ignorecase'))
    frewind(fid);
end

NUM_Face = fscanf(fid, '%d', 1);
params.NUM_Face = NUM_Face;

NI = zeros(NUM_Face,1);  NJ = zeros(NUM_Face,1);  NK = zeros(NUM_Face,1);
for m = 1:NUM_Face
    tmp = fscanf(fid, '%d', 3);
    NI(m) = tmp(1);  NJ(m) = tmp(2);  NK(m) = tmp(3);
end

% Initialise Face struct array
    Face = repmat(struct( ...
    'nx',0,'ny',0,'nz',0, ...
    'x',[],'y',[],'z',[], ...
    'dS',[],'n1',[],'n2',[],'n3',[], ...
    'R',[],'r1',[],'r2',[],'r3',[], ...
    'd',[],'u',[],'v',[],'w',[],'p',[], ...
    'Qn',[],'Lm',[],'Lr',[], ...
    'pp_ret',[],'t_obs',[],'pp_interp',[]),NUM_Face,1);

for m = 1:NUM_Face
    nx = NI(m);  ny = NJ(m);  nz = NK(m);
    Face(m).nx = nx;  Face(m).ny = ny;  Face(m).nz = nz;

    % Read all geometry for this face in one shot
    % Upstream Fortran loop order: k-outer, j-mid, i-inner (i is fastest)
    % fscanf fills fastest-first  =>  reshape to [nx,ny,nz] is correct
    n_pts = nx*ny*nz;
    raw = fscanf(fid, '%lf', [7, n_pts]);   % 7 cols: x y z n1 n2 n3 dS
    Face(m).x  = reshape(raw(1,:), nx, ny, nz);
    Face(m).y  = reshape(raw(2,:), nx, ny, nz);
    Face(m).z  = reshape(raw(3,:), nx, ny, nz);
    Face(m).n1 = reshape(raw(4,:), nx, ny, nz);
    Face(m).n2 = reshape(raw(5,:), nx, ny, nz);
    Face(m).n3 = reshape(raw(6,:), nx, ny, nz);
    Face(m).dS = reshape(raw(7,:), nx, ny, nz);

    % Pre-allocate flow arrays  [nx, ny, nz, NUM_Frame]
    Face(m).d = zeros(nx, ny, nz, params.NUM_Frame);
    Face(m).u = zeros(nx, ny, nz, params.NUM_Frame);
    Face(m).v = zeros(nx, ny, nz, params.NUM_Frame);
    Face(m).w = zeros(nx, ny, nz, params.NUM_Frame);
    Face(m).p = zeros(nx, ny, nz, params.NUM_Frame);

    % Distance arrays
    Face(m).R  = zeros(nx, ny, nz);
    Face(m).r1 = zeros(nx, ny, nz);
    Face(m).r2 = zeros(nx, ny, nz);
    Face(m).r3 = zeros(nx, ny, nz);
end
fclose(fid);

Total_Faces = sum(NI.*NJ.*NK);
fprintf('Total_Faces = %d\n', Total_Faces);

%% ---- 3. Read observer locations ----------------------------------------
fprintf('read Observers.dat...\n');
raw_txt = fileread(fullfile(projectDir,'Observers.dat'));
obs_raw = sscanf(raw_txt, '%lf');
obs_raw = reshape(obs_raw, 3, params.NUM_Obs);
Obs_x = obs_raw(1,:)';
Obs_y = obs_raw(2,:)';
Obs_z = obs_raw(3,:)';
fprintf('read Observers.dat ok\n');

%% ---- 4. Read flow snapshot files ---------------------------------------
frame_idx = 0;
for step = params.Kstep_start : params.delta_step : params.Kstep_end
    frame_idx = frame_idx + 1;
    fname = fullfile(projectDir, sprintf('FWH-%08d.dat', step));
    fprintf('Reading %s\n', fname);

    if params.FWH_data_Format == 0
        fid = fopen(fname, 'rb');
        if fid == -1, error('Cannot open %s', fname); end
        for m = 1:NUM_Face
            nx = Face(m).nx; ny = Face(m).ny; nz = Face(m).nz;
            n_pts = nx*ny*nz;
            % Upstream Fortran writes d, u, v, w, p interleaved per point
            raw = fread(fid, [5, n_pts], 'double');
            Face(m).d(:,:,:,frame_idx) = reshape(raw(1,:), nx, ny, nz);
            Face(m).u(:,:,:,frame_idx) = reshape(raw(2,:), nx, ny, nz);
            Face(m).v(:,:,:,frame_idx) = reshape(raw(3,:), nx, ny, nz);
            Face(m).w(:,:,:,frame_idx) = reshape(raw(4,:), nx, ny, nz);
            Face(m).p(:,:,:,frame_idx) = reshape(raw(5,:), nx, ny, nz);
        end
        fclose(fid);
    else
        raw_txt = fileread(fname);
        all_vals = sscanf(raw_txt, '%lf');
        pos = 0;
        for m = 1:NUM_Face
            nx = Face(m).nx; ny = Face(m).ny; nz = Face(m).nz;
            n_pts = nx*ny*nz;
            n_vals = 5*n_pts;
            if pos + n_vals > numel(all_vals)
    error('%s: not enough data for face %d (need %d more values, have %d).', ...
                      fname, m, n_vals, numel(all_vals)-pos);
            end
            raw = reshape(all_vals(pos+1 : pos+n_vals), 5, n_pts);
            pos = pos + n_vals;

            Face(m).d(:,:,:,frame_idx) = reshape(raw(1,:), nx, ny, nz);
            Face(m).u(:,:,:,frame_idx) = reshape(raw(2,:), nx, ny, nz);
            Face(m).v(:,:,:,frame_idx) = reshape(raw(3,:), nx, ny, nz);
            Face(m).w(:,:,:,frame_idx) = reshape(raw(4,:), nx, ny, nz);
            Face(m).p(:,:,:,frame_idx) = reshape(raw(5,:), nx, ny, nz);
        end
    end
end

%% ---- 5. Create output directory ----------------------------------------
if ~exist(resultDir,'dir'), mkdir(resultDir);end

%% ---- 6. Observer loop --------------------------------------------------
for obs = 1:params.NUM_Obs
    fprintf('Processing Observer: %d\n', obs);

    %% -- 6a. compute_R ---------------------------------------------------
    Face = fwh_compute_R(Face, params, obs, Obs_x, Obs_y, Obs_z);
    fprintf('Compute R OK\n');

    %% -- 6b. compute_Noise -----------------------------------------------
    Face = fwh_compute_Noise(Face, params);
    fprintf('Compute Noise OK\n');

    %% -- 6c. compute_ObserverTime ----------------------------------------
    [Face, t_interp] = fwh_compute_ObserverTime(Face, params);
    fprintf('Compute Observer Time OK\n');

    %% -- 6d. Interp_PressureSignal ---------------------------------------
    Face = fwh_Interp_PressureSignal(Face, params, t_interp);
    fprintf('Interp Pressure Signal OK\n');

    %% -- 6e. Integrate_Sources -------------------------------------------
    [pp, Face] = fwh_Integrate_Sources(Face, params);
    fprintf('Integrate Sources OK, write pressure signals ...\n');

    %% -- 6f. Write output ------------------------------------------------
    out_fname = fullfile(resultDir, sprintf('p_observer-%03d.log', obs));
    fid = fopen(out_fname, 'w');
    if fid == -1, error('Cannot open output file: %s', out_fname); end
    for frame = 1:params.NUM_Frame
        fprintf(fid, '%30.16e  %30.16e\n', ...
            t_interp(frame), pp(frame));
    end
    fclose(fid);
    fprintf('Done writing %s\n', out_fname);
end

elapsed = toc(t_start);
fprintf('Run time: %f seconds\n', elapsed);

end


%% =========================================================================
%%  LOCAL HELPER FUNCTIONS
%% =========================================================================

% -------------------------------------------------------------------------
function params = fwh_read_parameter(projectDir)

    fid = fopen(fullfile(projectDir,'control.fwh'),'r');
    if fid == -1, error('Cannot open control.fwh'); end

    keyvals = struct();
    while true
        line = fgetl(fid);
        if ~ischar(line), break; end          % EOF

        % Strip comments
        line = regexprep(line, '[%#!].*', '');
        line = strtrim(line);
        if isempty(line), continue; end

        % Skip namelist markers ($control_FWH, $end, &control_FWH, /, etc.)
        if ~isempty(regexp(line, '^[\$&/]', 'once'))
            continue;
        end

        % Expect "key = value"
        % (value may have trailing inline comment already stripped)
        eq = strfind(line, '=');
        if isempty(eq), continue; end
        key = strtrim(line(1:eq(1)-1));
        val = strtrim(line(eq(1)+1:end));

        keyvals.(lower(key)) = str2double(val);
    end
    fclose(fid);

    req = {'ma','aoa','delta_t','num_obs','kstep_start','kstep_end', ...
           'delta_step','num_threads','fwh_data_format'};
    for c = 1:numel(req)
        if ~isfield(keyvals, req{c}) || isnan(keyvals.(req{c}))
            error('control.fwh: missing or unparsable value for "%s".', req{c});
        end
    end

    params.Ma              = keyvals.ma;
    params.AoA             = keyvals.aoa * pi / 180.0;   % degrees -> radians
    params.delta_t         = keyvals.delta_t;
    params.NUM_Obs         = round(keyvals.num_obs);
    params.Kstep_start     = round(keyvals.kstep_start);
    params.Kstep_end       = round(keyvals.kstep_end);
    params.delta_step      = round(keyvals.delta_step);
    params.NUM_THREADS     = round(keyvals.num_threads);
    params.FWH_data_Format = round(keyvals.fwh_data_format);

    params.NUM_Frame = (params.Kstep_end - params.Kstep_start)...
                        / params.delta_step + 1;

end

% -------------------------------------------------------------------------
function Face = fwh_compute_R(Face, params, obs, Obs_x, Obs_y, Obs_z)
% Mach-corrected distance R and unit-direction vector (r1,r2,r3)
% from each surface point to observer #obs.
% -------------------------------------------------------------------------
    Ma    = params.Ma;
    AoA   = params.AoA;
    beta2 = 1.0 - Ma^2;
    cosA  = cos(AoA);   sinA = sin(AoA);

    ox = Obs_x(obs);  oy = Obs_y(obs);  oz = Obs_z(obs);
    fprintf('Obs_x Obs_y Obs_z: %f %f %f\n', ox, oy, oz);

    for m = 1:params.NUM_Face
        d1_o = ox - Face(m).x;
        d2_o = oy - Face(m).y;
        d3_o = oz - Face(m).z;

        % Rotate into free-stream aligned frame
        d1 =  d1_o*cosA + d2_o*sinA;
        d2 = -d1_o*sinA + d2_o*cosA;
        d3 =  d3_o;

        R_s = sqrt( d1.^2 + beta2*(d2.^2 + d3.^2) );   % R*

        R_ijk = (-Ma*d1 + R_s) / beta2;

        r1 = (-Ma*R_s + d1) ./ (beta2 .* R_ijk);
        r2 =  d2 ./ R_ijk;
        r3 =  d3 ./ R_ijk;

        % Rotate back by -AoA
        Face(m).R  = R_ijk;
        Face(m).r1 =  r1*cos(-AoA) + r2*sin(-AoA);
        Face(m).r2 = -r1*sin(-AoA) + r2*cos(-AoA);
        Face(m).r3 =  r3;
    end
end


% -------------------------------------------------------------------------
function Face = fwh_compute_Noise(Face, params)
% Compute the combined thickness-plus-loading retarded-time pressure
% contribution for every surface point and time frame.
% The thickness and loading terms are evaluated internally, but only their
% sum is retained because the solver output requires total pressure only.
% -------------------------------------------------------------------------
    Ma   = params.Ma;
    AoA  = params.AoA;
    dt   = params.delta_t;
    NF   = params.NUM_Frame;

    M1 = -Ma * cos(AoA);
    M2 = -Ma * sin(AoA);

    if abs(Ma)<eps
        error('Ma must be non-zero.');
    end

    for m = 1:params.NUM_Face
        nx = Face(m).nx;  ny = Face(m).ny;  nz = Face(m).nz;

        % ---- Broadcast 3-D geometry arrays to 4-D [nx,ny,nz,NF] --------
        n1_4 = repmat(Face(m).n1, [1,1,1,NF]);
        n2_4 = repmat(Face(m).n2, [1,1,1,NF]);
        n3_4 = repmat(Face(m).n3, [1,1,1,NF]);
        r1_4 = repmat(Face(m).r1, [1,1,1,NF]);
        r2_4 = repmat(Face(m).r2, [1,1,1,NF]);
        R_4  = repmat(Face(m).R,  [1,1,1,NF]);
        dS_4 = repmat(Face(m).dS, [1,1,1,NF]);

        d = Face(m).d;  u = Face(m).u;
        v = Face(m).v;  w = Face(m).w;  p = Face(m).p;

        % ---- Source terms -----------------------------------------------
        vel_n = u.*n1_4 + v.*n2_4 + w.*n3_4;

        L1 = p.*n1_4 + d.*(u - cos(AoA)) .* vel_n;
        L2 = p.*n2_4 + d.*(v - sin(AoA)) .* vel_n;
        L3 = p.*n3_4 + d.*w              .* vel_n;

        Lm = L1*M1 + L2*M2;
        Qn = -(cos(AoA)*n1_4 + sin(AoA)*n2_4) + d.*vel_n;
        Lr = L1.*r1_4 + L2.*r2_4 + L3.*repmat(Face(m).r3,[1,1,1,NF]);

    % ---- Time derivatives (dim 4) -----------------------------------
    Qn_dot = zeros(nx,ny,nz,NF);
    Lr_dot = zeros(nx,ny,nz,NF);

    % Interior: 2nd-order central
    Qn_dot(:,:,:,2:NF-1) = (Qn(:,:,:,3:NF) - Qn(:,:,:,1:NF-2)) / (2*dt);
    Lr_dot(:,:,:,2:NF-1) = (Lr(:,:,:,3:NF) - Lr(:,:,:,1:NF-2)) / (2*dt);

    % frame 1: 2nd-order forward
    Qn_dot(:,:,:,1) = (-Qn(:,:,:,3) + 4*Qn(:,:,:,2) - 3*Qn(:,:,:,1)) / (2*dt);
    Lr_dot(:,:,:,1) = (-Lr(:,:,:,3) + 4*Lr(:,:,:,2) - 3*Lr(:,:,:,1)) / (2*dt);

    % frame NF: 2nd-order backward
    Qn_dot(:,:,:,NF) = ( 3*Qn(:,:,:,NF) - 4*Qn(:,:,:,NF-1) + Qn(:,:,:,NF-2)) / (2*dt);
    Lr_dot(:,:,:,NF) = ( 3*Lr(:,:,:,NF) - 4*Lr(:,:,:,NF-1) + Lr(:,:,:,NF-2)) / (2*dt);

        % ---- Ffowcs-Williams & Hawkings formulation ---------------------
        MR            = M1*r1_4 + M2*r2_4;
        one_minus_MR  = 1.0 - MR;

        % Start with the thickness contribution, then add the loading
        % contribution directly. No separate pressure histories are kept.
        P_total = Qn_dot ./ (R_4 .* one_minus_MR.^2) + ...
                  Qn .* (1/Ma) .* (MR - Ma^2) ./ ...
                  (R_4.^2 .* one_minus_MR.^3);

        P_total = P_total + ...
                  Lr_dot * Ma ./ (R_4 .* one_minus_MR.^2) + ...
                  (Lr - Lm) ./ (R_4.^2 .* one_minus_MR.^2) + ...
                  Lr .* (MR - Ma^2) ./ ...
                  (R_4.^2 .* one_minus_MR.^3);

        Face(m).pp_ret = P_total .* dS_4 / (4*pi);
    end
end


% -------------------------------------------------------------------------
function [Face, t_interp] = fwh_compute_ObserverTime(Face, params)
% Compute retarded observer time t_obs[i,j,k,frame] = frame*dt + R/c0
% and the uniform interpolation grid t_interp.
% -------------------------------------------------------------------------
    Ma  = params.Ma;
    dt  = params.delta_t;
    NF  = params.NUM_Frame;

    r_min_F = zeros(params.NUM_Face,1);
    r_max_F = zeros(params.NUM_Face,1);
    for m = 1:params.NUM_Face
        r_min_F(m) = min(Face(m).R(:));
        r_max_F(m) = max(Face(m).R(:));
    end
    r_min = min(r_min_F);
    r_max = max(r_max_F);

    % Build frame-index broadcast vector [1,1,1,NF]
    frame_vec = reshape(0:NF-1, [1,1,1,NF]);

    for m = 1:params.NUM_Face
        R_4 = repmat(Face(m).R, [1,1,1,NF]);
        % t_obs = frame_index * dt + R * Ma    (c0 = 1/Ma)
        Face(m).t_obs = bsxfun(@plus, frame_vec * dt, R_4 * Ma);
    end

    t_interp_start = r_max * Ma;
    t_interp_end   = dt*(NF-1) + r_min*Ma;
    t_interp = linspace(t_interp_start, t_interp_end, NF)';
end


% -------------------------------------------------------------------------
function Face = fwh_Interp_PressureSignal(Face, params, t_interp)
% Cubic-spline interpolation of total pp_ret onto the uniform t_interp grid.
% -------------------------------------------------------------------------
    NF = params.NUM_Frame;

    for m = 1:params.NUM_Face
        nx = Face(m).nx;  ny = Face(m).ny;  nz = Face(m).nz;

        pp_interp = zeros(nx,ny,nz,NF);

        for k = 1:nz
            for j = 1:ny
                for i = 1:nx
                    xa  = squeeze(Face(m).t_obs(i,j,k,:));
                    pp_interp(i,j,k,:) = fwh_interp1d_Cubic( ...
                        xa, squeeze(Face(m).pp_ret(i,j,k,:)), t_interp);
                end
            end
        end

        Face(m).pp_interp = pp_interp;

        % Free large temporary arrays
        Face(m).t_obs  = [];
        Face(m).pp_ret = [];

        fprintf('Done Interp Pressure Signal at Face: %d\n', m);
    end
end


% -------------------------------------------------------------------------
function [pp, Face] = fwh_Integrate_Sources(Face, params)
% Sum the interpolated total pressure over all surface points.
% -------------------------------------------------------------------------
    NF   = params.NUM_Frame;
    pp = zeros(NF,1);

    for m = 1:params.NUM_Face
        % Sum over spatial dims 1-3, keep frame dim 4  => [NF x 1]
        pp = pp + reshape( ...
            squeeze(sum(sum(sum(Face(m).pp_interp,1),2),3)), [NF,1]);

        Face(m).pp_interp = [];
    end
end


% -------------------------------------------------------------------------
function y = fwh_interp1d_Cubic(xa, ya, x)
% Natural cubic-spline interpolation.
% xa, ya : source knots [N x 1]
% x      : query points [M x 1]
% y      : interpolated values [M x 1]
% Mirrors the upstream Fortran interp1d_Cubic/spline procedure.
% -------------------------------------------------------------------------
    y2 = fwh_spline(xa, ya);
    n  = length(xa);
    M  = length(x);
    y  = zeros(M,1);

    for i = 1:M
        % Binary search
        klo = 1;  khi = n;
        while khi - klo > 1
            k = floor((khi + klo) / 2);
            if xa(k) > x(i),  khi = k;
            else,              klo = k;
            end
        end
        h = xa(khi) - xa(klo);
        if h<=eps
            y(i)=ya(klo);
            continue
        end
        a = (xa(khi) - x(i)) / h;
        b = (x(i)    - xa(klo)) / h;
        y(i) = a*ya(klo) + b*ya(khi) + ...
               ((a^3 - a)*y2(klo) + (b^3 - b)*y2(khi)) * h^2 / 6.0;
    end
end


% -------------------------------------------------------------------------
function y2 = fwh_spline(x, y)
% Compute natural cubic spline second derivatives.
% Mirrors the upstream Fortran spline() procedure (natural end conditions).
% -------------------------------------------------------------------------
    n  = length(x);
    y2 = zeros(n,1);
    u  = zeros(n,1);

    for i = 2:n-1
        sig   = (x(i)-x(i-1)) / (x(i+1)-x(i-1));
        p     = sig*y2(i-1) + 2.0;
        y2(i) = (sig - 1.0) / p;
        u(i)  = (6.0 * ((y(i+1)-y(i))/(x(i+1)-x(i)) - ...
                         (y(i)-y(i-1))/(x(i)-x(i-1))) / ...
                 (x(i+1)-x(i-1)) - sig*u(i-1)) / p;
    end

    % Natural BC at upper end
    y2(n) = (0.0 - 0.0*u(n-1)) / (0.0*y2(n-1) + 1.0);   % = 0

    for k = n-1:-1:1
        y2(k) = y2(k)*y2(k+1) + u(k);
    end
end
