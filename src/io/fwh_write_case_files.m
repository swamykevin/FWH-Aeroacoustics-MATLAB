function fwh_write_case_files(cfg, t, X1, X2, X3, u, v, w, p, rho, outDir)
%FWH_WRITE_CASE_FILES Write a complete OpenCFD-FWH-compatible dataset.
%
%   This shared writer removes the duplicated I/O blocks from the three
%   source generators. Data remain nondimensionalised exactly as required
%   by the upstream OpenCFD-FWH interface.

    if ~isfolder(outDir)
        mkdir(outDir);
    end

    expectedSize = [cfg.nTheta, cfg.nPhi, cfg.nTime];
    assert(isequal(size(p), expectedSize), ...
        'Pressure array must have size [%d %d %d].', ...
        expectedSize(1), expectedSize(2), expectedSize(3));

    write_metadata(cfg, outDir);
    write_observers(cfg, outDir);
    write_control(cfg, t, outDir);
    write_surface_geometry(cfg, X1, X2, X3, outDir);
    write_snapshots(cfg, u, v, w, p, rho, outDir);
end

function write_metadata(cfg, outDir)
    filename = fullfile(outDir, 'matlab.control');
    fid = open_checked(filename);
    cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>

    values = [cfg.c0; cfg.M0; cfg.rho0; cfg.AoADeg; cfg.amplitude; ...
              cfg.frequency; cfg.nTime; cfg.rFwh; cfg.rObs; cfg.nObs; ...
              cfg.duration];
    fprintf(fid, '%.16g\n', values);
end

function write_observers(cfg, outDir)
    filename = fullfile(outDir, 'Observers.dat');
    fid = open_checked(filename);
    cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>

    phiObs = linspace(2*pi/cfg.nObs, 2*pi, cfg.nObs);
    for j = 1:cfg.nObs
        fprintf(fid, '%25.16E%25.16E%25.16E\n', ...
            cfg.rObs*cos(phiObs(j)), cfg.rObs*sin(phiObs(j)), 0.0);
    end
end

function write_control(cfg, t, outDir)
    filename = fullfile(outDir, 'control.fwh');
    fid = open_checked(filename);
    cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>

    dtConvective = (t(2)-t(1))*cfg.U0/cfg.lengthScale;
    fprintf(fid, '$control_FWH\n');
    fprintf(fid, '  Ma=%.16g\n', cfg.M0);
    fprintf(fid, '  AoA=%.16g\n', cfg.AoADeg);
    fprintf(fid, '  delta_t=%.16g\n', dtConvective);
    fprintf(fid, '  Num_Obs=%d\n', cfg.nObs);
    fprintf(fid, '  Kstep_start=1\n');
    fprintf(fid, '  Kstep_end=%d\n', cfg.nTime);
    fprintf(fid, '  delta_step=1\n');
    fprintf(fid, '  NUM_THREADS=%d\n', cfg.nThreads);
    fprintf(fid, '  FWH_data_Format=1\n');
    fprintf(fid, '$end\n');
end

function write_surface_geometry(cfg, X1, X2, X3, outDir)
    theta = linspace(pi/(2*cfg.nTheta), ...
                     pi-pi/(2*cfg.nTheta), cfg.nTheta);
    phi = linspace(pi/cfg.nPhi, 2*pi-pi/cfg.nPhi, cfg.nPhi);
    [~, THETA] = meshgrid(phi, theta);
    dtheta = theta(2)-theta(1);
    dphi   = phi(2)-phi(1);
    dS = cfg.rFwh^2*sin(THETA)*dtheta*dphi;

    exactArea = 4*pi*cfg.rFwh^2;
    relativeAreaError = abs(sum(dS(:))-exactArea)/exactArea;
    fprintf('Surface quadrature relative area error: %.3e\n', ...
        relativeAreaError);

    filename = fullfile(outDir, 'FWH_Surface_Geo.dat');
    fid = open_checked(filename);
    cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>

    fprintf(fid, ' variables=x,y,z,n1,n2,n3,dS\n');
    fprintf(fid, '   1\n');
    fprintf(fid, '   %d %d 1\n', cfg.nTheta, cfg.nPhi);
    for ii = 1:cfg.nTheta
        for jj = 1:cfg.nPhi
            fprintf(fid, ...
                '%25.16E%25.16E%25.16E%25.16E%25.16E%25.16E%25.16E\n', ...
                X1(ii,jj), X2(ii,jj), X3(ii,jj), ...
                X1(ii,jj)/cfg.rFwh, X2(ii,jj)/cfg.rFwh, ...
                X3(ii,jj)/cfg.rFwh, dS(ii,jj));
        end
    end
end

function write_snapshots(cfg, u, v, w, p, rho, outDir)
    oldFiles = dir(fullfile(outDir, 'FWH-*.dat'));
    for k = 1:numel(oldFiles)
        delete(fullfile(oldFiles(k).folder, oldFiles(k).name));
    end

    for k = 1:cfg.nTime
        filename = fullfile(outDir, sprintf('FWH-%08d.dat', k));
        fid = open_checked(filename);
        cleanup = onCleanup(@() fclose(fid));

        for ii = 1:cfg.nTheta
            for jj = 1:cfg.nPhi
                fprintf(fid, '%25.16E%25.16E%25.16E%25.16E%25.16E\n', ...
                    1 + rho(ii,jj,k)/cfg.rho0, ...
                    (u(ii,jj,k)+cfg.U0*cos(cfg.AoA))/cfg.U0, ...
                    (v(ii,jj,k)+cfg.U0*sin(cfg.AoA))/cfg.U0, ...
                    w(ii,jj,k)/cfg.U0, ...
                    p(ii,jj,k)/(cfg.rho0*cfg.U0^2));
            end
        end
        clear cleanup

        if mod(k, 100) == 0 || k == cfg.nTime
            fprintf('Wrote %d/%d FW-H snapshots.\n', k, cfg.nTime);
        end
    end
end

function fid = open_checked(filename)
    fid = fopen(filename, 'w');
    assert(fid ~= -1, 'Cannot create output file: %s', filename);
end
