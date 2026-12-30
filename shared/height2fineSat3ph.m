function s = height2fineSat3ph(sol_ve, Gt, G_fine, varargin)
% HEIGHT2FINESAT3PH - Reconstruct fine-grid saturations from VE heights
%
% SYNOPSIS:
%   s = height2fineSat3ph(sol_ve, Gt, G_fine)
%   s = height2fineSat3ph(sol_ve, Gt, G_fine, 'dz', dz_matrix)
%
% DESCRIPTION:
%   Reconstructs 3-phase saturations on fine grid from height-based VE solution.
%   Phases are stacked vertically (densest at bottom): brine (b), CO2 (c), methane (m).
%
% PARAMETERS:
%   sol_ve  - VE solution structure with fields .hb (brine height from bottom)
%             and .hm (methane height from top). Accepts legacy .hW / .hG as aliases.
%   Gt      - Top surface grid
%   G_fine  - Fine-scale grid
%
% OPTIONAL PARAMETERS:
%   'tolerance' - Numerical tolerance for height calculations (default: 1e-12)
%   'validate'  - Enable input validation (default: true)
%   'debug'     - Enable debug output (default: false)
%   'dz'        - Layer thickness matrix [nz x nxy] (used for debug mass check)
%
% RETURNS:
%   s - [nc x 3] matrix with [Sb, Sc, Sm] where nc = number of fine cells
%       (Sb = brine, Sc = CO2, Sm = methane)

% Parse optional parameters
opt = struct('tolerance', 1e-12, 'validate', true, 'debug', false, 'dz', []);
opt = merge_options(opt, varargin{:});

% Accept legacy field names (.hW / .hG) as aliases for .hb / .hm
if ~isfield(sol_ve, 'hb') && isfield(sol_ve, 'hW'); sol_ve.hb = sol_ve.hW; end
if ~isfield(sol_ve, 'hm') && isfield(sol_ve, 'hG'); sol_ve.hm = sol_ve.hG; end

% Input validation
if opt.validate
    validateInputs(sol_ve, Gt, G_fine);
end

% Extract grid dimensions
nxy = Gt.cells.num;
nc = G_fine.cells.num;
H = Gt.cells.H(:);

% Extract phase heights with bounds checking
hb = max(0, min(sol_ve.hb(:), H));  % Clamp brine height (from bottom)
hm = max(0, min(sol_ve.hm(:), H));  % Clamp methane height (from top)

% Ensure physical consistency: hb + hm <= H
total_height = hb + hm;
if any(total_height > H + opt.tolerance)
    if opt.debug
        fprintf('Warning: Inconsistent heights detected. Max violation: %.2e\n', ...
                max(total_height - H));
    end
    scale_factor = H ./ max(total_height, H);
    hb = hb .* scale_factor;
    hm = hm .* scale_factor;
end

% Pre-allocate output
brine_sat   = zeros(nc, 1);
methane_sat = zeros(nc, 1);

if opt.debug
    tic;
    fprintf('Calculating saturations for %d VE columns, %d fine cells...\n', nxy, nc);
end

% Use MRST's Gt.columns structure for proper cell mapping
% Gt.columns.cells: 1D array of fine cell indices, top-to-bottom in each column
% Gt.columns.z: cumulative depth from top of column to bottom of each cell
% Gt.columns.dz: thickness of each cell
% Gt.cells.columnPos: start/end indices into columns arrays for each VE cell

if isfield(Gt, 'columns') && isfield(Gt.columns, 'z')
    col_z = Gt.columns.z(:);
    col_cells = Gt.columns.cells(:);
    col_pos = Gt.cells.columnPos;

    % Handle dz which may be [nc x 1] vector or [nz x nxy] matrix
    if isfield(Gt.columns, 'dz')
        dz_raw = Gt.columns.dz;
        if isvector(dz_raw)
            col_dz = dz_raw(:);
        else
            [~, nxy_dz] = size(dz_raw);
            col_dz = zeros(numel(col_cells), 1);
            for col = 1:nxy_dz
                start_idx = col_pos(col);
                end_idx = col_pos(col+1) - 1;
                num_cells = end_idx - start_idx + 1;
                col_dz(start_idx:end_idx) = dz_raw(1:num_cells, col);
            end
        end
    else
        col_dz = zeros(numel(col_cells), 1);
        for col = 1:nxy
            start_idx = col_pos(col);
            end_idx = col_pos(col+1) - 1;
            col_dz(start_idx) = col_z(start_idx);
            for j = start_idx+1:end_idx
                col_dz(j) = col_z(j) - col_z(j-1);
            end
        end
    end

    % For each VE column
    for i = 1:nxy
        start_idx = col_pos(i);
        end_idx = col_pos(i+1) - 1;

        col_H  = H(i);
        col_hb = hb(i);
        col_hm = hm(i);

        % Phase distribution (heights measured from their respective boundaries):
        % - Methane occupies: depth 0 to hm (from top)
        % - Brine occupies:   height 0 to hb (from bottom), i.e., depth (H-hb) to H
        % - CO2 occupies:     depth hm to (H-hb)

        for j = start_idx:end_idx
            fine_cell = col_cells(j);
            cell_dz = col_dz(j);
            cell_z_bottom = col_z(j);              % Depth from top to bottom of cell
            cell_z_top = cell_z_bottom - cell_dz;   % Depth from top to top of cell

            % Methane saturation: methane fills from top, depth 0 to hm
            if cell_z_bottom <= col_hm
                methane_sat(fine_cell) = 1;
            elseif cell_z_top >= col_hm
                methane_sat(fine_cell) = 0;
            else
                methane_sat(fine_cell) = (col_hm - cell_z_top) / cell_dz;
            end

            % Brine saturation: brine fills from bottom, depth (H-hb) to H
            brine_top_depth = col_H - col_hb;
            if cell_z_top >= brine_top_depth
                brine_sat(fine_cell) = 1;
            elseif cell_z_bottom <= brine_top_depth
                brine_sat(fine_cell) = 0;
            else
                brine_sat(fine_cell) = (cell_z_bottom - brine_top_depth) / cell_dz;
            end
        end
    end
else
    % Fallback: use Cartesian grid assumptions
    warning('Gt.columns.z not available - using Cartesian fallback');

    nz = G_fine.cartDims(3);
    dz_per_col = H ./ nz;

    for col = 1:nxy
        col_H  = H(col);
        col_hb = hb(col);
        col_hm = hm(col);
        dz = dz_per_col(col);

        for layer = 1:nz
            % MRST Cartesian ordering: cell_idx = (layer-1)*nxy + col
            cell_idx = (layer-1)*nxy + col;

            cell_z_top = (layer-1) * dz;
            cell_z_bottom = layer * dz;

            % Methane saturation
            if cell_z_bottom <= col_hm
                methane_sat(cell_idx) = 1;
            elseif cell_z_top >= col_hm
                methane_sat(cell_idx) = 0;
            else
                methane_sat(cell_idx) = (col_hm - cell_z_top) / dz;
            end

            % Brine saturation
            brine_top_depth = col_H - col_hb;
            if cell_z_top >= brine_top_depth
                brine_sat(cell_idx) = 1;
            elseif cell_z_bottom <= brine_top_depth
                brine_sat(cell_idx) = 0;
            else
                brine_sat(cell_idx) = (cell_z_bottom - brine_top_depth) / dz;
            end
        end
    end
end

% Ensure physical constraints: Sb + Sm <= 1
total_sat = brine_sat + methane_sat;
violation = total_sat > 1 + opt.tolerance;
if any(violation)
    if opt.debug
        fprintf('Warning: Saturation sum > 1 detected. Max violation: %.2e\n', ...
                max(total_sat - 1));
    end
    scale = min(1, 1 ./ total_sat);
    brine_sat   = brine_sat   .* scale;
    methane_sat = methane_sat .* scale;
end

% Assemble output: [Sb, Sc, Sm]  (brine, CO2, methane)
co2_sat = max(0, 1 - brine_sat - methane_sat);
s = [brine_sat, co2_sat, methane_sat];

if opt.debug
    elapsed = toc;
    fprintf('Saturation calculation completed in %.3f seconds\n', elapsed);
    fprintf('Brine   saturation range: [%.3f, %.3f]\n', min(brine_sat),   max(brine_sat));
    fprintf('CO2     saturation range: [%.3f, %.3f]\n', min(co2_sat),     max(co2_sat));
    fprintf('Methane saturation range: [%.3f, %.3f]\n', min(methane_sat), max(methane_sat));
end

end

function validateInputs(sol_ve, Gt, G_fine)
    assert(isstruct(sol_ve), 'sol_ve must be a structure');
    assert(isfield(sol_ve, 'hb'), 'sol_ve must have field hb (brine height)');
    assert(isfield(sol_ve, 'hm'), 'sol_ve must have field hm (methane height)');

    assert(isstruct(Gt), 'Gt must be a valid top surface grid structure');
    assert(isstruct(G_fine), 'G_fine must be a valid fine grid structure');
    assert(isfield(Gt, 'cells'), 'Gt must have cells field');
    assert(isfield(Gt.cells, 'H'), 'Gt.cells must have H field (heights)');

    nxy = Gt.cells.num;
    assert(length(sol_ve.hb) == nxy, 'sol_ve.hb length must match Gt.cells.num');
    assert(length(sol_ve.hm) == nxy, 'sol_ve.hm length must match Gt.cells.num');
    assert(length(Gt.cells.H) == nxy, 'Gt.cells.H length must match Gt.cells.num');

    assert(all(sol_ve.hb >= 0), 'Brine heights must be non-negative');
    assert(all(sol_ve.hm >= 0), 'Methane heights must be non-negative');
    assert(all(Gt.cells.H > 0), 'Cell heights must be positive');
    assert(all(isfinite(sol_ve.hb)), 'Brine heights must be finite');
    assert(all(isfinite(sol_ve.hm)), 'Methane heights must be finite');
    assert(all(isfinite(Gt.cells.H)), 'Cell heights must be finite');
end
