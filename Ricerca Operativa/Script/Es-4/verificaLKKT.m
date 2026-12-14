function info = verificaLKKT(f, arg2, arg3, arg4)
    % Verifica completa delle condizioni LKKT (1° e 2° ordine) in un punto x0.
    %
    % Modalità d'uso supportate:
    %   1) Vincoli lineari Ax <= b (retrocompatibile):
    %        info = verificaLKKT(f, A, b, x0)
    %   2) Vincoli generali g(x) <= 0, h(x) = 0:
    %        info = verificaLKKT(f, g, h, x0)     % h può essere []
    %        info = verificaLKKT(f, g, x0)        % solo g <= 0
    %   3) Problema non vincolato:
    %        info = verificaLKKT(f, x0)

    % --- Parsing degli argomenti ---
    if nargin == 2
        x0 = arg2;
        mode = 'nonlinear';
        g_in = sym([]);
        h_in = sym([]);
    elseif nargin == 3
        x0 = arg3;
        mode = 'nonlinear';
        g_in = arg2;
        h_in = sym([]);
    elseif nargin == 4
        x0 = arg4;
        n_tmp = length(x0(:));
        syX_tmp = sym('x', [n_tmp, 1]);
        is_mat_A = ~isempty(arg2) && (isnumeric(arg2) || (isa(arg2, 'sym') && ~any(has(arg2, syX_tmp), 'all'))) && size(arg2, 2) == n_tmp;
        is_vec_b = ~isempty(arg3) && (isnumeric(arg3) || (isa(arg3, 'sym') && ~any(has(arg3, syX_tmp), 'all'))) && isvector(arg3) && size(arg2, 1) == length(arg3);
        if is_mat_A && is_vec_b
            mode = 'linear';
            A_in = arg2;
            b_in = arg3(:);
        else
            mode = 'nonlinear';
            g_in = arg2;
            h_in = arg3;
        end
    else
        error('Uso: verificaLKKT(f, A, b, x0) oppure verificaLKKT(f, g, h, x0)');
    end

    x_sym = toCleanSym(x0(:));
    x_num = double(x_sym);
    n = length(x_num);
    syX = sym('x', [n, 1]);

    if strcmp(mode, 'linear')
        A_sym = toCleanSym(A_in);
        b_sym = toCleanSym(b_in);
        g = A_sym * syX - b_sym;
        h = sym([]);
    else
        g = normalizeConstraintVec(g_in);
        h = normalizeConstraintVec(h_in);
    end

    m_g = length(g);
    m_h = length(h);

    % --- Calcolo simbolico di gradiente ed hessiana di f ---
    f_sym = sym(f);
    grad_f = sym(zeros(n, 1));
    for i = 1:n
        grad_f(i) = diff(f_sym, syX(i));
    end
    H_f = hessian(f_sym, syX);

    fx_sym = simplify(subs(f_sym, syX, x_sym));
    grd_sym = simplify(subs(grad_f, syX, x_sym));
    grd_num = double(grd_sym);
    Hf0_sym = simplify(subs(H_f, syX, x_sym));
    Hf0_num = double(Hf0_sym);

    fprintf('================ VERIFICA LKKT SU %s ================\n', formatVecSym(x_sym));
    fprintf('f%s  = %s (%.6g)\n', formatVecSym(x_sym), string(fx_sym), double(fx_sym));
    fprintf('∇f%s = %s\n', formatVecSym(x_sym), formatVecSym(grd_sym));

    % --- Analisi convessità / concavità del problema ---
    [f_curv, is_f_conv, is_f_conc] = classifyHessian(H_f, syX, Hf0_num);
    [dom_conv, is_dom_conv] = analyzeDomainConvexity(g, h, syX, x_sym);
    fprintf('Analisi problema: %s | %s\n', f_curv, dom_conv);

    info = struct('punto', x_num, 'ammissibile', true, 'regolare', true, ...
                  'vincoli_attivi_g', [], 'num_uguaglianze', m_h, ...
                  'lambda', [], 'mu', [], 'H_lagrangiana', [], ...
                  'convessita_f', f_curv, 'convessita_dominio', dom_conv, 'esito', '');

    % --- 1) Controllo ammissibilità ---
    g_val_sym = sym(zeros(m_g, 1));
    for i = 1:m_g
        g_val_sym(i) = simplify(subs(g(i), syX, x_sym));
    end
    g_val_num = double(g_val_sym);

    h_val_sym = sym(zeros(m_h, 1));
    for j = 1:m_h
        h_val_sym(j) = simplify(subs(h(j), syX, x_sym));
    end
    h_val_num = double(h_val_sym);

    idx_viol_g = find(g_val_num > 1e-7);
    idx_viol_h = find(abs(h_val_num) > 1e-7);

    if ~isempty(idx_viol_g) || ~isempty(idx_viol_h)
        info.ammissibile = false;
        info.esito = 'Punto NON ammissibile (viola almeno un vincolo)';
        if ~isempty(idx_viol_g)
            fprintf('Vincoli g_i <= 0 violati: [%s]\n', join(string(idx_viol_g(:)'), ', '));
        end
        if ~isempty(idx_viol_h)
            fprintf('Vincoli h_j = 0 violati: [%s]\n', join(string(idx_viol_h(:)'), ', '));
        end
        fprintf('Esito: %s\n', info.esito);
        return;
    end

    % --- 2) Individuazione vincoli attivi ---
    idx_att = find(abs(g_val_num) <= 1e-7);
    info.vincoli_attivi_g = idx_att;

    if isempty(idx_att) && m_h == 0
        fprintf('Vincoli attivi: nessuno (punto interno).\n');
        info.H_lagrangiana = Hf0_num;
        fprintf('Hessiana ∇²f%s:\n', formatVecSym(x_sym));
        disp(Hf0_sym);

        if norm(grd_num) > 1e-8
            info.esito = 'NON è un punto LKKT (punto interno con ∇f != 0)';
            printFirstOrderDirs(grd_num, zeros(n, 0), zeros(n, 0), Hf0_num);
        else
            eig_H = eig(0.5 * (Hf0_num + Hf0_num'));
            info.esito = classifyFromEigenvalues(eig_H, is_f_conv, is_f_conc, true, 'interno (∇f = 0)');
        end
        fprintf('Esito: %s\n', info.esito);
        return;
    end

    if ~isempty(idx_att)
        fprintf('Vincoli g_i <= 0 attivi: [%s]\n', join(string(idx_att(:)'), ', '));
    else
        fprintf('Vincoli g_i <= 0 attivi: nessuno\n');
    end
    if m_h > 0
        fprintf('Vincoli h_j = 0 presenti: %d\n', m_h);
    end

    % --- 3) Costruzione gradienti e verifica regolarità (LICQ) ---
    n_att = length(idx_att);
    Mg_sym = sym(zeros(n, n_att));
    Hg_cell = cell(n_att, 1);
    for k = 1:n_att
        gi = g(idx_att(k));
        Mg_sym(:, k) = simplify(subs(gradient(gi, syX), syX, x_sym));
        Hg_cell{k} = simplify(subs(hessian(gi, syX), syX, x_sym));
    end

    Mh_sym = sym(zeros(n, m_h));
    Hh_cell = cell(m_h, 1);
    for j = 1:m_h
        hj = h(j);
        Mh_sym(:, j) = simplify(subs(gradient(hj, syX), syX, x_sym));
        Hh_cell{j} = simplify(subs(hessian(hj, syX), syX, x_sym));
    end

    M_sym = [Mg_sym, Mh_sym];
    M_num = double(M_sym);
    rhs = -grd_num;

    rM = rank(M_num, 1e-8);
    rAug = rank([M_num, rhs], 1e-8);

    if rM < size(M_num, 2)
        info.regolare = false;
        fprintf('Regolarità (LICQ): NON soddisfatta (gradienti attivi linearmente dipendenti, rank = %d < %d).\n', rM, size(M_num, 2));
    else
        fprintf('Regolarità (LICQ): soddisfatta nel punto (gradienti attivi linearmente indipendenti).\n');
    end

    if rM < rAug
        info.esito = 'Sistema LKKT impossibile -> NON è un punto LKKT (non ottimo)';
        fprintf('Sistema ∇f(x) + Σ λ_i ∇g_i(x) + Σ μ_j ∇h_j(x) = 0: IMPOSSIBILE.\n');
        printFirstOrderDirs(grd_num, double(Mg_sym), double(Mh_sym), Hf0_num);
        fprintf('Esito: %s\n', info.esito);
        return;
    end

    if ~info.regolare
        sol_part = M_num \ rhs;
        info.lambda = sol_part(1:n_att);
        info.mu = sol_part(n_att+1:end);
        fprintf('Moltiplicatori NON unici (una soluzione particolare: λ = %s).\n', formatVecSym(info.lambda));
        info.esito = 'Punto NON regolare (LICQ violata, moltiplicatori non unici) -> verificare parametricamente il sistema LKKT';
        fprintf('Esito: %s\n', info.esito);
        return;
    end

    % --- 4) Risoluzione esatta sistema LKKT (moltiplicatori unici) ---
    mult_sym = simplify((M_sym' * M_sym) \ (M_sym' * (-grd_sym)));
    lam_sym = mult_sym(1:n_att);
    mu_sym = mult_sym(n_att+1:end);

    lam_num = double(lam_sym);
    mu_num = double(mu_sym);
    info.lambda = lam_num;
    info.mu = mu_num;

    fprintf('Moltiplicatori LKKT (da ∇f + Σ λ_i ∇g_i + Σ μ_j ∇h_j = 0):\n');
    for k = 1:n_att
        fprintf('   λ_%d = %s (%.6g)\n', idx_att(k), string(lam_sym(k)), lam_num(k));
    end
    for j = 1:m_h
        fprintf('   μ_%d = %s (%.6g)  [segno libero]\n', j, string(mu_sym(j)), mu_num(j));
    end

    % --- 5) Hessiana della Lagrangiana ---
    HL_sym = Hf0_sym;
    for k = 1:n_att
        HL_sym = HL_sym + lam_sym(k) * Hg_cell{k};
    end
    for j = 1:m_h
        HL_sym = HL_sym + mu_sym(j) * Hh_cell{j};
    end
    HL_sym = simplify(HL_sym);
    HL_num = double(HL_sym);
    HL_num = 0.5 * (HL_num + HL_num');
    info.H_lagrangiana = HL_num;

    fprintf('Hessiana della Lagrangiana ∇²L%s:\n', formatVecSym(x_sym));
    disp(HL_sym);

    % --- 6) Classificazione (1° ordine + 2° ordine su sottospazio tangente) ---
    has_pos = any(lam_num > 1e-9);
    has_neg = any(lam_num < -1e-9);

    if has_pos && has_neg
        info.esito = 'Moltiplicatori λ DISCORDI -> punto di SELLA (non ottimo)';
        printFirstOrderDirs(grd_num, double(Mg_sym), double(Mh_sym), HL_num);
        fprintf('Esito: %s\n', info.esito);
        return;
    end

    % Sottospazio tangente stretto (vincoli con λ_i != 0 e tutti gli h_j)
    idx_strict_g = find(abs(lam_num) > 1e-9);
    M_strict = double([Mg_sym(:, idx_strict_g), Mh_sym]);
    M_all = M_num;

    Z_strict = null(M_strict', 1e-9);
    Z_all = null(M_all', 1e-9);

    is_prob_conv = is_f_conv && is_dom_conv;
    is_prob_conc = is_f_conc && is_dom_conv;

    if ~isempty(Z_all)
        eig_all = eig(0.5 * (Z_all' * HL_num * Z_all + (Z_all' * HL_num * Z_all)'));
    else
        eig_all = zeros(0, 1);
    end
    if ~isempty(Z_strict)
        eig_strict = eig(0.5 * (Z_strict' * HL_num * Z_strict + (Z_strict' * HL_num * Z_strict)'));
    else
        eig_strict = zeros(0, 1);
    end

    if ~isempty(Z_strict)
        fprintf('Autovalori ∇²L ristretta al sottospazio tangente: [%s]\n', join(string(round(eig_strict(:)', 6)), ', '));
    else
        fprintf('Sottospazio tangente ai vincoli strettamente attivi: {0} (vertice non degenere).\n');
    end

    if has_pos && ~has_neg
        % Candidato MINIMO (tutti λ_i >= 0, almeno uno > 0)
        if any(eig_all < -1e-8)
            info.esito = 'Tutti λ_i >= 0, MA ∇²L ha autovalori < 0 sul sottospazio tangente -> punto di SELLA (NON è minimo)';
        elseif isempty(Z_strict) || all(eig_strict > 1e-8)
            if is_prob_conv
                info.esito = 'Tutti λ_i >= 0 e 2° ordine > 0 -> MINIMO LOCALE e GLOBALE (problema convesso)';
            else
                info.esito = 'Tutti λ_i >= 0 e ∇²L > 0 sul tangente -> MINIMO LOCALE (verificare globalità per confronto)';
            end
        else
            if is_prob_conv
                info.esito = 'Tutti λ_i >= 0 su problema convesso -> MINIMO LOCALE e GLOBALE';
            else
                info.esito = 'Tutti λ_i >= 0 (2° ordine semidefinito >= 0) -> candidato MINIMO LOCALE (controllare ordini superiori/globale)';
            end
        end
    elseif has_neg && ~has_pos
        % Candidato MASSIMO (tutti λ_i <= 0, almeno uno < 0)
        if any(eig_all > 1e-8)
            info.esito = 'Tutti λ_i <= 0, MA ∇²L ha autovalori > 0 sul sottospazio tangente -> punto di SELLA (NON è massimo)';
        elseif isempty(Z_strict) || all(eig_strict < -1e-8)
            if is_prob_conc
                info.esito = 'Tutti λ_i <= 0 e 2° ordine < 0 -> MASSIMO LOCALE e GLOBALE (problema concavo)';
            else
                info.esito = 'Tutti λ_i <= 0 e ∇²L < 0 sul tangente -> MASSIMO LOCALE (verificare globalità per confronto)';
            end
        else
            if is_prob_conc
                info.esito = 'Tutti λ_i <= 0 su problema concavo -> MASSIMO LOCALE e GLOBALE';
            else
                info.esito = 'Tutti λ_i <= 0 (2° ordine semidefinito <= 0) -> candidato MASSIMO LOCALE (controllare ordini superiori/globale)';
            end
        end
    else
        % Tutti λ_i == 0 (e μ_j eventuali)
        if isempty(Z_all)
            info.esito = 'Tutti λ_i = 0 su vertice con tangente {0} -> punto stazionario degenere';
        else
            if m_h > 0 && isempty(idx_att)
                ctx_str = 'con soli vincoli di uguaglianza';
            else
                ctx_str = 'di bordo con λ = 0';
            end
            info.esito = classifyFromEigenvalues(eig_all, is_prob_conv, is_prob_conc, false, ctx_str);
        end
    end

    % Direzioni ammissibili di ascesa / discesa
    printFirstOrderDirs(grd_num, double(Mg_sym), double(Mh_sym), HL_num);
    fprintf('Esito: %s\n', info.esito);
end

function esito = classifyFromEigenvalues(eig_v, is_prob_conv, is_prob_conc, ~, ctx)
    has_p = any(eig_v > 1e-8);
    has_n = any(eig_v < -1e-8);
    has_z = any(abs(eig_v) <= 1e-8);

    if has_p && has_n
        esito = sprintf('Punto %s con Hessiana indefinita -> punto di SELLA', ctx);
    elseif has_p && ~has_n && ~has_z
        if is_prob_conv
            esito = sprintf('Punto %s con Hessiana > 0 -> MINIMO LOCALE e GLOBALE', ctx);
        else
            esito = sprintf('Punto %s con Hessiana > 0 -> MINIMO LOCALE (verificare globalità)', ctx);
        end
    elseif has_n && ~has_p && ~has_z
        if is_prob_conc
            esito = sprintf('Punto %s con Hessiana < 0 -> MASSIMO LOCALE e GLOBALE', ctx);
        else
            esito = sprintf('Punto %s con Hessiana < 0 -> MASSIMO LOCALE (verificare globalità)', ctx);
        end
    elseif has_p && ~has_n && has_z
        if is_prob_conv
            esito = sprintf('Punto %s con Hessiana >= 0 su problema convesso -> MINIMO LOCALE e GLOBALE', ctx);
        else
            esito = sprintf('Punto %s con Hessiana >= 0 (semidefinita) -> candidato MINIMO (controllare ordine superiore)', ctx);
        end
    elseif has_n && ~has_p && has_z
        if is_prob_conc
            esito = sprintf('Punto %s con Hessiana <= 0 su problema concavo -> MASSIMO LOCALE e GLOBALE', ctx);
        else
            esito = sprintf('Punto %s con Hessiana <= 0 (semidefinita) -> candidato MASSIMO (controllare ordine superiore)', ctx);
        end
    else
        esito = sprintf('Punto %s con Hessiana nulla -> inconclusivo al 2° ordine', ctx);
    end
end

function [curv, is_conv, is_conc] = classifyHessian(H_sym, syX, H0_num)
    is_const = ~any(has(H_sym, syX), 'all');
    is_conv = false;
    is_conc = false;
    if is_const
        ev = eig(0.5 * (H0_num + H0_num'));
        if all(ev > 1e-9)
            curv = 'f strettamente convessa';
            is_conv = true;
        elseif all(ev < -1e-9)
            curv = 'f strettamente concava';
            is_conc = true;
        elseif all(abs(ev) <= 1e-9)
            curv = 'f lineare (convessa e concava)';
            is_conv = true;
            is_conc = true;
        elseif all(ev >= -1e-9)
            curv = 'f convessa';
            is_conv = true;
        elseif all(ev <= 1e-9)
            curv = 'f concava';
            is_conc = true;
        else
            curv = 'f né convessa né concava (indefinita)';
        end
    else
        curv = 'f non quadratica (convessità non verificata globalmente)';
    end
end

function [dom_str, is_dom_conv] = analyzeDomainConvexity(g, h, syX, x_sym)
    m_g = length(g);
    m_h = length(h);
    all_g_conv = true;
    for i = 1:m_g
        Hg = hessian(g(i), syX);
        if ~any(has(Hg, syX), 'all')
            ev = eig(0.5 * (double(Hg) + double(Hg)'));
            if ~all(ev >= -1e-9)
                all_g_conv = false;
            end
        else
            all_g_conv = false;
        end
    end

    h_linear = true;
    for j = 1:m_h
        Hh = hessian(h(j), syX);
        if any(has(Hh, syX), 'all') || any(abs(double(Hh(:))) > 1e-9)
            h_linear = false;
        end
    end

    if m_g == 0 && m_h == 0
        dom_str = 'Dominio convesso';
        is_dom_conv = true;
    elseif all_g_conv && h_linear
        dom_str = 'Dominio convesso';
        is_dom_conv = true;
    else
        dom_str = 'Dominio non dimostrato convesso';
        is_dom_conv = false;
    end
    [~] = x_sym;
end

function printFirstOrderDirs(grd, Mg, Mh, HL)
    n = length(grd);
    % Cono ammissibile al 1° ordine: Mg'*d <= 0, Mh'*d == 0
    A_dir = Mg';
    b_dir = zeros(size(Mg, 2), 1);
    Aeq_dir = Mh';
    beq_dir = zeros(size(Mh, 2), 1);
    lb = -ones(n, 1);
    ub = ones(n, 1);
    opts = optimoptions('linprog', 'Display', 'none');

    % Test esistenza direzione di ascesa al 1° ordine (max grd'*d)
    [d_asc, val_asc, fl_asc] = linprog(-grd', A_dir, b_dir, Aeq_dir, beq_dir, lb, ub, opts);
    % Test esistenza direzione di discesa al 1° ordine (min grd'*d)
    [d_dis, val_dis, fl_dis] = linprog(grd', A_dir, b_dir, Aeq_dir, beq_dir, lb, ub, opts);

    asc_str = 'nessuna al 1° ordine (∇f^T d <= 0 per ogni d ammissibile)';
    if fl_asc == 1 && -val_asc > 1e-8
        asc_str = sprintf('es. d = %s (∇f^T d = %.4g > 0)', formatVecSym(toCleanSym(d_asc)), -val_asc);
    end

    dis_str = 'nessuna al 1° ordine (∇f^T d >= 0 per ogni d ammissibile)';
    if fl_dis == 1 && val_dis < -1e-8
        dis_str = sprintf('es. d = %s (∇f^T d = %.4g < 0)', formatVecSym(toCleanSym(d_dis)), val_dis);
    end

    % Controllo eventuale curvatura tangente se ∇f^T d == 0
    Z_all = null([Mg, Mh]', 1e-9);
    if ~isempty(Z_all)
        for c = 1:size(Z_all, 2)
            dz = Z_all(:, c);
            if abs(grd' * dz) <= 1e-8
                curv = dz' * HL * dz;
                if curv > 1e-8 && startsWith(asc_str, 'nessuna')
                    asc_str = sprintf('nessuna al 1° ordine; tangente al vincolo d = %s ha d^T ∇²L d = %.4g > 0 (ascesa al 2° ordine)', formatVecSym(toCleanSym(dz)), curv);
                elseif curv < -1e-8 && startsWith(dis_str, 'nessuna')
                    dis_str = sprintf('nessuna al 1° ordine; tangente al vincolo d = %s ha d^T ∇²L d = %.4g < 0 (discesa al 2° ordine)', formatVecSym(toCleanSym(dz)), curv);
                end
            end
        end
    end

    fprintf('Direzioni ammissibili: Ascesa -> %s\n', asc_str);
    fprintf('                       Discesa -> %s\n', dis_str);
end

function v = normalizeConstraintVec(in)
    if isempty(in)
        v = sym([]);
    else
        v = sym(in(:));
    end
end

function s = toCleanSym(v)
    if isa(v, 'sym')
        s = simplify(v);
    else
        [N, D] = rat(double(v), 1e-8);
        s = simplify(sym(N) ./ sym(D));
    end
end

function s = formatVecSym(v)
    v_sym = toCleanSym(v(:));
    parts = strings(length(v_sym), 1);
    for i = 1:length(v_sym)
        parts(i) = string(v_sym(i));
    end
    s = "(" + join(parts(:)', ", ") + ")";
end
