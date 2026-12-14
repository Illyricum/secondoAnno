function [res] = GradienteProiettato_MIGLIORATO(f, A, b, xk, iter, modo, checkLKKT)
    % Algoritmo del Gradiente Proiettato (Rosen) con passaggi chiave d'esame
    % GradienteProiettato_MIGLIORATO(f, A, b, xk, iter, modo, checkLKKT)
    %
    % ⎰ min (o max) f(x)
    % ⎱ Ax <= b
    %
    % f:         funzione obiettivo simbolica (in variabili x1, x2, ...)
    % A, b:      matrice e vettore dei vincoli lineari Ax <= b
    % xk:        punto iniziale ammissibile
    % iter:      numero massimo di iterazioni
    % modo:      (opzionale) 'min' (default) oppure 'max'
    % checkLKKT: (opzionale) true (default) o false per verifica LKKT finale
    %
    % ESEMPIO (Esercizio 4):
    %   syms x1 x2
    %   f = -2*x1^2 - 10*x1*x2 + 4*x1 + 10*x2;
    %   A = [-1 -2; -4 3; 3 -2; 2 1];
    %   b = [-3; -1; 9; 13];
    %   res = GradienteProiettato_MIGLIORATO(f, A, b, [5/3; 2/3], 1);
    %
    % Per un problema di MASSIMO:
    %   res = GradienteProiettato_MIGLIORATO(f, A, b, xk, iter, 'max');

    if nargin < 6 || isempty(modo)
        modo = 'min';
    end
    if nargin < 7 || isempty(checkLKKT)
        checkLKKT = true;
    end
    % Consente anche la chiamata a 6 argomenti (f, A, b, xk, iter, false)
    if islogical(modo)
        checkLKKT = modo;
        modo = 'min';
    end

    modo = lower(char(modo));
    if ~ismember(modo, {'min', 'max'})
        error('Il parametro modo deve essere ''min'' oppure ''max''.');
    end
    isMin = strcmp(modo, 'min');

    xk_sym = toCleanSym(xk(:));
    xk = double(xk_sym);
    n = length(xk);
    m = size(A, 1);

    A_sym = toCleanSym(A);
    b_sym = toCleanSym(b(:));
    syX = sym('x', [n, 1]);
    syms t;

    % Controllo ammissibilità punto iniziale
    if any(A * xk - b(:) > 1e-7)
        warning('Il punto iniziale x0 non sembra ammissibile rispetto a Ax <= b.');
    end

    % Calcolo simbolico del gradiente (una sola volta)
    grad = sym(zeros(n, 1));
    for i = 1:n
        grad(i) = diff(f, syX(i));
    end

    fprintf('=================================================================\n');
    fprintf(' METODO DEL GRADIENTE PROIETTATO (%s)\n', upper(modo));
    fprintf('=================================================================\n');
    fprintf('f(x)   = %s\n', string(f));
    fprintf('∇f(x)  = %s\n', formatVecSym(grad));

    opts_fmin = optimset('TolX', 1e-12);

    res = [];
    righe_tb = table();
    n_iter = 0;

    while n_iter < iter
        n_iter = n_iter + 1;
        tmp = struct();

        fxk_sym = simplify(subs(f, syX, xk_sym));
        grd_sym = simplify(subs(grad, syX, xk_sym));
        grd = double(grd_sym);

        fprintf('\n---------------------- ITERAZIONE %d ----------------------\n', n_iter);
        fprintf('1) Punto corrente:  x%d = %s   |  f(x%d) = %s (%.4f)\n', ...
            n_iter - 1, formatVecSym(xk_sym), n_iter - 1, string(fxk_sym), double(fxk_sym));
        fprintf('   Gradiente:       ∇f(x%d) = %s\n', n_iter - 1, formatVecSym(grd_sym));

        % Individuazione vincoli attivi in xk
        scarto = A * xk - b(:);
        idx_att = find(abs(scarto) <= 1e-7);

        if isempty(idx_att)
            fprintf('2) Vincoli attivi:  nessuno (punto interno)\n');
        else
            fprintf('2) Vincoli attivi:  I = [%s]\n', join(string(idx_att(:)'), ', '));
        end

        % Calcolo M, H, direzione dk (con gestione eventuale rilascio vincolo se dk = 0)
        stop_stazionario = false;
        rilasciati = [];
        max_tentativi = length(idx_att) + 1;

        for tent = 1:max_tentativi
            if isempty(idx_att)
                M_sym = sym([]);
                H_sym = sym(eye(n));
            else
                M_sym = A_sym(idx_att, :);
                M_num = double(M_sym);
                if rank(M_num, 1e-8) < size(M_num, 1)
                    warning('Vincoli attivi linearmente dipendenti (vertice degenere): uso la pseudoinversa per H.');
                    H_sym = toCleanSym(eye(n) - pinv(M_num) * M_num);
                else
                    H_sym = simplify(sym(eye(n)) - M_sym' * ((M_sym * M_sym') \ M_sym));
                end
            end

            if isMin
                dk_sym = simplify(-H_sym * grd_sym);
            else
                dk_sym = simplify(H_sym * grd_sym);
            end
            dk = double(dk_sym);

            if norm(dk) > 1e-10
                break;
            end

            % dk == 0 -> controllo moltiplicatori LKKT λ = -(M*M')^-1 * M * ∇f(xk)
            if isempty(idx_att)
                fprintf('   -> Punto interno con ∇f(x%d) = 0: punto stazionario.\n', n_iter - 1);
                stop_stazionario = true;
                break;
            end

            M_num = double(M_sym);
            if rank(M_num, 1e-8) < size(M_num, 1)
                lam_sym = toCleanSym(-pinv(M_num') * grd);
            else
                lam_sym = simplify(-((M_sym * M_sym') \ (M_sym * grd_sym)));
            end
            lam_num = double(lam_sym);

            fprintf('   -> d%d = 0 con I = [%s]. Calcolo moltiplicatori λ = -(M M^T)^(-1) M ∇f:\n', ...
                n_iter - 1, join(string(idx_att(:)'), ', '));
            for j = 1:length(idx_att)
                fprintf('      λ_%d = %s\n', idx_att(j), string(lam_sym(j)));
            end

            if isMin
                [val_viol, pos_viol] = min(lam_num);
                violato = val_viol < -1e-9;
            else
                [val_viol, pos_viol] = max(lam_num);
                violato = val_viol > 1e-9;
            end

            if ~violato
                fprintf('   -> Tutti i moltiplicatori hanno il segno corretto per il %s: %s è punto KKT!\n', ...
                    upper(modo), formatVecSym(xk_sym));
                stop_stazionario = true;
                break;
            else
                vincolo_drop = idx_att(pos_viol);
                rilasciati(end+1) = vincolo_drop; %#ok<AGROW>
                fprintf('   -> Rilascio il vincolo %d (λ_%d = %s) e ricalcolo M, H, d.\n', ...
                    vincolo_drop, vincolo_drop, string(lam_sym(pos_viol)));
                idx_att(pos_viol) = [];
            end
        end

        if stop_stazionario
            break;
        end

        if isempty(M_sym)
            fprintf('   Matrice M:       vuota (nessun vincolo in base)\n');
        else
            fprintf('   Matrice M:       %s\n', formatMatInline(M_sym));
        end
        fprintf('   Matrice H:       %s\n', formatMatInline(H_sym));
        fprintf('3) Direzione:       d%d = %s\n', n_iter - 1, formatVecSym(dk_sym));

        % Calcolo esatto del massimo spostamento ammissibile t_max
        % t * (a_i^T d_k) <= b_i - a_i^T x_k   per ogni i con a_i^T d_k > 0
        tmax_sym = sym(inf);
        tmax_num = inf;
        idx_bloccanti = [];

        for i = 1:m
            if ismember(i, idx_att)
                continue;
            end
            denom_sym = simplify(A_sym(i, :) * dk_sym);
            denom_num = double(denom_sym);
            if denom_num > 1e-10
                num_sym = simplify(b_sym(i) - A_sym(i, :) * xk_sym);
                ratio_sym = simplify(num_sym / denom_sym);
                ratio_num = double(ratio_sym);
                if ratio_num < tmax_num - 1e-10
                    tmax_num = ratio_num;
                    tmax_sym = ratio_sym;
                    idx_bloccanti = i;
                elseif abs(ratio_num - tmax_num) <= 1e-10
                    idx_bloccanti(end+1) = i; %#ok<AGROW>
                end
            end
        end

        if isinf(tmax_num)
            fprintf('4) Max spostamento: t_max = +Inf (direzione illimitata in P)\n');
        else
            fprintf('4) Max spostamento: t_max = %s  (bloccato dal vincolo %s)\n', ...
                string(tmax_sym), join(string(idx_bloccanti(:)'), ', '));
        end

        % Ricerca lineare esatta su t in [0, t_max]
        phi = simplify(expand(subs(f, syX, xk_sym + t * dk_sym)));
        dphi = simplify(diff(phi, t));
        d2phi = simplify(diff(dphi, t));
        tet_pos = matlabFunction(phi, 'Vars', t);
        tet_obj = matlabFunction(ternarySym(isMin, phi, -phi), 'Vars', t);

        if isinf(tmax_num)
            fprintf('5) Ricerca lineare su t ∈ [0, +Inf):\n');
        else
            fprintf('5) Ricerca lineare su t ∈ [0, %s]:\n', string(tmax_sym));
        end
        fprintf('   φ(t)  = %s\n', string(phi));
        fprintf('   φ''(t) = %s\n', string(dphi));

        cand_sym = sym(0);
        if isfinite(tmax_num) && tmax_num > 1e-10
            cand_sym(end+1, 1) = tmax_sym;
        end

        crit_interni = sym([]);
        if has(dphi, t)
            try
                sol_t = solve(dphi == 0, t, 'Real', true);
                for j = 1:length(sol_t)
                    val_j = double(sol_t(j));
                    if isreal(val_j) && isfinite(val_j)
                        if val_j > 1e-10 && val_j < tmax_num - 1e-10
                            crit_interni(end+1, 1) = simplify(sol_t(j)); %#ok<AGROW>
                            cand_sym(end+1, 1) = simplify(sol_t(j)); %#ok<AGROW>
                        end
                    end
                end
            catch
                % Fallback numerico gestito sotto
            end
        end

        if isempty(crit_interni)
            if ~has(d2phi, t) && isfinite(tmax_num)
                if isMin && double(d2phi) < 0
                    fprintf('   Punti stazionari interni: nessuno (φ concava -> minimo agli estremi)\n');
                elseif ~isMin && double(d2phi) > 0
                    fprintf('   Punti stazionari interni: nessuno (φ convessa -> massimo agli estremi)\n');
                else
                    fprintf('   Punti stazionari interni: nessuno -> controllo gli estremi\n');
                end
            else
                fprintf('   Punti stazionari interni: nessuno\n');
            end
        else
            fprintf('   Punti stazionari interni: t = %s\n', join(string(crit_interni(:)'), ', '));
        end

        % Controllo illimitatezza se t_max = +Inf
        if isinf(tmax_num)
            if isempty(crit_interni)
                error('Problema illimitato lungo la direzione d%d (t_max = +Inf e nessun punto stazionario interno).', n_iter - 1);
            end
            test_inf = double(limit(phi, t, inf));
            if (isMin && test_inf == -inf) || (~isMin && test_inf == inf)
                error('Funzione obiettivo illimitata lungo la direzione d%d per t -> +Inf.', n_iter - 1);
            end
        elseif tmax_num > 1e-10
            % Controllo numerico di sicurezza con fminbnd su [0, t_max]
            p_num = fminbnd(tet_obj, 0, tmax_num, opts_fmin);
            cand_num_tmp = double(cand_sym);
            if all(abs(cand_num_tmp - p_num) > 1e-7)
                cand_sym(end+1, 1) = toCleanSym(p_num);
            end
        end

        cand_num = double(cand_sym);
        vals_num = arrayfun(tet_pos, cand_num);
        if isMin
            [~, best_idx] = min(vals_num);
        else
            [~, best_idx] = max(vals_num);
        end
        tk_sym = simplify(cand_sym(best_idx));
        tk = double(tk_sym);

        % Stampa sintetica dei valori confrontati
        confronti = strings(length(cand_sym), 1);
        for j = 1:length(cand_sym)
            vj = simplify(subs(phi, t, cand_sym(j)));
            confronti(j) = sprintf('φ(%s) = %s', string(cand_sym(j)), string(vj));
        end
        fprintf('   Confronto: %s  =>  passo ottimo t%d = %s\n', ...
            join(confronti(:)', '  |  '), n_iter - 1, string(tk_sym));

        % Aggiornamento punto
        xNext_sym = simplify(xk_sym + tk_sym * dk_sym);
        xNext = double(xNext_sym);
        fxNext_sym = simplify(subs(f, syX, xNext_sym));
        delta_f = simplify(fxNext_sym - fxk_sym);

        fprintf('6) Nuovo punto:     x%d = %s   |  f(x%d) = %s (%.4f)  [Δf = %s]\n', ...
            n_iter, formatVecSym(xNext_sym), n_iter, string(fxNext_sym), double(fxNext_sym), string(delta_f));

        % Riga tabella riassuntiva identica alla soluzione d'esame
        tb = table();
        tb.('Iter') = n_iter;
        tb.('Punto') = categorical(formatVecSym(xk_sym));
        if isempty(M_sym)
            tb.('Matrice_M') = categorical("vuota");
        else
            tb.('Matrice_M') = categorical(formatMatInline(M_sym));
        end
        tb.('Matrice_H') = categorical(formatMatInline(H_sym));
        tb.('Direzione') = categorical(formatVecSym(dk_sym));
        tb.('Max_Spostamento') = categorical(string(tmax_sym));
        tb.('Passo') = categorical(string(tk_sym));
        tb.('Nuovo_Punto') = categorical(formatVecSym(xNext_sym));
        tb.('f_Nuovo_Punto') = categorical(string(fxNext_sym));
        righe_tb = [righe_tb; tb]; %#ok<AGROW>

        % Salvataggio nella struct di ritorno
        tmp.xk = xk;
        tmp.fxk = double(fxk_sym);
        tmp.grad = grd;
        tmp.vincoli_attivi = idx_att;
        tmp.vincoli_rilasciati = rilasciati;
        tmp.M = double(M_sym);
        tmp.H = double(H_sym);
        tmp.dk = dk;
        tmp.mtk = tmax_num;
        tmp.phi = phi;
        tmp.tk = tk;
        tmp.xNext = xNext;
        tmp.fxNext = double(fxNext_sym);
        res = [res; tmp]; %#ok<AGROW>

        xk_sym = xNext_sym;
        xk = xNext;
    end

    if ~isempty(righe_tb)
        fprintf('\n=================== TABELLA RIASSUNTIVA ===================\n');
        disp(righe_tb);
    end

    % Analisi LKKT automatica sul punto finale
    if checkLKKT
        lkkt_info = analizzaLKKT(f, grad, syX, A, b(:), xk_sym, modo);
        if ~isempty(res)
            res(end).lkkt = lkkt_info;
        else
            res = struct('xk', xk, 'fxk', double(simplify(subs(f, syX, xk_sym))), ...
                         'grad', double(simplify(subs(grad, syX, xk_sym))), ...
                         'lkkt', lkkt_info);
        end
    end
end

function out = ternarySym(cond, a, b)
    if cond
        out = a;
    else
        out = b;
    end
end

function info = analizzaLKKT(f, grad, syX, A, b, x_sym, modo)
    fprintf('================ VERIFICA LKKT SU %s ================\n', formatVecSym(x_sym));
    x_num = double(x_sym);
    grd_sym = simplify(subs(grad, syX, x_sym));
    grd_num = double(grd_sym);
    Hf_sym = simplify(subs(hessian(sym(f), syX), syX, x_sym));
    Hf_num = 0.5 * (double(Hf_sym) + double(Hf_sym)');

    fprintf('∇f%s = %s\n', formatVecSym(x_sym), formatVecSym(grd_sym));

    scarto = A * x_num - b;
    idx_att = find(abs(scarto) <= 1e-7);

    info = struct('punto', x_num, 'vincoli_attivi', idx_att, 'lambda', [], 'H_f', Hf_num, 'esito', '');

    if isempty(idx_att)
        fprintf('Vincoli attivi: nessuno (punto interno).\n');
        if norm(grd_num) <= 1e-8
            ev = eig(Hf_num);
            if all(ev > 1e-8)
                info.esito = 'Punto stazionario interno (∇f = 0, ∇²f > 0) -> MINIMO LOCALE';
            elseif all(ev < -1e-8)
                info.esito = 'Punto stazionario interno (∇f = 0, ∇²f < 0) -> MASSIMO LOCALE';
            elseif any(ev > 1e-8) && any(ev < -1e-8)
                info.esito = 'Punto stazionario interno (∇f = 0, ∇²f indefinita) -> SELLA';
            else
                info.esito = 'Punto stazionario interno (∇f = 0, ∇²f semidefinita) -> verificare convessità/ordini superiori';
            end
        else
            info.esito = 'NON è un punto LKKT (punto interno con ∇f != 0)';
        end
        fprintf('Esito: %s\n', info.esito);
        return;
    end

    fprintf('Vincoli attivi (indici righe di A): [%s]\n', join(string(idx_att(:)'), ', '));
    A_I = A(idx_att, :);
    M = A_I';
    rhs = -grd_num;

    rM = rank(M, 1e-8);
    rAug = rank([M, rhs], 1e-8);

    if rM < rAug
        info.esito = 'Sistema LKKT impossibile -> NON è un punto LKKT (non ottimo)';
        fprintf('Sistema ∇f(x) + Σ λ_i a_i = 0: IMPOSSIBILE.\n');
        fprintf('Esito: %s\n', info.esito);
        return;
    end

    if rM < size(M, 2)
        fprintf('Attenzione: i gradienti dei vincoli attivi sono linearmente dipendenti (LICQ violata, moltiplicatori non unici).\n');
        lam_num = M \ rhs;
        info.lambda = lam_num;
        info.esito = 'Moltiplicatori non unici (LICQ violata) -> verificare parametricamente il sistema LKKT';
        fprintf('Esito: %s\n', info.esito);
        return;
    end

    M_sym = toCleanSym(M);
    lam_sym = simplify((M_sym' * M_sym) \ (M_sym' * (-grd_sym)));
    lam_num = double(lam_sym);
    info.lambda = lam_num;

    fprintf('Moltiplicatori LKKT (da ∇f(x) + Σ λ_i a_i = 0):\n');
    for k = 1:length(idx_att)
        fprintf('   λ_%d = %s\n', idx_att(k), string(lam_sym(k)));
    end

    has_pos = any(lam_num > 1e-9);
    has_neg = any(lam_num < -1e-9);

    if has_pos && has_neg
        info.esito = 'Moltiplicatori DISCORDI -> punto di SELLA (NON è soluzione ottima)';
    elseif ~has_pos && ~has_neg
        Z_all = null(A_I, 1e-9);
        if isempty(Z_all)
            info.esito = 'Tutti λ_i = 0 (∇f = 0) su vertice con tangente {0} -> punto stazionario degenere';
        else
            ev = eig(0.5 * (Z_all' * Hf_num * Z_all + (Z_all' * Hf_num * Z_all)'));
            if any(ev > 1e-8) && any(ev < -1e-8)
                info.esito = 'Tutti λ_i = 0, ma ∇²f indefinita sul tangente -> SELLA';
            elseif all(ev > 1e-8)
                if strcmp(modo, 'min')
                    info.esito = 'Tutti λ_i = 0 e ∇²f > 0 sul tangente -> MINIMO LOCALE';
                else
                    info.esito = 'Tutti λ_i = 0 e ∇²f > 0 sul tangente -> MINIMO LOCALE (non è massimo)';
                end
            elseif all(ev < -1e-8)
                if strcmp(modo, 'max')
                    info.esito = 'Tutti λ_i = 0 e ∇²f < 0 sul tangente -> MASSIMO LOCALE';
                else
                    info.esito = 'Tutti λ_i = 0 e ∇²f < 0 sul tangente -> MASSIMO LOCALE (non è minimo)';
                end
            else
                info.esito = 'Tutti λ_i = 0 (∇f = 0) -> soddisfa KKT sia per minimo che per massimo';
            end
        end
    elseif ~has_neg
        Z_all = null(A_I, 1e-9);
        Z_strict = null(A_I(abs(lam_num) > 1e-9, :), 1e-9);
        if ~isempty(Z_all) && any(eig(0.5 * (Z_all' * Hf_num * Z_all + (Z_all' * Hf_num * Z_all)')) < -1e-8)
            info.esito = 'Tutti λ_i >= 0, MA ∇²f < 0 lungo il tangente -> punto di SELLA (NON è minimo)';
        elseif strcmp(modo, 'min')
            if isempty(Z_strict) || all(eig(0.5 * (Z_strict' * Hf_num * Z_strict + (Z_strict' * Hf_num * Z_strict)')) > 1e-8)
                info.esito = 'Tutti λ_i >= 0 e 2° ordine > 0 -> MINIMO LOCALE (se f convessa è GLOBALE)';
            else
                info.esito = 'Tutti λ_i >= 0 -> soddisfa KKT per il MINIMO (candidato minimo)';
            end
        else
            info.esito = 'Tutti λ_i >= 0 -> soddisfa KKT per il MINIMO (non è massimo)';
        end
    else
        Z_all = null(A_I, 1e-9);
        Z_strict = null(A_I(abs(lam_num) > 1e-9, :), 1e-9);
        if ~isempty(Z_all) && any(eig(0.5 * (Z_all' * Hf_num * Z_all + (Z_all' * Hf_num * Z_all)')) > 1e-8)
            info.esito = 'Tutti λ_i <= 0, MA ∇²f > 0 lungo il tangente -> punto di SELLA (NON è massimo)';
        elseif strcmp(modo, 'max')
            if isempty(Z_strict) || all(eig(0.5 * (Z_strict' * Hf_num * Z_strict + (Z_strict' * Hf_num * Z_strict)')) < -1e-8)
                info.esito = 'Tutti λ_i <= 0 e 2° ordine < 0 -> MASSIMO LOCALE (se f concava è GLOBALE)';
            else
                info.esito = 'Tutti λ_i <= 0 -> soddisfa KKT per il MASSIMO (candidato massimo)';
            end
        else
            info.esito = 'Tutti λ_i <= 0 -> soddisfa KKT per il MASSIMO (non è minimo)';
        end
    end
    fprintf('Esito: %s\n', info.esito);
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

function s = formatMatInline(M)
    M_sym = toCleanSym(M);
    [r, c] = size(M_sym);
    righe = strings(r, 1);
    for i = 1:r
        elems = strings(1, c);
        for j = 1:c
            elems(j) = string(M_sym(i, j));
        end
        righe(i) = join(elems, ", ");
    end
    s = "[" + join(righe(:)', "; ") + "]";
end