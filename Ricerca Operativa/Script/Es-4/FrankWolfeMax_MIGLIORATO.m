function [res] = FrankWolfeMax_MIGLIORATO(f, A, b, xk, iter, checkLKKT)
    % Algoritmo di Frank-Wolfe per problemi di massimo con passaggi chiave d'esame
    % FrankWolfeMax_MIGLIORATO(f, A, b, xk, iter, checkLKKT)
    %
    % ⎰ max f(x)
    % ⎱ Ax <= b
    %
    % f:         funzione obiettivo simbolica (in variabili x1, x2, ...)
    % A, b:      matrice e vettore dei vincoli lineari Ax <= b
    % xk:        punto iniziale ammissibile
    % iter:      numero massimo di iterazioni
    % checkLKKT: (opzionale, default true) verifica moltiplicatori LKKT sul punto finale

    if nargin < 6
        checkLKKT = true;
    end

    xk_sym = toCleanSym(xk(:));
    xk = double(xk_sym);
    n = length(xk);

    syX = sym('x', [n, 1]);
    syms t;

    % Controllo ammissibilità punto iniziale
    if any(A * xk - b > 1e-7)
        warning('Il punto iniziale x0 non sembra ammissibile rispetto a Ax <= b.');
    end

    % Calcolo simbolico del gradiente (una sola volta)
    grad = sym(zeros(n, 1));
    for i = 1:n
        grad(i) = diff(f, syX(i));
    end

    fprintf('=================================================================\n');
    fprintf(' METODO DI FRANK-WOLFE (MASSIMO)\n');
    fprintf('=================================================================\n');
    fprintf('f(x)   = %s\n', string(f));
    fprintf('∇f(x)  = %s\n', formatVecSym(grad));

    opts_lp = optimoptions('linprog', 'Display', 'none');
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

        % Problema linearizzato: max grd' * x  s.t. Ax <= b (risolto come min -grd' * x)
        prob_lin = simplify(grd_sym' * syX);
        [yk_num, ~, exitflag] = linprog(-grd', A, b, [], [], [], [], opts_lp);
        if exitflag ~= 1 || isempty(yk_num)
            error('Sottoproblema lineare all''iterazione %d senza soluzione ottima finita (exitflag = %d).', n_iter, exitflag);
        end
        yk_sym = toCleanSym(yk_num);
        yk = double(yk_sym);

        d_sym = simplify(yk_sym - xk_sym);
        d = double(d_sym);
        deriv_dir = simplify(grd_sym' * d_sym);

        fprintf('2) Problema lin.:   max %s   (s.t. Ax <= b)\n', string(prob_lin));
        fprintf('   Sol. ottima LP:  y%d = %s\n', n_iter - 1, formatVecSym(yk_sym));
        fprintf('3) Direzione:       d%d = y%d - x%d = %s\n', ...
            n_iter - 1, n_iter - 1, n_iter - 1, formatVecSym(d_sym));
        fprintf('   Test ascesa:     ∇f(x%d)^T d%d = %s\n', n_iter - 1, n_iter - 1, string(deriv_dir));

        % Condizione di stazionarietà per il massimo
        if double(deriv_dir) <= 1e-10
            fprintf('   -> ∇f^T d <= 0: %s è un punto stazionario (KKT per il massimo).\n', formatVecSym(xk_sym));
            break;
        end

        % Ricerca lineare esatta: max φ(t) = f(xk + t*d) per t in [0, 1]
        phi = simplify(expand(subs(f, syX, xk_sym + t * d_sym)));
        dphi = simplify(diff(phi, t));
        d2phi = simplify(diff(dphi, t));
        tet_pos = matlabFunction(phi, 'Vars', t);
        tet_neg = matlabFunction(-phi, 'Vars', t);

        fprintf('4) Ricerca lineare su t ∈ [0, 1] (massimizzazione):\n');
        fprintf('   φ(t)  = %s\n', string(phi));
        fprintf('   φ''(t) = %s\n', string(dphi));

        % Ricerca analitica dei punti stazionari interni a (0, 1)
        cand_sym = [sym(0); sym(1)];
        crit_interni = sym([]);
        if has(dphi, t)
            try
                sol_t = solve(dphi == 0, t, 'Real', true);
                for j = 1:length(sol_t)
                    val_j = double(sol_t(j));
                    if isreal(val_j) && isfinite(val_j)
                        if val_j > 1e-10 && val_j < 1 - 1e-10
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
            if ~has(d2phi, t) && double(d2phi) > 0
                fprintf('   Punti stazionari in (0,1): nessuno (φ convessa, φ''''(t) = %s > 0 -> massimo agli estremi)\n', string(d2phi));
            else
                fprintf('   Punti stazionari in (0,1): nessuno -> controllo gli estremi t = 0 e t = 1\n');
            end
        else
            fprintf('   Punti stazionari in (0,1): t = %s\n', join(string(crit_interni), ', '));
        end

        % Confronto valori candidati (+ controllo numerico di sicurezza con fminbnd su -φ)
        pmax_num = fminbnd(tet_neg, 0, 1, opts_fmin);
        cand_num = double(cand_sym);
        if all(abs(cand_num - pmax_num) > 1e-7)
            cand_sym(end+1, 1) = toCleanSym(pmax_num);
            cand_num(end+1, 1) = pmax_num;
        end

        vals_num = arrayfun(tet_pos, cand_num);
        [~, best_idx] = max(vals_num);
        tk_sym = simplify(cand_sym(best_idx));
        tk = double(tk_sym);

        % Stampa sintetica dei valori confrontati
        confronti = strings(length(cand_sym), 1);
        for j = 1:length(cand_sym)
            vj = simplify(subs(phi, t, cand_sym(j)));
            confronti(j) = sprintf('φ(%s) = %s', string(cand_sym(j)), string(vj));
        end
        fprintf('   Confronto: %s  =>  passo ottimo t%d = %s\n', join(confronti, '  |  '), n_iter - 1, string(tk_sym));

        % Aggiornamento punto
        xNext_sym = simplify(xk_sym + tk_sym * d_sym);
        xNext = double(xNext_sym);
        fxNext_sym = simplify(subs(f, syX, xNext_sym));
        delta_f = simplify(fxNext_sym - fxk_sym);

        fprintf('5) Nuovo punto:     x%d = %s   |  f(x%d) = %s (%.4f)  [Δf = %s]\n', ...
            n_iter, formatVecSym(xNext_sym), n_iter, string(fxNext_sym), double(fxNext_sym), string(delta_f));

        % Riga per tabella riassuntiva stile soluzione d'esame
        tb = table();
        tb.('Iter') = n_iter;
        tb.('Punto') = categorical(formatVecSym(xk_sym));
        tb.('Obj_Linearizzato') = categorical(string(prob_lin));
        tb.('Sol_Ottima_LP') = categorical(formatVecSym(yk_sym));
        tb.('Direzione') = categorical(formatVecSym(d_sym));
        tb.('Passo') = categorical(string(tk_sym));
        tb.('Nuovo_Punto') = categorical(formatVecSym(xNext_sym));
        tb.('f_Nuovo_Punto') = categorical(string(fxNext_sym));
        righe_tb = [righe_tb; tb]; %#ok<AGROW>

        % Salvataggio nella struct di ritorno
        tmp.xk = xk;
        tmp.fxk = double(fxk_sym);
        tmp.grad = grd;
        tmp.prob = prob_lin;
        tmp.yk = yk;
        tmp.d = d;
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
        lkkt_info = analizzaLKKT(f, grad, syX, A, b, xk_sym);
        if ~isempty(res)
            res(end).lkkt = lkkt_info;
        else
            res = struct('xk', xk, 'fxk', double(simplify(subs(f, syX, xk_sym))), ...
                         'grad', double(simplify(subs(grad, syX, xk_sym))), ...
                         'lkkt', lkkt_info);
        end
    end
end

function info = analizzaLKKT(f, grad, syX, A, b, x_sym)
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
            if all(ev < -1e-8)
                info.esito = 'Punto stazionario interno (∇f = 0, ∇²f < 0) -> MASSIMO LOCALE';
            elseif all(ev > 1e-8)
                info.esito = 'Punto stazionario interno (∇f = 0, ∇²f > 0) -> MINIMO LOCALE (non massimo)';
            elseif any(ev > 1e-8) && any(ev < -1e-8)
                info.esito = 'Punto stazionario interno (∇f = 0, ∇²f indefinita) -> SELLA';
            else
                info.esito = 'Punto stazionario interno (∇f = 0, ∇²f semidefinita) -> verificare concavità/ordini superiori';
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
            elseif all(ev < -1e-8)
                info.esito = 'Tutti λ_i = 0 e ∇²f < 0 sul tangente -> MASSIMO LOCALE';
            elseif all(ev > 1e-8)
                info.esito = 'Tutti λ_i = 0 e ∇²f > 0 sul tangente -> MINIMO LOCALE (non massimo)';
            else
                info.esito = 'Tutti λ_i = 0 (∇f = 0) -> soddisfa KKT sia per massimo che per minimo';
            end
        end
    elseif ~has_pos
        Z_all = null(A_I, 1e-9);
        Z_strict = null(A_I(abs(lam_num) > 1e-9, :), 1e-9);
        if ~isempty(Z_all) && any(eig(0.5 * (Z_all' * Hf_num * Z_all + (Z_all' * Hf_num * Z_all)')) > 1e-8)
            info.esito = 'Tutti λ_i <= 0, MA ∇²f > 0 lungo il tangente -> punto di SELLA (NON è massimo)';
        elseif isempty(Z_strict) || all(eig(0.5 * (Z_strict' * Hf_num * Z_strict + (Z_strict' * Hf_num * Z_strict)')) < -1e-8)
            info.esito = 'Tutti λ_i <= 0 e 2° ordine < 0 -> MASSIMO LOCALE (se f concava è GLOBALE)';
        else
            info.esito = 'Tutti λ_i <= 0 -> soddisfa KKT per il MASSIMO (candidato massimo)';
        end
    else
        info.esito = 'Tutti λ_i >= 0 -> soddisfa KKT per il MINIMO (non è massimo)';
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