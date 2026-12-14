function [res] = LKKT_MIGLIORATO(f, g, h, punti, x_dir, compatto)
    % Risolutore completo Esercizio 3 (LKKT + Tabella + Motivazioni + Direzioni Ascesa/Discesa)
    %
    % Chiamate principali (senza vincoli di uguaglianza h = 0):
    %   res = LKKT_MIGLIORATO(f, g)
    %   res = LKKT_MIGLIORATO(f, g, punti)
    %   res = LKKT_MIGLIORATO(f, g, punti, x_dir)
    %   res = LKKT_MIGLIORATO(f, g, punti, x_dir, true)      % forza D compatto (Weierstrass)
    %
    % Chiamate con vincoli di uguaglianza h = 0 (o h = [] esplicito):
    %   res = LKKT_MIGLIORATO(f, g, h, punti, x_dir)
    %   res = LKKT_MIGLIORATO(f, g, h, punti, x_dir, true)

    if nargin < 1
        error('Inserire almeno la funzione obiettivo f.');
    end
    if nargin < 2 || isempty(g)
        g = sym([]);
    else
        g = sym(g(:));
    end
    if nargin < 3, h = []; end
    if nargin < 4, punti = []; end
    if nargin < 5, x_dir = []; end
    if nargin < 6 || isempty(compatto), compatto = 'auto'; end

    % Gestione flessibile degli argomenti opzionali
    if islogical(h)
        compatto = h;
        h = sym([]);
    elseif ~isempty(h) && (isnumeric(h) || isempty(symvar(sym(h))))
        % Il 3° argomento non contiene variabili: è 'punti' (h omesso)
        if islogical(x_dir)
            compatto = x_dir;
            x_dir = punti;
        elseif islogical(punti)
            compatto = punti;
            x_dir = [];
        else
            x_dir = punti;
        end
        punti = h;
        h = sym([]);
    else
        if isempty(h)
            h = sym([]);
        else
            h = sym(h(:));
        end
        if islogical(punti)
            compatto = punti;
            punti = [];
            x_dir = [];
        elseif islogical(x_dir)
            compatto = x_dir;
            x_dir = [];
        end
    end

    syX = symvar([f; g; h]);
    syX = syX(:);
    n = length(syX);
    m = length(g);
    p = length(h);

    syL = sym('L', [m, 1]);
    syM = sym('M', [p, 1]);

    % =====================================================================
    % 1) ANALISI PRELIMINARE: CONVESSITÀ, QUALIFICAZIONE, COMPATTEZZA
    % =====================================================================
    fprintf('=========================================================================\n');
    fprintf(' ANALISI LKKT, CLASSIFICAZIONE PUNTI E DIREZIONI AMMISSIBILI\n');
    fprintf('=========================================================================\n');
    fprintf('Variabili: x = %s\n', formatVecSym(syX));
    fprintf('f(x) = %s\n', string(f));
    for i = 1:m
        fprintf('g_%d(x) = %s <= 0\n', i, string(g(i)));
    end
    for j = 1:p
        fprintf('h_%d(x) = %s = 0\n', j, string(h(j)));
    end

    grad_f = gradient(f, syX);
    H_f = hessian(f, syX);

    fprintf('\n--- 1. CONVESSITÀ / CONCAVITÀ ---\n');
    fprintf('∇f(x)  = %s\n', formatVecSym(grad_f));
    fprintf('∇²f(x) = %s\n', formatMatSym(H_f));

    [f_tipo, f_conv, f_conc] = classificaHessianaSimbolica(H_f);
    fprintf('Funzione obiettivo f: %s\n', f_tipo);

    all_linear = true;
    D_conv = true;
    vincolo_ellissoide = false;
    grad_g = sym(zeros(n, m));
    grad_h = sym(zeros(n, p));
    is_lin_g = false(m, 1);

    for i = 1:m
        grad_g(:, i) = gradient(g(i), syX);
        Hg = hessian(g(i), syX);
        if isequal(Hg, sym(zeros(n)))
            is_lin_g(i) = true;
        else
            all_linear = false;
        end
        [gi_tipo, gi_conv, ~, gi_strict_conv] = classificaHessianaSimbolica(Hg);
        fprintf('g_%d: ∇g_%d = %s | %s\n', i, i, formatVecSym(grad_g(:, i)), gi_tipo);
        if ~gi_conv
            D_conv = false;
        end
        if gi_strict_conv && isempty(symvar(Hg))
            vincolo_ellissoide = true;
        end
    end

    for j = 1:p
        grad_h(:, j) = gradient(h(j), syX);
        Hh = hessian(h(j), syX);
        if ~isequal(Hh, sym(zeros(n)))
            all_linear = false;
            D_conv = false;
            fprintf('h_%d: ∇h_%d = %s | non lineare (D non garantito convesso)\n', j, j, formatVecSym(grad_h(:, j)));
        else
            fprintf('h_%d: ∇h_%d = %s | affine (lineare)\n', j, j, formatVecSym(grad_h(:, j)));
        end
    end

    if D_conv
        fprintf('Dominio D: CONVESSO.\n');
    else
        fprintf('Dominio D: NON convesso (o non dimostrabile tramite Hessiane costanti).\n');
    end

    prob_min_conv = D_conv && f_conv;
    prob_max_conc = D_conv && f_conc;

    if prob_min_conv && prob_max_conc
        fprintf('Problema:  LINEARE su dominio convesso (sia min convesso che max concavo).\n');
    elseif prob_min_conv
        fprintf('Problema:  MINIMO CONVESSO (ogni punto KKT con λ >= 0 è minimo globale) | MASSIMO NON CONCAVO.\n');
    elseif prob_max_conc
        fprintf('Problema:  MASSIMO CONCAVO (ogni punto KKT con λ <= 0 è massimo globale) | MINIMO NON CONVESSO.\n');
    else
        fprintf('Problema:  NÉ CONVESSO NÉ CONCAVO.\n');
    end

    % Compattezza (Weierstrass)
    fprintf('\n--- 2. COMPATTEZZA (WEIERSTRASS) E REGOLARITÀ (QUALIFICAZIONE) ---\n');
    is_compatto = false;
    if islogical(compatto)
        is_compatto = compatto;
        if is_compatto
            nota_comp = 'impostato manualmente come COMPATTO (vale Weierstrass)';
        else
            nota_comp = 'impostato manualmente come NON compatto';
        end
    else
        if vincolo_ellissoide
            is_compatto = true;
            nota_comp = 'COMPATTO (chiuso e limitato da almeno un vincolo quadratico strettamente convesso -> vale Weierstrass)';
        elseif all_linear && m > 0
            [is_compatto, nota_comp] = checkPoliedroLimitato(g, h, syX);
        else
            is_compatto = false;
            nota_comp = 'NON verificabile automaticamente (se sai che D è chiuso e limitato, aggiungi true come ultimo parametro)';
        end
    end
    fprintf('Compattezza D: %s\n', nota_comp);

    % Regolarità globale (Linearità / LICQ 2D / Slater)
    D_qualificato_globale = false;
    motivo_qualif = '';

    if m == 0 && p == 0
        D_qualificato_globale = true;
        motivo_qualif = 'problema non vincolato';
    elseif all_linear
        D_qualificato_globale = true;
        motivo_qualif = 'vincoli tutti lineari (qualificazione per linearità)';
    else
        if n == 2 && (m + p) <= 4
            [licq_glob, desc_licq] = checkLICQGlobale2D(g, h, grad_g, grad_h, syX);
            if licq_glob
                D_qualificato_globale = true;
                motivo_qualif = desc_licq;
            else
                fprintf('Controllo LICQ globale (2D): %s\n', desc_licq);
            end
        end

        if D_conv && p == 0 && m > 0
            [slater_ok, x_slater] = checkSlater(g, syX);
            if slater_ok
                if D_qualificato_globale
                    motivo_qualif = motivo_qualif + " + Slater soddisfatta in " + formatVecSym(x_slater);
                else
                    D_qualificato_globale = true;
                    motivo_qualif = "condizione di Slater soddisfatta (es. in " + formatVecSym(x_slater) + " tutti g_i < 0)";
                end
            end
        end
    end

    if D_qualificato_globale
        fprintf('Regolarità D:  QUALIFICATO / REGOLARE (%s).\n', motivo_qualif);
    else
        fprintf('Regolarità D:  verificata puntualmente tramite LICQ sui punti analizzati.\n');
    end

    % =====================================================================
    % 2) COSTRUZIONE LAGRANGIANA E ACQUISIZIONE PUNTI + MOLTIPLICATORI
    % =====================================================================
    L = f;
    if m > 0, L = L + syL.' * g; end
    if p > 0, L = L + syM.' * h; end
    gradL = gradient(L, syX);
    HL_general = hessian(L, syX);

    usati_punti_manuali = ~isempty(punti);
    cand_x = sym([]);
    cand_l = sym([]);
    cand_m = sym([]);
    stato_punti = strings(0, 1);

    if usati_punti_manuali
        fprintf('\n--- 3. CALCOLO MOLTIPLICATORI SUI PUNTI FORNITI ---\n');
        fprintf('L(x, λ, μ) = %s\n', string(L));
        P_sym = convertiPuntiSym(punti, n);
        n_in = size(P_sym, 1);
        fprintf('Analisi di %d punto/i fornito/i (confronto globale valido se la lista include tutti i punti LKKT).\n', n_in);

        stato_punti = strings(n_in, 1);
        cand_x = P_sym;
        if m > 0, cand_l = sym(zeros(n_in, m)); end
        if p > 0, cand_m = sym(zeros(n_in, p)); end

        for k = 1:n_in
            xk_s = P_sym(k, :).';

            amm = true;
            if m > 0
                g_val = double(subs(g, syX, xk_s));
                if any(g_val > 1e-7), amm = false; end
            else
                g_val = [];
            end
            if amm && p > 0
                h_val = double(subs(h, syX, xk_s));
                if any(abs(h_val) > 1e-7), amm = false; end
            end

            if ~amm
                stato_punti(k) = "NON_AMM";
                if m > 0, cand_l(k, :) = sym(nan(1, m)); end
                if p > 0, cand_m(k, :) = sym(nan(1, p)); end
                continue;
            end

            if m > 0
                idx_att = find(abs(g_val) <= 1e-7);
            else
                idx_att = [];
            end

            rhs_s = simplify(-subs(grad_f, syX, xk_s));
            M_s = sym([]);
            for ii = 1:length(idx_att)
                M_s = [M_s, simplify(subs(grad_g(:, idx_att(ii)), syX, xk_s))]; %#ok<AGROW>
            end
            for j = 1:p
                M_s = [M_s, simplify(subs(grad_h(:, j), syX, xk_s))]; %#ok<AGROW>
            end

            if isempty(M_s)
                if norm(double(rhs_s)) <= 1e-7
                    stato_punti(k) = "OK";
                else
                    stato_punti(k) = "NO_LKKT";
                    if m > 0, cand_l(k, :) = sym(nan(1, m)); end
                    if p > 0, cand_m(k, :) = sym(nan(1, p)); end
                end
            else
                M_n = double(M_s);
                rhs_n = double(rhs_s);
                rM = rank(M_n, 1e-7);
                rAug = rank([M_n, rhs_n], 1e-7);

                if rM < rAug
                    if rM < size(M_n, 2)
                        stato_punti(k) = "NO_LKKT_NON_REG";
                    else
                        stato_punti(k) = "NO_LKKT";
                    end
                    if m > 0, cand_l(k, :) = sym(nan(1, m)); end
                    if p > 0, cand_m(k, :) = sym(nan(1, p)); end
                else
                    stato_punti(k) = "OK";
                    if rM == size(M_n, 2)
                        if size(M_s, 1) == size(M_s, 2)
                            mult_s = simplify(M_s \ rhs_s);
                        else
                            mult_s = simplify((M_s.' * M_s) \ (M_s.' * rhs_s));
                        end
                    else
                        mult_n = pinv(M_n) * rhs_n;
                        mult_s = sym(zeros(length(mult_n), 1));
                        for idx_m = 1:length(mult_n)
                            mult_s(idx_m) = numToExactSym(mult_n(idx_m));
                        end
                    end

                    lk_s = sym(zeros(m, 1));
                    for ii = 1:length(idx_att)
                        lk_s(idx_att(ii)) = mult_s(ii);
                    end
                    if m > 0, cand_l(k, :) = lk_s.'; end
                    if p > 0, cand_m(k, :) = mult_s(length(idx_att)+1:end).'; end
                end
            end
        end
    else
        eqs = (gradL == 0);
        for i = 1:m, eqs = [eqs; syL(i) * g(i) == 0]; end %#ok<AGROW>
        for j = 1:p, eqs = [eqs; h(j) == 0]; end %#ok<AGROW>

        fprintf('\n--- 3. SISTEMA LKKT (RISOLUZIONE AUTOMATICA) ---\n');
        fprintf('L(x, λ, μ) = %s\n', string(L));
        for i = 1:length(eqs)
            fprintf('   (%d) %s\n', i, string(eqs(i)));
        end
        if m > 0, fprintf('   + vincoli di ammissibilità g_i(x) <= 0\n'); end

        all_vars = [syX; syL; syM];
        sol_raw = solve(eqs, all_vars, 'Real', true);

        if length(all_vars) == 1
            sol = struct();
            sol.(char(all_vars(1))) = sol_raw;
        else
            sol = sol_raw;
        end

        first_field = char(all_vars(1));
        if isstruct(sol) && isfield(sol, first_field) && ~isempty(sol.(first_field))
            n_raw = length(sol.(first_field));
            seen_num = [];
            for k = 1:n_raw
                xk_s = sym(zeros(n, 1));
                for i = 1:n, xk_s(i) = simplify(sol.(char(syX(i)))(k)); end
                lk_s = sym(zeros(m, 1));
                for i = 1:m, lk_s(i) = simplify(sol.(char(syL(i)))(k)); end
                mk_s = sym(zeros(p, 1));
                for j = 1:p, mk_s(j) = simplify(sol.(char(syM(j)))(k)); end

                try
                    xk_n = double(xk_s); lk_n = double(lk_s); mk_n = double(mk_s);
                catch
                    continue;
                end
                if any(~isfinite(xk_n)) || any(~isreal(xk_n)) || any(~isfinite(lk_n)) || any(~isfinite(mk_n))
                    continue;
                end
                if m > 0 && any(double(subs(g, syX, xk_s)) > 1e-7), continue; end
                if p > 0 && any(abs(double(subs(h, syX, xk_s))) > 1e-7), continue; end

                vec_check = [xk_n; lk_n; mk_n].';
                is_dup = false;
                for r = 1:size(seen_num, 1)
                    if norm(seen_num(r, :) - vec_check) < 1e-6
                        is_dup = true; break;
                    end
                end
                if is_dup, continue; end

                seen_num = [seen_num; vec_check]; %#ok<AGROW>
                cand_x = [cand_x; xk_s.']; %#ok<AGROW>
                if m > 0, cand_l = [cand_l; lk_s.']; end %#ok<AGROW>
                if p > 0, cand_m = [cand_m; mk_s.']; end %#ok<AGROW>
                stato_punti(end+1, 1) = "OK"; %#ok<AGROW>
            end
        end
    end

    n_sol = size(cand_x, 1);
    res = struct('x', cand_x, 'l', cand_l, 'm', cand_m, 'fo', sym([]), ...
                 'motivazioni', strings(0, 1), 'tabella', table(), 'direzioni', []);

    if n_sol > 0
        % =================================================================
        % 3) CLASSIFICAZIONE LOCALE E MOTIVAZIONI PER OGNI PUNTO
        % =================================================================
        fo_sym = sym(zeros(n_sol, 1));
        fo_num = zeros(n_sol, 1);
        max_loc = strings(n_sol, 1);
        min_loc = strings(n_sol, 1);
        max_glob = strings(n_sol, 1);
        min_glob = strings(n_sol, 1);
        sella = strings(n_sol, 1);
        motivazioni = strings(n_sol, 1);
        licq_punti = false(n_sol, 1);
        is_cand_min = false(n_sol, 1);
        is_cand_max = false(n_sol, 1);
        dettagli = struct([]);

        for k = 1:n_sol
            xk_s = cand_x(k, :).';
            fo_sym(k) = simplify(subs(f, syX, xk_s));
            fo_num(k) = double(fo_sym(k));

            dettagli(k).xk_s = xk_s;
            dettagli(k).stato = stato_punti(k);
            dettagli(k).lk_s = sym([]);
            dettagli(k).mk_s = sym([]);
            dettagli(k).idx_att = [];
            dettagli(k).HL_s = sym([]);
            dettagli(k).Z_strict_s = sym([]);

            if stato_punti(k) == "NON_AMM"
                min_loc(k) = "NO"; max_loc(k) = "NO"; sella(k) = "NO";
                motivazioni(k) = "Punto NON ammissibile (viola almeno un vincolo di D): va scartato.";
                continue;
            end

            if m > 0
                g_val = double(subs(g, syX, xk_s));
                idx_att = find(abs(g_val) <= 1e-7);
            else
                idx_att = [];
            end
            dettagli(k).idx_att = idx_att;

            if stato_punti(k) == "NO_LKKT"
                min_loc(k) = "NO"; max_loc(k) = "NO"; sella(k) = "NO";
                motivazioni(k) = "Punto ammissibile e regolare (LICQ soddisfatta), ma il sistema LKKT (∇f + Σ λ_i ∇g_i + Σ μ_j ∇h_j = 0) è IMPOSSIBILE: non soddisfa le condizioni necessarie del 1° ordine => non è né minimo né massimo.";
                continue;
            end

            if stato_punti(k) == "NO_LKKT_NON_REG"
                min_loc(k) = "DA VERIF."; max_loc(k) = "DA VERIF."; sella(k) = "DA VERIF.";
                motivazioni(k) = "Punto ammissibile con sistema LKKT impossibile, MA la LICQ è VIOLATA nel punto (gradienti attivi linearmente dipendenti): le condizioni KKT NON sono necessarie, quindi il punto potrebbe comunque essere ottimo -> studiare f direttamente in un intorno.";
                continue;
            end

            if m > 0, lk_s = cand_l(k, :).'; lk_n = double(lk_s); else, lk_s = sym([]); lk_n = []; end
            if p > 0, mk_s = cand_m(k, :).'; else, mk_s = sym([]); end

            J_all_s = sym([]);
            J_strict_s = sym([]);
            J_zero_s = sym([]);

            for j = 1:p
                row_h = simplify(subs(grad_h(:, j), syX, xk_s)).';
                J_all_s = [J_all_s; row_h]; %#ok<AGROW>
                J_strict_s = [J_strict_s; row_h]; %#ok<AGROW>
            end
            for ii = 1:length(idx_att)
                idx_i = idx_att(ii);
                row_g = simplify(subs(grad_g(:, idx_i), syX, xk_s)).';
                J_all_s = [J_all_s; row_g]; %#ok<AGROW>
                if abs(lk_n(idx_i)) > 1e-8
                    J_strict_s = [J_strict_s; row_g]; %#ok<AGROW>
                else
                    J_zero_s = [J_zero_s; row_g]; %#ok<AGROW>
                end
            end

            if isempty(J_all_s)
                licq_ok = true;
            else
                J_all_n = double(J_all_s);
                licq_ok = (rank(J_all_n, 1e-8) == size(J_all_n, 1));
            end
            licq_punti(k) = licq_ok;

            HL_s = subs(HL_general, syX, xk_s);
            if m > 0, HL_s = subs(HL_s, syL, lk_s); end
            if p > 0, HL_s = subs(HL_s, syM, mk_s); end
            HL_s = simplify(HL_s);
            HL_n = double(HL_s);
            HL_n = (HL_n + HL_n') / 2;

            [Z_strict_s, Z_strict_n] = calcolaSpazioTangente(J_strict_s, n);
            [~, Z_all_n] = calcolaSpazioTangente(J_all_s, n);
            J_zero_n = double(J_zero_s);

            has_pos = any(lk_n > 1e-8);
            has_neg = any(lk_n < -1e-8);
            discordi = has_pos && has_neg;
            is_cand_min(k) = ~has_neg;
            is_cand_max(k) = ~has_pos;

            if ~licq_ok && ~(prob_min_conv && is_cand_min(k)) && ~(prob_max_conc && is_cand_max(k))
                min_loc(k) = "DA VERIF."; max_loc(k) = "DA VERIF."; sella(k) = "DA VERIF.";
                motivazioni(k) = "LICQ NON soddisfatta nel punto (gradienti dei vincoli attivi linearmente dipendenti): i moltiplicatori non sono unici, classificare con studio diretto di f in un intorno.";
            elseif discordi
                min_loc(k) = "NO"; max_loc(k) = "NO"; sella(k) = "SI";
                motivazioni(k) = "Dominio qualificato (LICQ soddisfatta), ma moltiplicatori λ di segno DISCORDE (almeno un λ_i > 0 e un λ_j < 0): non soddisfa le condizioni necessarie KKT né per il minimo né per il massimo => SELLA.";
            elseif is_cand_min(k) && ~is_cand_max(k)
                max_loc(k) = "NO";
                if prob_min_conv
                    min_loc(k) = "SI"; sella(k) = "NO";
                    motivazioni(k) = "Problema di minimo convesso (f convessa su D convesso) e tutti λ_i >= 0 (KKT per il minimo) => per la condizione sufficiente di convessità è MINIMO GLOBALE (e quindi locale).";
                else
                    [esito2, nota2] = testSecondoOrdine(HL_n, Z_strict_n, Z_all_n, J_zero_n, 'min');
                    if strcmp(esito2, 'OK')
                        min_loc(k) = "SI"; sella(k) = "NO";
                        motivazioni(k) = "Dominio qualificato, tutti λ_i >= 0 (KKT per il minimo) e " + nota2 + " => MINIMO LOCALE.";
                    elseif strcmp(esito2, 'SELLA')
                        min_loc(k) = "NO"; sella(k) = "SI";
                        motivazioni(k) = "Dominio qualificato e tutti λ_i >= 0 (KKT per il minimo, ma con λ_i > 0 non è massimo). Tuttavia " + nota2 + " (fallisce la condizione necessaria del 2° ordine per il minimo) => SELLA.";
                    else
                        min_loc(k) = "DA VERIF."; sella(k) = "DA VERIF.";
                        motivazioni(k) = "Tutti λ_i >= 0 (KKT per il minimo), ma " + nota2 + " (test del 2° ordine inconclusivo).";
                    end
                end
            elseif is_cand_max(k) && ~is_cand_min(k)
                min_loc(k) = "NO";
                if prob_max_conc
                    max_loc(k) = "SI"; sella(k) = "NO";
                    motivazioni(k) = "Problema di massimo concavo (f concava su D convesso) e tutti λ_i <= 0 (KKT per il massimo) => per la condizione sufficiente di concavità è MASSIMO GLOBALE (e quindi locale).";
                else
                    [esito2, nota2] = testSecondoOrdine(HL_n, Z_strict_n, Z_all_n, J_zero_n, 'max');
                    if strcmp(esito2, 'OK')
                        max_loc(k) = "SI"; sella(k) = "NO";
                        motivazioni(k) = "Dominio qualificato, tutti λ_i <= 0 (KKT per il massimo) e " + nota2 + " => MASSIMO LOCALE.";
                    elseif strcmp(esito2, 'SELLA')
                        max_loc(k) = "NO"; sella(k) = "SI";
                        motivazioni(k) = "Dominio qualificato e tutti λ_i <= 0 (KKT per il massimo, ma con λ_i < 0 non è minimo). Tuttavia " + nota2 + " (fallisce la condizione necessaria del 2° ordine per il massimo) => SELLA.";
                    else
                        max_loc(k) = "DA VERIF."; sella(k) = "DA VERIF.";
                        motivazioni(k) = "Tutti λ_i <= 0 (KKT per il massimo), ma " + nota2 + " (test del 2° ordine inconclusivo).";
                    end
                end
            else
                if prob_min_conv && ~prob_max_conc
                    min_loc(k) = "SI"; max_loc(k) = "NO"; sella(k) = "NO";
                    motivazioni(k) = "Tutti λ_i = 0 (∇L = 0) su problema di minimo convesso => MINIMO GLOBALE (e locale).";
                elseif prob_max_conc && ~prob_min_conv
                    max_loc(k) = "SI"; min_loc(k) = "NO"; sella(k) = "NO";
                    motivazioni(k) = "Tutti λ_i = 0 (∇L = 0) su problema di massimo concavo => MASSIMO GLOBALE (e locale).";
                else
                    [es_min, nota_min] = testSecondoOrdine(HL_n, Z_strict_n, Z_all_n, J_zero_n, 'min');
                    [es_max, nota_max] = testSecondoOrdine(HL_n, Z_strict_n, Z_all_n, J_zero_n, 'max');
                    if strcmp(es_min, 'OK')
                        min_loc(k) = "SI"; max_loc(k) = "NO"; sella(k) = "NO";
                        motivazioni(k) = "Tutti λ_i = 0 (punto stazionario) e " + nota_min + " => MINIMO LOCALE.";
                    elseif strcmp(es_max, 'OK')
                        max_loc(k) = "SI"; min_loc(k) = "NO"; sella(k) = "NO";
                        motivazioni(k) = "Tutti λ_i = 0 (punto stazionario) e " + nota_max + " => MASSIMO LOCALE.";
                    elseif strcmp(es_min, 'SELLA') && strcmp(es_max, 'SELLA')
                        min_loc(k) = "NO"; max_loc(k) = "NO"; sella(k) = "SI";
                        motivazioni(k) = "Tutti λ_i = 0, ma l'Hessiana della Lagrangiana sullo spazio tangente è indefinita (esistono sia direzioni di crescita sia di decrescita) => SELLA.";
                    else
                        min_loc(k) = "DA VERIF."; max_loc(k) = "DA VERIF."; sella(k) = "DA VERIF.";
                        motivazioni(k) = "Tutti λ_i = 0, Hessiana semidefinita (test del 2° ordine inconclusivo).";
                    end
                end
            end

            dettagli(k).lk_s = lk_s;
            dettagli(k).mk_s = mk_s;
            dettagli(k).HL_s = HL_s;
            dettagli(k).Z_strict_s = Z_strict_s;
        end

        % =================================================================
        % 4) CLASSIFICAZIONE GLOBALE (CONVESSITÀ / WEIERSTRASS)
        % =================================================================
        idx_ok = find(stato_punti == "OK");
        idx_amm = find(stato_punti ~= "NON_AMM");
        has_non_reg_amm = any(stato_punti == "NO_LKKT_NON_REG");
        regolarita_ok = D_qualificato_globale && ~has_non_reg_amm && all(licq_punti(idx_ok));

        idx_min_poss = find(stato_punti == "OK" & min_loc ~= "NO");
        idx_max_poss = find(stato_punti == "OK" & max_loc ~= "NO");

        val_min_glob = inf;
        if ~isempty(idx_min_poss), val_min_glob = min(fo_num(idx_min_poss)); end
        val_max_glob = -inf;
        if ~isempty(idx_max_poss), val_max_glob = max(fo_num(idx_max_poss)); end

        for k = 1:n_sol
            if stato_punti(k) == "NON_AMM" || stato_punti(k) == "NO_LKKT"
                min_glob(k) = "NO"; max_glob(k) = "NO"; continue;
            elseif stato_punti(k) == "NO_LKKT_NON_REG"
                if any(fo_num(idx_amm) < fo_num(k) - 1e-7), min_glob(k) = "NO"; else, min_glob(k) = "DA VERIF."; end
                if any(fo_num(idx_amm) > fo_num(k) + 1e-7), max_glob(k) = "NO"; else, max_glob(k) = "DA VERIF."; end
                continue;
            end

            % --- MINIMO GLOBALE ---
            if min_loc(k) == "NO"
                min_glob(k) = "NO";
            elseif prob_min_conv && is_cand_min(k)
                min_glob(k) = "SI";
            elseif is_compatto && regolarita_ok
                if abs(fo_num(k) - val_min_glob) <= 1e-7 && ~any(fo_num(idx_amm) < fo_num(k) - 1e-7)
                    min_glob(k) = "SI"; min_loc(k) = "SI"; sella(k) = "NO";
                    nota_man = "";
                    if usati_punti_manuali
                        nota_man = " (assumendo che la lista includa tutti i punti LKKT)";
                    end
                    motivazioni(k) = motivazioni(k) + " Inoltre D è compatto e qualificato (Weierstrass): tra i candidati assume il valore minimo f = " + string(fo_sym(k)) + nota_man + " => MINIMO GLOBALE.";
                else
                    min_glob(k) = "NO";
                    motivazioni(k) = motivazioni(k) + " Non è minimo globale perché esiste un altro punto ammissibile con f inferiore.";
                end
            else
                if any(fo_num(idx_amm) < fo_num(k) - 1e-7)
                    min_glob(k) = "NO";
                else
                    min_glob(k) = "DA VERIF.";
                    if ~is_compatto
                        motivazioni(k) = motivazioni(k) + " Globalità da verificare (compattezza di D non garantita).";
                    else
                        motivazioni(k) = motivazioni(k) + " Globalità da verificare (regolarità globale di D non garantita ovunque).";
                    end
                end
            end

            % --- MASSIMO GLOBALE ---
            if max_loc(k) == "NO"
                max_glob(k) = "NO";
            elseif prob_max_conc && is_cand_max(k)
                max_glob(k) = "SI";
            elseif is_compatto && regolarita_ok
                if abs(fo_num(k) - val_max_glob) <= 1e-7 && ~any(fo_num(idx_amm) > fo_num(k) + 1e-7)
                    max_glob(k) = "SI"; max_loc(k) = "SI"; sella(k) = "NO";
                    nota_man = "";
                    if usati_punti_manuali
                        nota_man = " (assumendo che la lista includa tutti i punti LKKT)";
                    end
                    motivazioni(k) = motivazioni(k) + " Inoltre D è compatto e qualificato (Weierstrass): tra i candidati assume il valore massimo f = " + string(fo_sym(k)) + nota_man + " => MASSIMO GLOBALE.";
                else
                    max_glob(k) = "NO";
                    motivazioni(k) = motivazioni(k) + " Non è massimo globale perché esiste un altro punto ammissibile con f superiore.";
                end
            else
                if any(fo_num(idx_amm) > fo_num(k) + 1e-7)
                    max_glob(k) = "NO";
                else
                    max_glob(k) = "DA VERIF.";
                    if ~is_compatto
                        motivazioni(k) = motivazioni(k) + " Globalità da verificare (compattezza di D non garantita).";
                    else
                        motivazioni(k) = motivazioni(k) + " Globalità da verificare (regolarità globale di D non garantita ovunque).";
                    end
                end
            end
        end

        % =================================================================
        % 5) STAMPA DETTAGLIATA PER OGNI PUNTO (CON MOTIVAZIONI D'ESAME)
        % =================================================================
        fprintf('\n--- 4. ANALISI E MOTIVAZIONI PER OGNI PUNTO ---\n');
        for k = 1:n_sol
            fprintf('\n[Punto %d] x = %s   |  f(x) = %s (%.4f)\n', ...
                k, formatVecSym(dettagli(k).xk_s), string(fo_sym(k)), fo_num(k));

            if dettagli(k).stato == "OK"
                if isempty(dettagli(k).idx_att)
                    att_str = 'nessuno (punto interno)';
                else
                    att_str = sprintf('[%s]', join(string(dettagli(k).idx_att(:)'), ', '));
                end
                fprintf('   Vincoli attivi g: %s | LICQ: %s\n', att_str, ternaryStr(licq_punti(k), 'SI', 'NO'));
                if m > 0, fprintf('   λ = %s\n', formatVecSym(dettagli(k).lk_s)); end
                if p > 0, fprintf('   μ = %s\n', formatVecSym(dettagli(k).mk_s)); end
                fprintf('   ∇²_xx L(x,λ,μ) = %s\n', formatMatSym(dettagli(k).HL_s));
                if ~isempty(dettagli(k).Z_strict_s) && size(dettagli(k).Z_strict_s, 2) < n
                    fprintf('   Base spazio tangente T_+: colonne di %s\n', formatMatSym(dettagli(k).Z_strict_s));
                end
            end
            fprintf('   MOTIVAZIONE: %s\n', motivazioni(k));
        end

        % =================================================================
        % 6) TABELLA RIASSUNTIVA TASSATIVA (FORMATO SOLUZIONE D'ESAME)
        % =================================================================
        col_x = strings(n_sol, 1);
        col_l = strings(n_sol, 1);
        col_m = strings(n_sol, 1);
        col_f = strings(n_sol, 1);

        for k = 1:n_sol
            col_x(k) = formatVecSym(dettagli(k).xk_s);
            col_f(k) = string(fo_sym(k));

            if dettagli(k).stato == "NON_AMM"
                col_l(k) = "NON AMM."; col_m(k) = "NON AMM.";
            elseif dettagli(k).stato == "NO_LKKT"
                col_l(k) = "NON LKKT"; col_m(k) = "NON LKKT";
            elseif dettagli(k).stato == "NO_LKKT_NON_REG"
                col_l(k) = "LICQ VIOL."; col_m(k) = "LICQ VIOL.";
            else
                if m > 0, col_l(k) = formatVecSym(dettagli(k).lk_s); else, col_l(k) = "-"; end
                if p > 0, col_m(k) = formatVecSym(dettagli(k).mk_s); else, col_m(k) = "-"; end
            end
        end

        tab = table();
        tab.('Soluzioni_LKKT') = categorical(col_x);
        tab.('lambda') = categorical(col_l);
        tab.('mu') = categorical(col_m);
        tab.('f_x') = categorical(col_f);
        tab.('Max_Globale') = categorical(max_glob);
        tab.('Max_Locale') = categorical(max_loc);
        tab.('Min_Globale') = categorical(min_glob);
        tab.('Min_Locale') = categorical(min_loc);
        tab.('Sella') = categorical(sella);

        fprintf('\n===================== TABELLA RIASSUNTIVA LKKT =====================\n');
        disp(tab);

        res.fo = fo_sym;
        res.motivazioni = motivazioni;
        res.tabella = tab;
    else
        fprintf('\nNessuna soluzione LKKT ammissibile trovata.\n');
    end

    % =====================================================================
    % 7) RICERCA DIREZIONI AMMISSIBILI DI ASCESA E DISCESA IN x_dir
    % =====================================================================
    if ~isempty(x_dir)
        res.direzioni = analizzaDirezioni(f, g, h, grad_f, grad_g, grad_h, is_lin_g, syX, x_dir);
    end
end

% =========================================================================
% ANALISI DIREZIONI AMMISSIBILI DI ASCESA E DISCESA
% =========================================================================

function dir_info = analizzaDirezioni(f, g, h, grad_f, grad_g, grad_h, is_lin_g, syX, x_dir_raw)
    n = length(syX);
    m = length(g);
    p = length(h);

    if numel(x_dir_raw) ~= n
        error('x_dir deve essere un singolo punto con %d coordinate.', n);
    end

    x0_s = convertiPuntiSym(x_dir_raw, n).';
    syD = sym('d', [n, 1]);

    fprintf('=========================================================================\n');
    fprintf(' DIREZIONI AMMISSIBILI DI ASCESA E DISCESA IN x0 = %s\n', formatVecSym(x0_s));
    fprintf('=========================================================================\n');

    dir_info = struct('punto', x0_s, 'ascesa', sym([]), 'discesa', sym([]), ...
                      'esiste_ascesa', false, 'esiste_discesa', false);

    if m > 0
        g_val = double(subs(g, syX, x0_s));
        if any(g_val > 1e-7)
            fprintf('ATTENZIONE: il punto %s NON appartiene al dominio D!\n', formatVecSym(x0_s));
            return;
        end
        idx_att = find(abs(g_val) <= 1e-7);
    else
        idx_att = [];
    end

    if p > 0
        h_val = double(subs(h, syX, x0_s));
        if any(abs(h_val) > 1e-7)
            fprintf('ATTENZIONE: il punto %s NON soddisfa i vincoli h(x) = 0!\n', formatVecSym(x0_s));
            return;
        end
    end

    gf_s = simplify(subs(grad_f, syX, x0_s));
    gf_n = double(gf_s);

    A_att_s = sym([]);
    A_att_n = zeros(0, n);
    is_lin_att = false(length(idx_att), 1);
    for r = 1:length(idx_att)
        i = idx_att(r);
        gi_s = simplify(subs(grad_g(:, i), syX, x0_s)).';
        A_att_s = [A_att_s; gi_s]; %#ok<AGROW>
        A_att_n = [A_att_n; double(gi_s)]; %#ok<AGROW>
        is_lin_att(r) = is_lin_g(i);
    end

    A_eq_s = sym([]);
    A_eq_n = zeros(0, n);
    for j = 1:p
        hj_s = simplify(subs(grad_h(:, j), syX, x0_s)).';
        A_eq_s = [A_eq_s; hj_s]; %#ok<AGROW>
        A_eq_n = [A_eq_n; double(hj_s)]; %#ok<AGROW>
    end

    fprintf('∇f(x0) = %s   ==>   ∇f(x0)^T d = %s\n', formatVecSym(gf_s), string(simplify(gf_s.' * syD)));
    if isempty(idx_att) && p == 0
        fprintf('Vincoli attivi: nessuno (punto interno -> ogni direzione d != 0 è ammissibile).\n');
    else
        fprintf('Condizioni di ammissibilità (1° ordine):\n');
        for r = 1:length(idx_att)
            i = idx_att(r);
            tipo_g = ternaryStr(is_lin_att(r), 'lineare', 'non lineare');
            fprintf('   g_%d attivo (%s): ∇g_%d(x0) = %s  ==>  %s <= 0\n', ...
                i, tipo_g, i, formatVecSym(A_att_s(r, :).'), string(simplify(A_att_s(r, :) * syD)));
        end
        for j = 1:p
            fprintf('   h_%d attivo: ∇h_%d(x0) = %s  ==>  %s = 0\n', ...
                j, j, formatVecSym(A_eq_s(j, :).'), string(simplify(A_eq_s(j, :) * syD)));
        end
    end

    [ok_asc, d_asc, dett_asc, motivo_no_asc] = cercaDirezione( ...
        'ascesa', f, g, h, idx_att, is_lin_att, syX, x0_s, gf_n, A_att_n, A_eq_n, A_att_s, gf_s);

    fprintf('\n-> DIREZIONE AMMISSIBILE DI ASCESA:\n');
    if ok_asc
        dir_info.esiste_ascesa = true;
        dir_info.ascesa = d_asc;
        fprintf('   ESISTE: d = %s\n', formatVecSym(d_asc));
        if ~isempty(dett_asc.g_check)
            fprintf('   Verifica ammissibilità: %s\n', join(dett_asc.g_check(:)', '  |  '));
        else
            fprintf('   Verifica ammissibilità: punto interno (qualsiasi direzione è ammissibile)\n');
        end
        fprintf('   Verifica ascesa:        %s\n', dett_asc.f_check);
    else
        fprintf('   NON ESISTE.\n');
        fprintf('   Motivo: %s\n', motivo_no_asc);
    end

    [ok_disc, d_disc, dett_disc, motivo_no_disc] = cercaDirezione( ...
        'discesa', f, g, h, idx_att, is_lin_att, syX, x0_s, gf_n, A_att_n, A_eq_n, A_att_s, gf_s);

    fprintf('\n-> DIREZIONE AMMISSIBILE DI DISCESA:\n');
    if ok_disc
        dir_info.esiste_discesa = true;
        dir_info.discesa = d_disc;
        fprintf('   ESISTE: d = %s\n', formatVecSym(d_disc));
        if ~isempty(dett_disc.g_check)
            fprintf('   Verifica ammissibilità: %s\n', join(dett_disc.g_check(:)', '  |  '));
        else
            fprintf('   Verifica ammissibilità: punto interno (qualsiasi direzione è ammissibile)\n');
        end
        fprintf('   Verifica discesa:       %s\n', dett_disc.f_check);
    else
        fprintf('   NON ESISTE.\n');
        fprintf('   Motivo: %s\n', motivo_no_disc);
    end
    fprintf('=========================================================================\n');
end

function [trovata, d_best, dett_best, motivo_no] = cercaDirezione( ...
        tipo, f, g, h, idx_att, is_lin_att, syX, x0_s, gf_n, A_att_n, A_eq_n, A_att_s, gf_s)

    n = length(syX);
    k_att = length(idx_att);
    p = length(h);
    sigma = ternaryNum(strcmp(tipo, 'discesa'), 1, -1);
    opts_lp = optimoptions('linprog', 'Display', 'none');

    trovata = false;
    d_best = sym([]);
    dett_best = struct();
    motivo_no = "";

    C_int = generaVettoriSemplici(n);

    % STADIO 1: vettore intero pulito con stretto margine
    for pass = 1:2
        for r = 1:size(C_int, 1)
            d_n = C_int(r, :).';
            if sigma * (gf_n.' * d_n) >= -1e-8, continue; end
            if p > 0 && norm(A_eq_n * d_n) > 1e-8, continue; end
            if k_att > 0
                vals_g = A_att_n * d_n;
                if pass == 1
                    if any(vals_g >= -1e-8), continue; end
                else
                    if any(vals_g(~is_lin_att) >= -1e-8) || any(vals_g(is_lin_att) > 1e-8), continue; end
                end
            end
            d_s = sym(d_n);
            [ok_amm, ok_dir, dett] = verificaDirezioneEsatta(f, g, h, idx_att, syX, x0_s, d_s, tipo);
            if ok_amm && ok_dir
                trovata = true; d_best = d_s; dett_best = dett; return;
            end
        end
    end

    % STADIO 2: LP per direzioni interne a coni stretti
    A_lp = zeros(k_att + 1, n + 1);
    for r = 1:k_att
        A_lp(r, 1:n) = A_att_n(r, :);
        if ~is_lin_att(r), A_lp(r, n+1) = 1; end
    end
    A_lp(k_att + 1, 1:n) = sigma * gf_n.';
    A_lp(k_att + 1, n + 1) = 1;
    b_lp = zeros(k_att + 1, 1);

    Aeq_lp = []; beq_lp = [];
    if p > 0
        Aeq_lp = [A_eq_n, zeros(p, 1)];
        beq_lp = zeros(p, 1);
    end
    lb = [-ones(n, 1); 0];
    ub = [ ones(n, 1); 1];
    c_lp = [zeros(n, 1); -1];

    [z_opt, ~, ef] = linprog(c_lp, A_lp, b_lp, Aeq_lp, beq_lp, lb, ub, opts_lp);
    if ef == 1 && ~isempty(z_opt) && z_opt(n + 1) > 1e-7
        d_s = cleanDirSym(z_opt(1:n));
        [ok_amm, ok_dir, dett] = verificaDirezioneEsatta(f, g, h, idx_att, syX, x0_s, d_s, tipo);
        if ~(ok_amm && ok_dir)
            d_s = sym(z_opt(1:n) / max(abs(z_opt(1:n))), 'r');
            [ok_amm, ok_dir, dett] = verificaDirezioneEsatta(f, g, h, idx_att, syX, x0_s, d_s, tipo);
        end
        if ok_amm && ok_dir
            trovata = true; d_best = d_s; dett_best = dett; return;
        end
    end

    % STADIO 3: Cono necessario del 1° ordine + verifica ordini superiori / tangenti
    A_cone = [A_att_n; sigma * gf_n.'];
    b_cone = zeros(size(A_cone, 1), 1);
    beq_cone = zeros(p, 1);

    has_nonzero_cone = false;
    cand_list = {};

    for j = 1:n
        e = zeros(n, 1); e(j) = 1;
        for sgn = [-1, 1]
            [d_ext, fval, ef_c] = linprog(sgn * e, A_cone, b_cone, A_eq_n, beq_cone, -ones(n, 1), ones(n, 1), opts_lp);
            if ef_c == 1 && ~isempty(d_ext) && fval < -1e-7 && norm(d_ext) > 1e-7
                has_nonzero_cone = true;
                cand_list{end+1} = cleanDirSym(d_ext); %#ok<AGROW>
            end
        end
    end

    if ~has_nonzero_cone
        segno_txt = ternaryStr(strcmp(tipo, 'discesa'), '∇f(x0)^T d <= 0', '∇f(x0)^T d >= 0');
        motivo_no = sprintf('il sistema delle condizioni necessarie del 1° ordine (∇g_i(x0)^T d <= 0 e %s) ammette come unica soluzione d = %s.', ...
            segno_txt, formatVecSym(sym(zeros(n, 1))));
        return;
    end

    cand_prior = {};
    for r = 1:size(C_int, 1)
        d_n = C_int(r, :).';
        if all(A_cone * d_n <= 1e-8) && (p == 0 || norm(A_eq_n * d_n) <= 1e-8)
            cand_prior{end+1} = sym(d_n); %#ok<AGROW>
        end
    end

    if n == 2
        for r = 1:k_att
            v_tan = simplify([-A_att_s(r, 2); A_att_s(r, 1)]);
            if norm(double(v_tan)) > 1e-10
                cand_prior{end+1} = v_tan; %#ok<AGROW>
                cand_prior{end+1} = -v_tan; %#ok<AGROW>
            end
        end
        if norm(gf_n) > 1e-10
            v_tan_f = simplify([-gf_s(2); gf_s(1)]);
            cand_prior{end+1} = v_tan_f; %#ok<AGROW>
            cand_prior{end+1} = -v_tan_f; %#ok<AGROW>
        end
    end

    try
        Hf0 = double(subs(hessian(f, syX), syX, x0_s));
        Hf0 = (Hf0 + Hf0') / 2;
        [V_h, ~] = eig(Hf0);
        for j = 1:size(V_h, 2)
            for sgn = [1, -1]
                v_e = sgn * V_h(:, j);
                if all(A_cone * v_e <= 1e-7) && (p == 0 || norm(A_eq_n * v_e) <= 1e-7)
                    cand_list{end+1} = cleanDirSym(v_e); %#ok<AGROW>
                end
            end
        end
    catch
    end

    tutti_cand = [cand_prior, cand_list];
    fail_amm_esempio = "";
    fail_dir_esempio = "";
    esiste_amm = false;

    for idx_c = 1:length(tutti_cand)
        d_s = tutti_cand{idx_c};
        if norm(double(d_s)) < 1e-10, continue; end
        [ok_amm, ok_dir, dett] = verificaDirezioneEsatta(f, g, h, idx_att, syX, x0_s, d_s, tipo);
        if ok_amm && ok_dir
            trovata = true; d_best = d_s; dett_best = dett; return;
        end
        if ~ok_amm && fail_amm_esempio == ""
            fail_amm_esempio = sprintf('es. d = %s -> %s', formatVecSym(d_s), dett.motivo_fail);
        elseif ok_amm
            esiste_amm = true;
            if fail_dir_esempio == ""
                fail_dir_esempio = sprintf('es. d = %s -> %s', formatVecSym(d_s), dett.motivo_fail);
            end
        end
    end

    if ~esiste_amm && fail_amm_esempio ~= ""
        motivo_no = "le uniche direzioni compatibili con il 1° ordine sono tangenti ai vincoli attivi ma escono subito da D al 2° ordine (" + ...
            fail_amm_esempio + "). Nota: se il punto è una sella, l'ascesa/discesa avviene lungo la curva del vincolo, non lungo una semiretta.";
    elseif fail_dir_esempio ~= ""
        motivo_no = "lungo le direzioni ammissibili compatibili col 1° ordine f non " + ...
            ternaryStr(strcmp(tipo, 'discesa'), 'decresce', 'cresce') + " nemmeno agli ordini successivi (" + fail_dir_esempio + ").";
    else
        motivo_no = "nessuna direzione rettilinea ammissibile trovata.";
    end
end

function [ok_amm, ok_dir, dettaglio] = verificaDirezioneEsatta(f, g, h, idx_att, syX, x0_s, d_s, tipo)
    syms t;
    ok_amm = true;
    ok_dir = false;
    dettaglio = struct('g_check', strings(0, 1), 'f_check', "", 'motivo_fail', "");

    for r = 1:length(idx_att)
        i = idx_att(r);
        psi = simplify(expand(subs(g(i), syX, x0_s + t * d_s)));
        [segno, ord, val_s] = segnoPrimoTermineNonNullo(psi, t);
        if segno > 0
            ok_amm = false;
            dettaglio.motivo_fail = sprintf('g_%d(x0 + t*d) = %s > 0 per t > 0 (esce da D)', i, string(psi));
            return;
        end
        if ord == 1
            dettaglio.g_check(end+1, 1) = sprintf('∇g_%d(x0)^T d = %s < 0', i, string(val_s));
        elseif segno == 0
            dettaglio.g_check(end+1, 1) = sprintf('g_%d(x0 + t*d) = 0 (rimane sul vincolo)', i);
        else
            dettaglio.g_check(end+1, 1) = sprintf('g_%d(x0 + t*d) = %s < 0 per t > 0', i, string(psi));
        end
    end

    for j = 1:length(h)
        psih = simplify(expand(subs(h(j), syX, x0_s + t * d_s)));
        if ~isequal(psih, sym(0))
            ok_amm = false;
            dettaglio.motivo_fail = sprintf('h_%d(x0 + t*d) = %s != 0 (esce dal vincolo)', j, string(psih));
            return;
        end
        dettaglio.g_check(end+1, 1) = sprintf('h_%d(x0 + t*d) = 0', j);
    end

    phi_diff = simplify(expand(subs(f, syX, x0_s + t * d_s) - subs(f, syX, x0_s)));
    [segno_f, ord_f, val_f] = segnoPrimoTermineNonNullo(phi_diff, t);

    if strcmp(tipo, 'discesa')
        ok_dir = (segno_f < 0);
        if ok_dir
            if ord_f == 1
                dettaglio.f_check = sprintf('∇f(x0)^T d = %s < 0 (discesa al 1° ordine)', string(val_f));
            else
                dettaglio.f_check = sprintf('f(x0 + t*d) - f(x0) = %s < 0 per t > 0 (discesa al %d° ordine)', string(phi_diff), ord_f);
            end
        else
            dettaglio.motivo_fail = sprintf('f(x0 + t*d) - f(x0) = %s non decresce per t > 0', string(phi_diff));
        end
    else
        ok_dir = (segno_f > 0);
        if ok_dir
            if ord_f == 1
                dettaglio.f_check = sprintf('∇f(x0)^T d = %s > 0 (ascesa al 1° ordine)', string(val_f));
            else
                dettaglio.f_check = sprintf('f(x0 + t*d) - f(x0) = %s > 0 per t > 0 (ascesa al %d° ordine)', string(phi_diff), ord_f);
            end
        else
            dettaglio.motivo_fail = sprintf('f(x0 + t*d) - f(x0) = %s non cresce per t > 0', string(phi_diff));
        end
    end
end

function [segno, ord, val_s] = segnoPrimoTermineNonNullo(expr, t)
    if isequal(simplify(expr), sym(0))
        segno = 0; ord = 0; val_s = sym(0); return;
    end
    cur = expr;
    for k = 1:6
        cur = diff(cur, t);
        val_s = simplify(subs(cur, t, 0));
        val_n = double(val_s);
        if abs(val_n) > 1e-10
            segno = sign(val_n); ord = k; return;
        end
    end
    val_eps = double(subs(expr, t, 1e-5));
    if abs(val_eps) <= 1e-12
        segno = 0; ord = 0; val_s = sym(0);
    else
        segno = sign(val_eps); ord = 7; val_s = sym(val_eps);
    end
end

function C = generaVettoriSemplici(n)
    if n == 2
        C = [
             1,  0; -1,  0;  0,  1;  0, -1;
             1,  1;  1, -1; -1,  1; -1, -1;
             2,  1;  2, -1; -2,  1; -2, -1;
             1,  2;  1, -2; -1,  2; -1, -2;
             3,  1;  3, -1; -3,  1; -3, -1;
             1,  3;  1, -3; -1,  3; -1, -3;
             3,  2;  3, -2; -3,  2; -3, -2;
             2,  3;  2, -3; -2,  3; -2, -3;
        ];
    else
        C = [eye(n); -eye(n)];
        for i = 1:n
            for j = i+1:n
                for si = [-1, 1]
                    for sj = [-1, 1]
                        v = zeros(1, n); v(i) = si; v(j) = sj;
                        C = [C; v]; %#ok<AGROW>
                    end
                end
            end
        end
    end
end

function d_s = cleanDirSym(d_num)
    d_num = double(d_num(:));
    mx = max(abs(d_num));
    if mx < 1e-12
        d_s = sym(zeros(size(d_num))); return;
    end
    d_norm = d_num / mx;
    [N, D] = rat(d_norm, 1e-4);
    if all(abs(D) <= 50)
        L = 1;
        for i = 1:length(D)
            L = lcm(L, abs(D(i)));
        end
        if L <= 100
            d_int = round(N .* (L ./ D));
            g_val = abs(d_int(1));
            for i = 2:length(d_int)
                g_val = gcd(g_val, abs(d_int(i)));
            end
            if g_val > 1
                d_int = d_int / g_val;
            end
            d_s = sym(d_int); return;
        end
    end
    d_s = sym(round(d_norm, 4));
end

% =========================================================================
% FUNZIONI DI SUPPORTO
% =========================================================================

function P_sym = convertiPuntiSym(punti, n)
    if size(punti, 2) ~= n
        if size(punti, 1) == n
            punti = punti.';
        else
            error('La matrice punti deve avere %d colonne (un punto per riga).', n);
        end
    end
    [r, c] = size(punti);
    P_sym = sym(zeros(r, c));
    if isa(punti, 'sym')
        for i = 1:r
            for j = 1:c
                P_sym(i, j) = simplify(punti(i, j));
            end
        end
    else
        for i = 1:r
            for j = 1:c
                P_sym(i, j) = numToExactSym(punti(i, j));
            end
        end
    end
end

function s = numToExactSym(v)
    v = double(v);
    if abs(v) < 1e-12
        s = sym(0); return;
    end
    [N, D] = rat(v, 1e-9);
    if abs(D) <= 1000 && abs(v - N/D) < 1e-9
        s = simplify(sym(N) / sym(D)); return;
    end
    v2 = v^2;
    [N2, D2] = rat(v2, 1e-9);
    if abs(D2) <= 1000 && abs(v2 - N2/D2) < 1e-9
        s = simplify(sign(v) * sqrt(sym(N2) / sym(D2))); return;
    end
    s = sym(v, 'r');
end

function [desc, is_conv, is_conc, is_strict_conv] = classificaHessianaSimbolica(H)
    is_conv = false; is_conc = false; is_strict_conv = false;
    if isempty(symvar(H))
        Hn = double(H); Hn = (Hn + Hn') / 2;
        ev = eig(Hn);
        if all(ev > 1e-9)
            desc = 'STRETTAMENTE CONVESSA (Hessiana costante definita positiva)';
            is_conv = true; is_strict_conv = true;
        elseif all(ev >= -1e-9) && any(ev > 1e-9)
            desc = 'CONVESSA (Hessiana costante semidefinita positiva)';
            is_conv = true;
        elseif all(abs(ev) <= 1e-9)
            desc = 'LINEARE / AFFINE (sia convessa che concava)';
            is_conv = true; is_conc = true;
        elseif all(ev < -1e-9)
            desc = 'STRETTAMENTE CONCAVA (Hessiana costante definita negativa)';
            is_conc = true;
        elseif all(ev <= 1e-9)
            desc = 'CONCAVA (Hessiana costante semidefinita negativa)';
            is_conc = true;
        else
            desc = 'INDEFINITA (né convessa né concava)';
        end
    else
        desc = 'Hessiana non costante (verificare segno su D)';
    end
end

function [Z_s, Z_n] = calcolaSpazioTangente(J_s, n)
    if isempty(J_s)
        Z_s = sym(eye(n)); Z_n = eye(n);
    else
        J_n = double(J_s); Z_n = null(J_n);
        try Z_s = simplify(null(J_s)); catch, Z_s = sym(Z_n); end
    end
end

function [esito, nota] = testSecondoOrdine(HL_n, Z_strict_n, Z_all_n, J_zero_n, tipo)
    if isempty(Z_strict_n)
        esito = 'OK';
        nota = 'lo spazio tangente T_+ è ridotto a {0} (condizione sufficiente del 2° ordine soddisfatta)';
        return;
    end
    H_s = Z_strict_n' * HL_n * Z_strict_n; H_s = (H_s + H_s') / 2;
    [V_s, D_s] = eig(H_s); ev_s = diag(D_s);

    ev_a = [];
    if ~isempty(Z_all_n)
        H_a = Z_all_n' * HL_n * Z_all_n; H_a = (H_a + H_a') / 2;
        ev_a = eig(H_a);
    end

    if strcmp(tipo, 'min')
        if all(ev_s > 1e-8)
            esito = 'OK';
            nota = 'l''Hessiana della Lagrangiana su T_+ è definita positiva (condizione sufficiente del 2° ordine)';
            return;
        end
        violato = any(ev_a < -1e-8);
        if ~violato
            for j = 1:length(ev_s)
                if ev_s(j) < -1e-8
                    d = Z_strict_n * V_s(:, j);
                    if isempty(J_zero_n) || all(J_zero_n * d <= 1e-8) || all(J_zero_n * (-d) <= 1e-8)
                        violato = true; break;
                    end
                end
            end
        end
        if violato
            esito = 'SELLA';
            nota = 'l''Hessiana della Lagrangiana ristretta allo spazio tangente ha autovalore negativo (d^T ∇²L d < 0: decrescita lungo il vincolo attivo)';
        else
            esito = 'DUBBIO';
            nota = 'l''Hessiana della Lagrangiana su T_+ è semidefinita positiva';
        end
    else
        if all(ev_s < -1e-8)
            esito = 'OK';
            nota = 'l''Hessiana della Lagrangiana su T_+ è definita negativa (condizione sufficiente del 2° ordine)';
            return;
        end
        violato = any(ev_a > 1e-8);
        if ~violato
            for j = 1:length(ev_s)
                if ev_s(j) > 1e-8
                    d = Z_strict_n * V_s(:, j);
                    if isempty(J_zero_n) || all(J_zero_n * d <= 1e-8) || all(J_zero_n * (-d) <= 1e-8)
                        violato = true; break;
                    end
                end
            end
        end
        if violato
            esito = 'SELLA';
            nota = 'l''Hessiana della Lagrangiana ristretta allo spazio tangente ha autovalore positivo (d^T ∇²L d > 0: ascesa lungo il vincolo attivo)';
        else
            esito = 'DUBBIO';
            nota = 'l''Hessiana della Lagrangiana su T_+ è semidefinita negativa';
        end
    end
end

function [ok, x_int] = checkSlater(g, syX)
    ok = false; x_int = sym([]); n = length(syX);
    punti_test = [zeros(n, 1), ones(n, 1), -ones(n, 1)];
    for j = 1:size(punti_test, 2)
        if all(double(subs(g, syX, punti_test(:, j))) < -1e-7)
            ok = true; x_int = sym(punti_test(:, j)); return;
        end
    end
    try
        g_fun = matlabFunction(g, 'Vars', {syX});
        [x_opt, f_opt] = fminsearch(@(x) max(g_fun(x)), zeros(n, 1), optimset('Display', 'off'));
        if f_opt < -1e-6
            ok = true;
            [N, D] = rat(x_opt, 1e-4);
            x_cand = sym(N) ./ sym(D);
            if all(double(subs(g, syX, x_cand)) < -1e-7)
                x_int = simplify(x_cand);
            else
                x_int = sym(round(x_opt, 3));
            end
        end
    catch
    end
end

function [is_comp, nota] = checkPoliedroLimitato(g, h, syX)
    is_comp = false; nota = 'poliedro NON limitato';
    try
        n = length(syX); m = length(g); p = length(h);
        A = zeros(m, n); b = zeros(m, 1);
        for i = 1:m
            A(i, :) = double(jacobian(g(i), syX));
            b(i) = -double(subs(g(i), syX, zeros(n, 1)));
        end
        Aeq = zeros(p, n); beq = zeros(p, 1);
        for j = 1:p
            Aeq(j, :) = double(jacobian(h(j), syX));
            beq(j) = -double(subs(h(j), syX, zeros(n, 1)));
        end
        opts = optimoptions('linprog', 'Display', 'none');
        for i = 1:n
            e = zeros(n, 1); e(i) = 1;
            [~, ~, ef1] = linprog(e, A, b, Aeq, beq, [], [], opts);
            [~, ~, ef2] = linprog(-e, A, b, Aeq, beq, [], [], opts);
            if ef1 ~= 1 || ef2 ~= 1, return; end
        end
        is_comp = true;
        nota = 'COMPATTO (poliedro chiuso e limitato -> vale Weierstrass)';
    catch
        nota = 'compattezza non verificabile automaticamente';
    end
end

function [licq_glob, desc] = checkLICQGlobale2D(g, h, grad_g, grad_h, syX)
    licq_glob = false; desc = '';
    try
        all_c = [g; h]; all_grad = [grad_g, grad_h];
        k_tot = length(all_c);
        punti_irreg = {};
        has_param_irreg = false;

        for i = 1:k_tot
            s = solve([all_c(i) == 0; all_grad(:, i) == 0], syX, 'Real', true);
            [pts, hp] = estraiPuntiAmmissibili(s, syX, g, h);
            if hp, has_param_irreg = true; end
            for r = 1:size(pts, 1), punti_irreg{end+1} = formatVecSym(pts(r, :).'); end %#ok<AGROW>
        end
        for i = 1:k_tot
            for j = i+1:k_tot
                det_ij = simplify(det([all_grad(:, i), all_grad(:, j)]));
                s = solve([all_c(i) == 0; all_c(j) == 0; det_ij == 0], syX, 'Real', true);
                [pts, hp] = estraiPuntiAmmissibili(s, syX, g, h);
                if hp, has_param_irreg = true; end
                for r = 1:size(pts, 1), punti_irreg{end+1} = formatVecSym(pts(r, :).'); end %#ok<AGROW>
            end
        end
        for i = 1:k_tot
            for j = i+1:k_tot
                for l = j+1:k_tot
                    s = solve([all_c(i) == 0; all_c(j) == 0; all_c(l) == 0], syX, 'Real', true);
                    [pts, hp] = estraiPuntiAmmissibili(s, syX, g, h);
                    if hp, has_param_irreg = true; end
                    for r = 1:size(pts, 1), punti_irreg{end+1} = formatVecSym(pts(r, :).'); end %#ok<AGROW>
                end
            end
        end

        if isempty(punti_irreg) && ~has_param_irreg
            licq_glob = true;
            desc = "LICQ verificata in tutto D (nessun punto con gradienti attivi dipendenti)";
        elseif ~isempty(punti_irreg)
            punti_unici = unique(string(punti_irreg));
            desc = "LICQ violata nei punti ammissibili: " + join(punti_unici(:)', ', ');
            if has_param_irreg
                desc = desc + " (+ luogo infinito di punti irregolari)";
            end
        else
            desc = "LICQ violata su luogo infinito di punti (soluzione parametrica)";
        end
    catch
        desc = 'controllo LICQ globale simbolico non riuscito';
    end
end

function [pts, has_param] = estraiPuntiAmmissibili(s, syX, g, h)
    pts = sym([]); has_param = false;
    n = length(syX); f1 = char(syX(1));
    if ~isstruct(s) || ~isfield(s, f1) || isempty(s.(f1)), return; end
    for r = 1:length(s.(f1))
        xr = sym(zeros(n, 1));
        for i = 1:n, xr(i) = simplify(s.(char(syX(i)))(r)); end
        if ~isempty(symvar(xr))
            has_param = true;
            continue;
        end
        try
            xn = double(xr);
            if any(~isfinite(xn)) || any(~isreal(xn)), continue; end
            if ~isempty(g) && any(double(subs(g, syX, xr)) > 1e-7), continue; end
            if ~isempty(h) && any(abs(double(subs(h, syX, xr))) > 1e-7), continue; end
            pts = [pts; xr.']; %#ok<AGROW>
        catch
        end
    end
end

function out = ternaryStr(cond, a, b)
    if cond, out = a; else, out = b; end
end

function out = ternaryNum(cond, a, b)
    if cond, out = a; else, out = b; end
end

function s = formatVecSym(v)
    v = v(:);
    parts = strings(length(v), 1);
    for i = 1:length(v)
        parts(i) = string(simplify(v(i)));
    end
    s = "(" + join(parts(:)', ", ") + ")";
end

function s = formatMatSym(M)
    [r, c] = size(M);
    righe = strings(r, 1);
    for i = 1:r
        elems = strings(1, c);
        for j = 1:c
            elems(j) = string(simplify(M(i, j)));
        end
        righe(i) = join(elems, ", ");
    end
    s = "[" + join(righe(:)', "; ") + "]";
end
