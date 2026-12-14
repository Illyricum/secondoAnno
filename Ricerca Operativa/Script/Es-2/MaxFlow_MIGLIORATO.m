function [res] = MaxFlow_MIGLIORATO(varargin)
    % Algoritmo del Simplesso su Reti per il problema del Flusso Massimo (con passaggi d'esame).
    %
    % DUE MODALITÀ D'USO:
    %
    % 1) PARTENDO DIRETTAMENTE DAL FLUSSO x (consigliata per Esercizio 2b!):
    %      res = MaxFlow_MIGLIORATO(u, G, x, s, t)
    %      res = MaxFlow_MIGLIORATO(u, G, x, s, t, passi)
    %      res = MaxFlow_MIGLIORATO(u, G, x, s, t, passi, regola)
    %    - u     : vettore colonna delle capacità [u_ij] (oppure matrice [c_ij, u_ij] -> prende la 2ª colonna)
    %    - G     : matrice m x 2 degli archi originali [partenza, arrivo] (SENZA l'arco fittizio (t,s))
    %    - x     : vettore flusso dato dal prof: può avere lunghezza m (solo archi di G)
    %              oppure m+1 (con x_(t,s) = v in ultima posizione, come negli esercizi d'esame)
    %    - s, t  : nodo sorgente e nodo pozzo (es. s = 1, t = 6)
    %    - passi : (opzionale, default 1) numero massimo di iterazioni (Inf = fino all'ottimo, 0 = solo controllo base)
    %    - regola: (opzionale, default 'bland') 'bland' oppure [i, j] per forzare l'arco entrante
    %
    %    Controlla in automatico se x è ammissibile e se è un flusso di base (verifica assenza
    %    di cicli tra gli archi strettamente interni 0 < x_ij < u_ij): se NON è possibile partire
    %    da x con il simplesso su reti, lo segnala subito con la motivazione esatta!
    %
    % 2) PARTENDO DA (T, L, U) (retrocompatibile con MaxFlow.m):
    %      res = MaxFlow_MIGLIORATO(uT, T, uL, L, uU, U, s, t, n)
    %      res = MaxFlow_MIGLIORATO(uT, T, uL, L, uU, U, s, t, n, passi)
    %      res = MaxFlow_MIGLIORATO(uT, T, uL, L, uU, U, s, t, n, passi, regola)
    %    - Introduce automaticamente l'arco fittizio (t, s) con costo -1 e capacità Inf se non presente.
    %    - L e U possono essere vuoti ([]).

    tol = 1e-9;

    % --- Riconoscimento automatico della modalità di chiamata ---
    is_mode_x = false;
    if nargin >= 5 && nargin <= 7
        % Modalità 1: (u, G, x, s, t, [passi], [regola])
        if isscalar(varargin{4}) && isscalar(varargin{5}) && size(varargin{2}, 2) == 2
            is_mode_x = true;
        end
    end

    if is_mode_x
        u_in = double(varargin{1});
        G_in = double(varargin{2});
        x_in = double(varargin{3}(:));
        s = double(varargin{4});
        t = double(varargin{5});
        if nargin >= 6 && ~isempty(varargin{6}), passi = varargin{6}; else, passi = 1; end
        if nargin >= 7 && ~isempty(varargin{7}), regola = varargin{7}; else, regola = 'bland'; end

        if isempty(G_in) || size(G_in, 2) ~= 2
            error('G deve essere una matrice non vuota con 2 colonne [partenza, arrivo].');
        end
        if size(u_in, 1) ~= size(G_in, 1)
            error('u e G devono avere lo stesso numero di righe.');
        end
        if size(u_in, 2) == 2
            fprintf('Nota: u ha 2 colonne [costo, capacità] -> uso la 2ª colonna (capacità).\n');
            u_orig = u_in(:, 2);
        elseif size(u_in, 2) == 1
            u_orig = u_in(:);
        else
            error('u deve avere 1 colonna [capacità] oppure 2 colonne [costo, capacità].');
        end

        n = max([G_in(:); s; t]);
        m_orig = size(G_in, 1);

        if s < 1 || s > n || t < 1 || t > n || s == t
            error('Sorgente s e pozzo t devono essere nodi distinti tra 1 e %d.', n);
        end
        if any(u_orig < -tol)
            error('Le capacità devono essere non negative.');
        end

        % Verifica se (t, s) è già dentro G_in o se va aggiunto come arco fittizio
        has_ts = any(G_in(:, 1) == t & G_in(:, 2) == s);
        if has_ts
            error('Non inserire l''arco fittizio (t,s) dentro G: lo aggiunge automaticamente lo script.');
        end

        if length(x_in) == m_orig + 1
            x_orig = x_in(1:m_orig);
            x_ts = x_in(m_orig + 1);
        elseif length(x_in) == m_orig
            x_orig = x_in;
            % Calcola automaticamente il flusso uscente netto da s
            x_ts = sum(x_orig(G_in(:, 1) == s)) - sum(x_orig(G_in(:, 2) == s));
        else
            error('Il vettore x deve avere lunghezza %d (archi di G) oppure %d (archi di G + arco fittizio (t,s)).', ...
                m_orig, m_orig + 1);
        end

        % Ordinamento lessicografico degli archi originali e controllo duplicati
        [G_ord, idx_ord] = sortrows(G_in, [1, 2]);
        if size(unique(G_ord, 'rows'), 1) ~= m_orig
            error('Trovati archi paralleli duplicati (i, j) in G.');
        end
        u_ord = u_orig(idx_ord);
        x_ord = x_orig(idx_ord);

        G_ext = [G_ord; t, s];
        c_ext = [zeros(m_orig, 1); -1];
        u_ext = [u_ord; Inf];
        x_ext = [x_ord; x_ts];

        fprintf('=========================================================================\n');
        fprintf(' FLUSSO MASSIMO — SIMPLESSO SU RETI (s = %d -> t = %d, Regola: %s)\n', ...
            s, t, formatRegola(regola));
        fprintf('=========================================================================\n');
        fprintf('Ordine archi in x (con arco fittizio (%d,%d) in coda):\n   %s\n', ...
            t, s, formatListArchi(G_ext));
        fprintf('Flusso dato x = (%s)\n', formatNumList(x_ext));

        % --- 1) Controllo ammissibilità del flusso x ---
        fprintf('\n--- CONTROLLO PRELIMINARE SU x (AMMISSIBILITÀ E BASE) ---\n');
        ok_cap = true;
        for e = 1:size(G_ext, 1)
            if x_ext(e) < -tol
                fprintf('   [VIOLAZIONE] Arco (%d,%d): x = %s < 0\n', G_ext(e,1), G_ext(e,2), formatNum(x_ext(e)));
                ok_cap = false;
            elseif x_ext(e) > u_ext(e) + tol
                fprintf('   [VIOLAZIONE] Arco (%d,%d): x = %s > u = %s\n', ...
                    G_ext(e,1), G_ext(e,2), formatNum(x_ext(e)), formatNum(u_ext(e)));
                ok_cap = false;
            end
        end

        bal = zeros(n, 1);
        for e = 1:size(G_ext, 1)
            bal(G_ext(e, 1)) = bal(G_ext(e, 1)) - x_ext(e);
            bal(G_ext(e, 2)) = bal(G_ext(e, 2)) + x_ext(e);
        end
        ok_bal = all(abs(bal) <= 1e-7);
        if ~ok_bal
            for i = 1:n
                if abs(bal(i)) > 1e-7
                    fprintf('   [VIOLAZIONE] Nodo %d: Entranti - Uscenti = %s != 0\n', i, formatNum(bal(i)));
                end
            end
        end

        if ~ok_cap || ~ok_bal
            fprintf('\n>>> ESITO: Il flusso x NON È AMMISSIBILE -> NON è possibile applicare il simplesso su reti!\n');
            res = struct('stato', 'FLUSSO_NON_AMMISSIBILE', 'possibile', false, ...
                         'v', NaN, 'x_tot', x_ext, 'archi_ordinati', G_ext);
            return;
        end
        fprintf('1) Ammissibilità: OK (0 <= x_ij <= u_ij e conservazione del flusso E*x = 0 a tutti i nodi).\n');

        % --- 2) Verifica che x sia un flusso di base (archi liberi 0 < x < u aciclici) ---
        idx_liberi = find(x_ext > tol & x_ext < u_ext - tol);
        idx_zero   = find(abs(x_ext) <= tol);
        idx_saturi = find(isfinite(u_ext) & u_ext > tol & abs(x_ext - u_ext) <= tol);

        fprintf('2) Partizione archi di x:\n');
        fprintf('   Archi strettamente interni (0 < x < u): %s  [%d archi]\n', ...
            formatSetArchi(G_ext(idx_liberi, :)), length(idx_liberi));
        fprintf('   Archi a flusso 0 (x = 0):               %s\n', formatSetArchi(G_ext(idx_zero, :)));
        fprintf('   Archi saturi (x = u):                   %s\n', formatSetArchi(G_ext(idx_saturi, :)));

        [ha_ciclo, ciclo_nodi] = trovaCicloNonOrientato(G_ext(idx_liberi, :), n);
        if ha_ciclo
            fprintf('\n>>> ESITO: PASSO NON POSSIBILE!\n');
            fprintf('    Il flusso x NON È UN FLUSSO DI BASE (non è un vertice del politopo): gli archi\n');
            fprintf('    strettamente interni (0 < x < u) contengono un ciclo sui nodi: %s.\n', ...
                formatCycle(ciclo_nodi));
            fprintf('    Per applicare il simplesso su reti occorre prima eliminare il ciclo (cancellazione cicli).\n');
            res = struct('stato', 'NON_FLUSSO_DI_BASE', 'possibile', false, ...
                         'v', x_ts, 'x_tot', x_ext, 'archi_ordinati', G_ext, 'ciclo', ciclo_nodi);
            return;
        end

        if length(idx_liberi) == n - 1
            idx_T = idx_liberi;
            fprintf('3) Struttura di base: OK — esattamente n - 1 = %d archi strettamente interni aciclici!\n', n - 1);
            fprintf('   Base (T, L, U) univoca e NON DEGENERE.\n');
        else
            fprintf('3) Struttura di base: FLUSSO DI BASE DEGENERE (%d < %d archi strettamente interni).\n', ...
                length(idx_liberi), n - 1);
            % Completa la foresta idx_liberi ad albero di copertura T usando archi da L/U
            idx_T = completaAlbero(G_ext, idx_liberi, n, size(G_ext, 1));
            idx_agg = setdiff(idx_T, idx_liberi);
            fprintf('   Base completata aggiungendo a T gli archi degeneri: %s\n', ...
                formatSetArchi(G_ext(idx_agg, :)));
            fprintf('   (Nota: la scelta del completamento non è unica in caso di degenerazione.)\n');
        end

        in_T = false(size(G_ext, 1), 1);
        in_T(idx_T) = true;
        idx_L = idx_zero(~in_T(idx_zero));
        idx_U = idx_saturi(~in_T(idx_saturi));

        T = G_ext(idx_T, :);  cT = [c_ext(idx_T), u_ext(idx_T)];  xT = x_ext(idx_T);
        L = G_ext(idx_L, :);  cL = [c_ext(idx_L), u_ext(idx_L)];  xL = zeros(length(idx_L), 1);
        U = G_ext(idx_U, :);  cU = [c_ext(idx_U), u_ext(idx_U)];  xU = u_ext(idx_U);

    else
        % Modalità 2: (uT, T, uL, L, uU, U, s, t, n, [passi], [regola])
        if nargin < 9
            error(['Uso errato. Usa:\n' ...
                   '  1) MaxFlow_MIGLIORATO(u, G, x, s, t, [passi], [regola])\n' ...
                   '  2) MaxFlow_MIGLIORATO(uT, T, uL, L, uU, U, s, t, n, [passi], [regola])']);
        end
        uT = varargin{1}; T = varargin{2};
        uL = varargin{3}; L = varargin{4};
        uU = varargin{5}; U = varargin{6};
        s  = double(varargin{7});
        t  = double(varargin{8});
        n  = double(varargin{9});
        if nargin >= 10 && ~isempty(varargin{10}), passi = varargin{10}; else, passi = 1; end
        if nargin >= 11 && ~isempty(varargin{11}), regola = varargin{11}; else, regola = 'bland'; end

        [cT, T] = normalizzaCap(uT, T, 'T');
        [cL, L] = normalizzaCap(uL, L, 'L');
        [cU, U] = normalizzaCap(uU, U, 'U');

        if ~any(T(:, 1) == t & T(:, 2) == s)
            T = [T; t, s];
            cT = [cT; -1, Inf];
        else
            idx_ts = find(T(:, 1) == t & T(:, 2) == s, 1);
            cT(idx_ts, :) = [-1, Inf];
        end

        if size(T, 1) ~= n - 1 || ~verificaAlbero(T, n)
            error('T (incluso l''arco fittizio (%d,%d)) non forma un albero di copertura valido su 1..%d.', t, s, n);
        end
        tutti_archi_m2 = [T; L; U];
        if size(unique(tutti_archi_m2, 'rows'), 1) ~= size(tutti_archi_m2, 1)
            error('Sono presenti archi (i, j) duplicati o ripetuti tra T, L e U.');
        end

        [cT, T] = ordinaArchi(cT, T);
        [cL, L] = ordinaArchi(cL, L);
        [cU, U] = ordinaArchi(cU, U);

        fprintf('=========================================================================\n');
        fprintf(' FLUSSO MASSIMO — SIMPLESSO SU RETI (s = %d -> t = %d, Regola: %s)\n', ...
            s, t, formatRegola(regola));
        fprintf('=========================================================================\n');

        [xT, xL, xU] = calcolaFlussiBase(T, size(L, 1), U, cU(:, 2), zeros(n, 1), n);
    end

    % Riordino iniziale
    [cT, T, xT] = ordinaArchi(cT, T, xT);
    [cL, L]     = ordinaArchi(cL, L);
    xL          = zeros(size(L, 1), 1);
    [cU, U, xU] = ordinaArchi(cU, U, xU);

    % =====================================================================
    % LOOP SIMPLESSO SU RETI PER FLUSSO MASSIMO
    % =====================================================================
    max_guard = 200;
    n_iter = 0;
    storia = [];
    righe_tb = table();
    stato_finale = 'IN_CORSO';
    taglio_min = struct();

    while true
        viol_neg = xT < -tol;
        viol_cap = xT > cT(:, 2) + tol;
        nonAmm = any(viol_neg) || any(viol_cap);

        [archi_ord, x_tot] = componiFlussoMaxFlow(T, xT, L, U, xU, t, s);
        v_flusso = getFlussoMax(T, xT, L, U, xU, t, s);

        fprintf('\n----------------------- STATO CORRENTE (Iter %d) -----------------------\n', n_iter);
        deg_flusso_archi = stampaFlussi(T, cT, xT, L, U, cU, xU, t, s, tol);
        fprintf('Vettore flusso x = (%s)   [ultimo = arco fittizio (%d,%d)]\n', ...
            formatNumList(x_tot), t, s);

        if nonAmm
            fprintf('>>> ATTENZIONE: BASE PRIMALE NON AMMISSIBILE!\n');
        else
            fprintf('Valore flusso attuale: v = x(%d,%d) = %s   (costo fittizio = %s)\n', ...
                t, s, formatNum(v_flusso), formatNum(-v_flusso));
        end

        % Potenziali e costi ridotti (pi_1 = 0, pi_j - pi_i = c_ij su T)
        [p, eq_pot] = calcolaPotenziali(cT(:, 1), T, n);
        stampaPotenziali(p, eq_pot);

        regola_iter = regola;
        if isnumeric(regola) && n_iter > 0
            regola_iter = 'bland';
        end
        [k_info, deg_pot_archi] = calcolaCostiRidotti(p, cL, L, cU, U, regola_iter, tol);

        % Riepilogo degenerazione
        fprintf('\nRiepilogo degenerazione (Iter %d):\n', n_iter);
        if isempty(deg_flusso_archi)
            fprintf('   Flusso:     NON DEGENERE (tutti gli archi in T hanno 0 < x_ij < u_ij)\n');
        else
            fprintf('   Flusso:     DEGENERE (archi in T al limite: %s)\n', strjoin(deg_flusso_archi, ', '));
        end
        if isempty(deg_pot_archi)
            fprintf('   Potenziali: NON DEGENERI (nessun arco fuori base con c^π = 0)\n');
        else
            fprintf('   Potenziali: DEGENERI (archi fuori base con c^π = 0: %s)\n', strjoin(deg_pot_archi, ', '));
        end

        if nonAmm
            stato_finale = 'BASE_NON_AMMISSIBILE';
            break;
        end

        if ~k_info.trovato
            stato_finale = 'OTTIMO';
            fprintf('\n=========================================================================\n');
            fprintf(' FLUSSO MASSIMO TROVATO!   v* = %s\n', formatNum(v_flusso));
            % Estrazione taglio minimo dai potenziali ottimi
            taglio_min = estraiTaglioDaPotenziali(p, s, t, T, xT, L, U, cU, xU, tol);
            fprintf('=========================================================================\n');
            break;
        end

        if n_iter >= passi
            stato_finale = 'INTERROTTO_PASSI';
            fprintf('\n=========================================================================\n');
            fprintf(' RAGGIUNTO IL LIMITE DI %d PASSO/I.  v_attuale = %s (NON ancora ottimo)\n', ...
                passi, formatNum(v_flusso));
            fprintf('=========================================================================\n');
            break;
        end

        if n_iter >= max_guard
            stato_finale = 'MAX_ITER';
            warning('Raggiunto limite di sicurezza (%d iterazioni).', max_guard);
            break;
        end

        % Esecuzione passo del simplesso
        n_iter = n_iter + 1;
        fprintf('\n==================== ITERAZIONE %d: PIVOT SU RETE ====================\n', n_iter);

        [cT, T, xT, cL, L, xL, cU, U, xU, passo_info] = ...
            eseguiPassoSimplesso(cT, T, xT, cL, L, xL, cU, U, xU, k_info, tol);

        if passo_info.illimitato
            stato_finale = 'ILLIMITATO';
            fprintf('\n>>> PROBLEMA ILLIMITATO (esiste cammino da %d a %d con capacità Inf)!\n', s, t);
            break;
        end

        v_nuovo = getFlussoMax(T, xT, L, U, xU, t, s);
        delta_flusso = v_nuovo - v_flusso;
        fprintf('Aggiornamento flusso: v_nuovo = %s + (%s) = %s\n', ...
            formatNum(v_flusso), formatNum(delta_flusso), formatNum(v_nuovo));

        tb = table();
        tb.('Iter') = n_iter;
        tb.('v_Iniziale') = categorical(string(formatNum(v_flusso)));
        tb.('Arco_Entrante') = categorical(string(passo_info.entrante_str));
        tb.('c_Ridotto') = categorical(string(formatNum(k_info.ckl)));
        tb.('C_pos') = categorical(string(passo_info.Cpos_str));
        tb.('C_neg') = categorical(string(passo_info.Cneg_str));
        tb.('Theta') = categorical(string(formatNum(passo_info.theta)));
        tb.('Arco_Uscente') = categorical(string(passo_info.uscente_str));
        tb.('Delta_v') = categorical(string(['+', formatNum(delta_flusso)]));
        tb.('v_Nuovo') = categorical(string(formatNum(v_nuovo)));
        righe_tb = [righe_tb; tb]; %#ok<AGROW>

        passo_info.iter = n_iter;
        passo_info.v_old = v_flusso;
        passo_info.v_new = v_nuovo;
        passo_info.delta_flusso = delta_flusso;
        storia = [storia; passo_info]; %#ok<AGROW>
    end

    if ~isempty(righe_tb)
        fprintf('\n====================== TABELLA RIASSUNTIVA PASSI ======================\n');
        disp(righe_tb);
    end

    [archi_ord, x_tot] = componiFlussoMaxFlow(T, xT, L, U, xU, t, s);
    res = struct();
    res.stato = stato_finale;
    res.possibile = true;
    res.v = getFlussoMax(T, xT, L, U, xU, t, s);
    res.p = p;
    res.archi_ordinati = archi_ord;
    res.x_tot = x_tot;
    res.T = T;   res.cT = cT;   res.xT = xT;
    res.L = L;   res.cL = cL;   res.xL = xL;
    res.U = U;   res.cU = cU;   res.xU = xU;
    res.taglio_min = taglio_min;
    res.tabella = righe_tb;
    res.storia = storia;
end

% =========================================================================
% FUNZIONI CORE DEL SIMPLESSO SU RETI (MAX FLOW)
% =========================================================================

function [xT, xL, xU] = calcolaFlussiBase(T, nL, U, uU, b, n)
    nT = size(T, 1);
    xT = zeros(nT, 1);
    xL = zeros(nL, 1);
    xU = uU(:);

    b_res = b(:);
    for i = 1:size(U, 1)
        b_res(U(i, 1)) = b_res(U(i, 1)) + xU(i);
        b_res(U(i, 2)) = b_res(U(i, 2)) - xU(i);
    end

    attivo = true(nT, 1);
    deg = zeros(n, 1);
    for e = 1:nT
        deg(T(e, 1)) = deg(T(e, 1)) + 1;
        deg(T(e, 2)) = deg(T(e, 2)) + 1;
    end

    for step = 1:nT
        foglia = find(deg == 1, 1);
        if isempty(foglia)
            error('Struttura ciclica o sconnessa in T.');
        end
        e = find(attivo & (T(:, 1) == foglia | T(:, 2) == foglia), 1);
        if T(e, 1) == foglia
            xT(e) = -b_res(foglia);
        else
            xT(e) = b_res(foglia);
        end
        b_res(T(e, 1)) = b_res(T(e, 1)) + xT(e);
        b_res(T(e, 2)) = b_res(T(e, 2)) - xT(e);
        attivo(e) = false;
        deg(T(e, 1)) = deg(T(e, 1)) - 1;
        deg(T(e, 2)) = deg(T(e, 2)) - 1;
    end
    xT(abs(xT) < 1e-12) = 0;
end

function [p, eqs] = calcolaPotenziali(costiT, T, n)
    p = zeros(n, 1);
    visitato = false(n, 1);
    visitato(1) = true;
    coda = 1;
    eqs = {'π_1 = 0'};

    idx_coda = 1;
    while idx_coda <= length(coda)
        i = coda(idx_coda);
        idx_coda = idx_coda + 1;

        out_rows = find(T(:, 1) == i);
        for r = out_rows'
            j = T(r, 2);
            if ~visitato(j)
                visitato(j) = true;
                p(j) = p(i) + costiT(r);
                coda(end+1) = j; %#ok<AGROW>
                eqs{end+1} = sprintf('(%d,%d) ∈ T: π_%d = π_%d + (%s) = %s', ...
                    i, j, j, i, formatNum(costiT(r)), formatNum(p(j))); %#ok<AGROW>
            end
        end

        in_rows = find(T(:, 2) == i);
        for r = in_rows'
            j = T(r, 1);
            if ~visitato(j)
                visitato(j) = true;
                p(j) = p(i) - costiT(r);
                coda(end+1) = j; %#ok<AGROW>
                eqs{end+1} = sprintf('(%d,%d) ∈ T: π_%d = π_%d - (%s) = %s', ...
                    j, i, j, i, formatNum(costiT(r)), formatNum(p(j))); %#ok<AGROW>
            end
        end
    end
    p(abs(p) < 1e-12) = 0;
end

function [k_info, deg_opt] = calcolaCostiRidotti(p, cL, L, cU, U, regola, tol)
    nL = size(L, 1);
    nU = size(U, 1);
    elenco = zeros(nL + nU, 5);
    if nL > 0, elenco(1:nL, :) = [L, zeros(nL, 1), (1:nL)', cL(:, 1)]; end
    if nU > 0, elenco(nL+1:end, :) = [U, ones(nU, 1), (1:nU)', cU(:, 1)]; end
    if ~isempty(elenco), elenco = sortrows(elenco, [1, 2, 3]); end

    fprintf('\nCosti ridotti c^π_ij = c_ij + π_i - π_j (in ordine lessicografico):\n');
    if isempty(elenco), fprintf('   (nessun arco fuori base)\n'); end

    candidati = [];
    deg_opt = {};
    for r = 1:size(elenco, 1)
        u = elenco(r, 1); v = elenco(r, 2);
        flag = elenco(r, 3); idx_orig = elenco(r, 4); cij = elenco(r, 5);
        ckl = cij + p(u) - p(v);
        if abs(ckl) < tol, ckl = 0; end

        if flag == 0
            set_str = 'L';
            viola = (ckl < -tol);
        else
            set_str = 'U';
            viola = (ckl > tol);
        end

        stato_str = 'OK';
        if abs(ckl) <= tol
            stato_str = 'OK (Degenere: c^π = 0)';
            deg_opt{end+1} = sprintf('(%d,%d)[%s]', u, v, set_str); %#ok<AGROW>
        elseif viola
            stato_str = 'VIOLA OTTIMALITÀ (candidato entrante)';
            candidati = [candidati; u, v, flag, idx_orig, ckl]; %#ok<AGROW>
        end

        fprintf('   Arco (%d, %d) [%s]:  c^π = %s + (%s) - (%s) = %s   -->  %s\n', ...
            u, v, set_str, formatNum(cij), formatNum(p(u)), formatNum(p(v)), formatNum(ckl), stato_str);
    end

    k_info = struct('trovato', false, 'riga', -1, 'daU', false, 'arco', [], 'ckl', 0);
    if isempty(candidati), return; end

    scelto_idx = 1; % Bland (lessicografico)
    if isnumeric(regola) && numel(regola) == 2
        idx_forz = find(candidati(:, 1) == regola(1) & candidati(:, 2) == regola(2), 1);
        if ~isempty(idx_forz)
            scelto_idx = idx_forz;
        else
            warning('Arco forzato (%d,%d) non viola le condizioni di ottimalità: uso Bland.', regola(1), regola(2));
        end
    end

    k_info.trovato = true;
    k_info.arco = candidati(scelto_idx, 1:2);
    k_info.daU = (candidati(scelto_idx, 3) == 1);
    k_info.riga = candidati(scelto_idx, 4);
    k_info.ckl = candidati(scelto_idx, 5);
end

function [cT, T, xT, cL, L, xL, cU, U, xU, info] = ...
        eseguiPassoSimplesso(cT, T, xT, cL, L, xL, cU, U, xU, k_info, tol)

    kVett = k_info.arco;
    daU = k_info.daU;
    riga_k = k_info.riga;
    src_str = ternaryStr(daU, 'U', 'L');

    fprintf('1) Arco entrante:   k = (%d, %d) da %s   (c^π_k = %s)\n', ...
        kVett(1), kVett(2), src_str, formatNum(k_info.ckl));

    [C_conc_T, C_disc_T] = trovaCamminoAlbero(T, kVett(2), kVett(1));
    C_conc = [kVett; C_conc_T];
    C_disc = C_disc_T;

    if daU
        Cpos = C_disc;
        Cneg = C_conc;
    else
        Cpos = C_conc;
        Cneg = C_disc;
    end

    [~, Cpos] = ordinaArchi([], Cpos);
    [~, Cneg] = ordinaArchi([], Cneg);
    Cpos_str = formatSetArchi(Cpos);
    Cneg_str = formatSetArchi(Cneg);

    fprintf('2) Ciclo C:\n');
    fprintf('   C+ (aumento +θ): %s\n', Cpos_str);
    fprintf('   C- (calo    -θ): %s\n', Cneg_str);

    if daU
        T = [T; U(riga_k, :)]; cT = [cT; cU(riga_k, :)]; xT = [xT; xU(riga_k)];
        U(riga_k, :) = []; cU(riga_k, :) = []; xU(riga_k) = [];
    else
        T = [T; L(riga_k, :)]; cT = [cT; cL(riga_k, :)]; xT = [xT; 0];
        L(riga_k, :) = []; cL(riga_k, :) = [];
        if ~isempty(xL), xL(riga_k) = []; end
    end

    [cT, T, xT] = ordinaArchi(cT, T, xT);

    fprintf('3) Calcolo spostamento massimo θ:\n');
    th_neg = Inf; idx_neg = Inf;
    cand_tutti = [];

    for i = 1:size(Cneg, 1)
        idx = find(T(:, 1) == Cneg(i, 1) & T(:, 2) == Cneg(i, 2), 1);
        th_i = xT(idx);
        fprintf('   (%d, %d) ∈ C- :  x = %s\n', Cneg(i, 1), Cneg(i, 2), formatNum(th_i));
        cand_tutti = [cand_tutti; th_i, idx, 0]; %#ok<AGROW>
        if th_i < th_neg - tol || (abs(th_i - th_neg) <= tol && idx < idx_neg)
            th_neg = th_i; idx_neg = idx;
        end
    end

    th_pos = Inf; idx_pos = Inf;
    for i = 1:size(Cpos, 1)
        idx = find(T(:, 1) == Cpos(i, 1) & T(:, 2) == Cpos(i, 2), 1);
        th_i = cT(idx, 2) - xT(idx);
        fprintf('   (%d, %d) ∈ C+ :  u - x = %s - %s = %s\n', ...
            Cpos(i, 1), Cpos(i, 2), formatNum(cT(idx, 2)), formatNum(xT(idx)), formatNum(th_i));
        cand_tutti = [cand_tutti; th_i, idx, 1]; %#ok<AGROW>
        if th_i < th_pos - tol || (abs(th_i - th_pos) <= tol && idx < idx_pos)
            th_pos = th_i; idx_pos = idx;
        end
    end

    info = struct('entrante_str', sprintf('(%d,%d)[%s]', kVett(1), kVett(2), src_str), ...
                  'Cpos_str', Cpos_str, 'Cneg_str', Cneg_str, 'illimitato', false);

    if th_neg < th_pos - tol || (abs(th_neg - th_pos) <= tol && idx_neg < idx_pos)
        th = th_neg; idx_out = idx_neg; vaInU = false;
    else
        th = th_pos; idx_out = idx_pos; vaInU = true;
    end

    if isinf(th)
        info.illimitato = true; info.theta = Inf; info.uscente_str = '-';
        return;
    end
    if abs(th) < tol, th = 0; end

    hVett = T(idx_out, :);
    dest_str = ternaryStr(vaInU, 'U', 'L');
    n_parita = sum(abs(cand_tutti(:, 1) - th) <= tol);
    nota_parita = ternaryStr(n_parita > 1, ' (scelto con regola di Bland per parità)', '');
    nota_deg = ternaryStr(th == 0, ' [PASSO DEGENERE]', '');

    fprintf('   ==> θ = min{θ- = %s, θ+ = %s} = %s%s\n', ...
        formatNum(th_neg), formatNum(th_pos), formatNum(th), nota_deg);
    fprintf('4) Arco uscente:    h = (%d, %d) -> va in %s%s\n', ...
        hVett(1), hVett(2), dest_str, nota_parita);

    for i = 1:size(Cpos, 1)
        idx = find(T(:, 1) == Cpos(i, 1) & T(:, 2) == Cpos(i, 2), 1);
        xT(idx) = xT(idx) + th;
    end
    for i = 1:size(Cneg, 1)
        idx = find(T(:, 1) == Cneg(i, 1) & T(:, 2) == Cneg(i, 2), 1);
        xT(idx) = xT(idx) - th;
    end
    xT(abs(xT) < tol) = 0;

    if vaInU
        U = [U; T(idx_out, :)]; cU = [cU; cT(idx_out, :)]; xU = [xU; cT(idx_out, 2)];
    else
        L = [L; T(idx_out, :)]; cL = [cL; cT(idx_out, :)];
    end
    T(idx_out, :) = []; cT(idx_out, :) = []; xT(idx_out) = [];

    [cT, T, xT] = ordinaArchi(cT, T, xT);
    [cL, L]     = ordinaArchi(cL, L);
    xL          = zeros(size(L, 1), 1);
    [cU, U, xU] = ordinaArchi(cU, U, xU);

    info.theta = th;
    info.uscente_str = sprintf('(%d,%d)->%s', hVett(1), hVett(2), dest_str);
end

function taglio = estraiTaglioDaPotenziali(p, s, t, T, xT, L, U, cU, xU, tol)
    Ns = find(abs(p - p(s)) <= tol)';
    Nt = setdiff(1:length(p), Ns);
    % Archi originali in U che vanno da Ns a Nt
    cut_fwd = zeros(0, 2);
    cap_fwd = zeros(0, 1);
    for i = 1:size(U, 1)
        if ismember(U(i, 1), Ns) && ismember(U(i, 2), Nt)
            cut_fwd = [cut_fwd; U(i, :)]; %#ok<AGROW>
            cap_fwd = [cap_fwd; cU(i, 2)]; %#ok<AGROW>
        end
    end
    fprintf(' Taglio minimo da %d a %d (dai potenziali ottimi):\n', s, t);
    fprintf('   N_s = {%s}   |   N_t = {%s}\n', formatNumList(Ns), formatNumList(Nt));
    fprintf('   Archi diretti (N_s, N_t): %s  ==>  Capacità taglio = %s\n', ...
        formatSetArchi(cut_fwd), formatNum(sum(cap_fwd)));
    taglio = struct('Ns', Ns, 'Nt', Nt, 'archi_taglio', cut_fwd, 'capacita', sum(cap_fwd));
end

% =========================================================================
% FUNZIONI DI VERIFICA GRAFO E SUPPORTO
% =========================================================================

function [ha_ciclo, ciclo] = trovaCicloNonOrientato(E, n)
    ha_ciclo = false;
    ciclo = [];
    if isempty(E), return; end
    adj = cell(n, 1);
    for k = 1:size(E, 1)
        u = E(k, 1); v = E(k, 2);
        adj{u}(end+1) = v;
        adj{v}(end+1) = u;
    end
    vis = zeros(n, 1); % 0=unvisited, 1=visiting, 2=done
    parent = zeros(n, 1);
    for start_node = 1:n
        if vis(start_node) == 0 && ~isempty(adj{start_node})
            [ha_ciclo, ciclo, vis, parent] = dfsCiclo(start_node, 0, adj, vis, parent);
            if ha_ciclo, return; end
        end
    end
end

function [found, ciclo, vis, parent] = dfsCiclo(u, p, adj, vis, parent)
    found = false; ciclo = [];
    vis(u) = 1;
    parent(u) = p;
    for v = adj{u}
        if v == p, continue; end
        if vis(v) == 1
            found = true;
            ciclo = [v, u];
            curr = u;
            while curr ~= v && curr ~= 0
                curr = parent(curr);
                if curr ~= 0, ciclo(end+1) = curr; end %#ok<AGROW>
            end
            ciclo = fliplr(ciclo);
            return;
        elseif vis(v) == 0
            [found, ciclo, vis, parent] = dfsCiclo(v, u, adj, vis, parent);
            if found, return; end
        end
    end
    vis(u) = 2;
end

function idx_T = completaAlbero(G_ext, idx_liberi, n, idx_ts)
    parent = 1:n;
    idx_T = idx_liberi(:);
    for k = 1:length(idx_T)
        u = G_ext(idx_T(k), 1); v = G_ext(idx_T(k), 2);
        parent = dsuUnion(parent, u, v);
    end
    % Priorità: prima arco fittizio (t, s) se mancante, poi ordine lessicografico
    ordine_cand = [idx_ts, setdiff(1:size(G_ext, 1), [idx_T(:)', idx_ts], 'stable')];
    for k = ordine_cand
        if length(idx_T) == n - 1, break; end
        if ismember(k, idx_T), continue; end
        u = G_ext(k, 1); v = G_ext(k, 2);
        if dsuFind(parent, u) ~= dsuFind(parent, v)
            parent = dsuUnion(parent, u, v);
            idx_T(end+1, 1) = k; %#ok<AGROW>
        end
    end
    if length(idx_T) < n - 1
        error('Il grafo non è connesso: impossibile completare un albero di copertura.');
    end
end

function r = dsuFind(parent, x)
    while parent(x) ~= x
        x = parent(x);
    end
    r = x;
end

function parent = dsuUnion(parent, a, b)
    ra = dsuFind(parent, a);
    rb = dsuFind(parent, b);
    if ra ~= rb, parent(rb) = ra; end
end

function [C_conc, C_disc] = trovaCamminoAlbero(T, startNode, endNode)
    m_max = max(T(:));
    visited = false(m_max, 1);
    parent_node = zeros(m_max, 1);
    parent_edge = zeros(m_max, 1);
    parent_dir = zeros(m_max, 1);

    visited(startNode) = true;
    coda = startNode;
    idx_coda = 1;
    while idx_coda <= length(coda)
        u = coda(idx_coda); idx_coda = idx_coda + 1;
        if u == endNode, break; end
        for r = find(T(:, 1) == u)'
            v = T(r, 2);
            if ~visited(v)
                visited(v) = true; parent_node(v) = u; parent_edge(v) = r; parent_dir(v) = +1;
                coda(end+1) = v; %#ok<AGROW>
            end
        end
        for r = find(T(:, 2) == u)'
            v = T(r, 1);
            if ~visited(v)
                visited(v) = true; parent_node(v) = u; parent_edge(v) = r; parent_dir(v) = -1;
                coda(end+1) = v; %#ok<AGROW>
            end
        end
    end

    C_conc = zeros(0, 2); C_disc = zeros(0, 2);
    curr = endNode;
    while curr ~= startNode
        e = parent_edge(curr);
        if parent_dir(curr) == +1
            C_conc = [C_conc; T(e, :)]; %#ok<AGROW>
        else
            C_disc = [C_disc; T(e, :)]; %#ok<AGROW>
        end
        curr = parent_node(curr);
    end
end

function [cOut, AOut] = normalizzaCap(uIn, AIn, nome)
    if isempty(AIn)
        AOut = zeros(0, 2); cOut = zeros(0, 2); return;
    end
    AOut = double(AIn);
    if size(AOut, 2) ~= 2, error('%s deve avere 2 colonne.', nome); end
    uIn = double(uIn);
    if size(uIn, 1) ~= size(AOut, 1), error('u%s e %s devono avere stesse righe.', nome, nome); end
    if size(uIn, 2) == 2
        uCol = uIn(:, 2);
    elseif size(uIn, 2) == 1
        uCol = uIn(:);
    else
        error('u%s deve avere 1 colonna [capacità] o 2 colonne [costo, capacità].', nome);
    end
    cOut = [zeros(size(AOut, 1), 1), uCol];
end

function ok = verificaAlbero(T, n)
    if size(T, 1) ~= n - 1 || any(T(:) < 1) || any(T(:) > n) || any(T(:, 1) == T(:, 2))
        ok = false; return;
    end
    visited = false(n, 1); visited(1) = true; coda = 1; idx = 1;
    while idx <= length(coda)
        u = coda(idx); idx = idx + 1;
        vicini = [T(T(:, 1) == u, 2); T(T(:, 2) == u, 1)];
        for v = vicini'
            if ~visited(v), visited(v) = true; coda(end+1) = v; end %#ok<AGROW>
        end
    end
    ok = all(visited);
end

function [cOut, AOut, xOut] = ordinaArchi(cIn, AIn, xIn)
    if nargin < 3, xIn = []; end
    if isempty(AIn)
        AOut = zeros(0, 2); cOut = zeros(0, 2); xOut = zeros(0, 1); return;
    end
    [AOut, idx] = sortrows(AIn, [1, 2]);
    if isempty(cIn), cOut = zeros(size(AOut, 1), 2); else, cOut = cIn(idx, :); end
    if isempty(xIn), xOut = zeros(size(AOut, 1), 1); else, xOut = xIn(idx); end
end

function v = getFlussoMax(T, xT, L, U, xU, t, s)
    idx_T = find(T(:, 1) == t & T(:, 2) == s, 1);
    if ~isempty(idx_T), v = xT(idx_T); return; end
    idx_U = find(U(:, 1) == t & U(:, 2) == s, 1);
    if ~isempty(idx_U), v = xU(idx_U); return; end
    v = 0;
end

function [archi_ord, x_ord] = componiFlussoMaxFlow(T, xT, L, U, xU, t, s)
    all_A = [T; L; U];
    all_x = [xT(:); zeros(size(L, 1), 1); xU(:)];
    is_ts = (all_A(:, 1) == t & all_A(:, 2) == s);
    A_orig = all_A(~is_ts, :); x_orig = all_x(~is_ts);
    [A_orig, idx] = sortrows(A_orig, [1, 2]);
    x_orig = x_orig(idx);
    archi_ord = [A_orig; all_A(is_ts, :)];
    x_ord = [x_orig; all_x(is_ts)];
end

function deg_archi = stampaFlussi(T, cT, xT, L, U, cU, xU, t, s, tol)
    deg_archi = {};
    fprintf('Flussi in base T:\n');
    for i = 1:size(T, 1)
        tag_ts = ternaryStr(T(i, 1) == t && T(i, 2) == s, ' [FITTIZIO]', '');
        nota = '';
        if xT(i) < -tol
            nota = '  [NON AMMISSIBILE: x < 0]';
        elseif xT(i) > cT(i, 2) + tol
            nota = sprintf('  [NON AMMISSIBILE: x > u = %s]', formatNum(cT(i, 2)));
        elseif abs(xT(i)) <= tol
            nota = '  (Degenere: x = 0)';
            deg_archi{end+1} = sprintf('(%d,%d)[x=0]', T(i, 1), T(i, 2)); %#ok<AGROW>
        elseif isfinite(cT(i, 2)) && abs(xT(i) - cT(i, 2)) <= tol
            nota = '  (Degenere: x = u)';
            deg_archi{end+1} = sprintf('(%d,%d)[x=u]', T(i, 1), T(i, 2)); %#ok<AGROW>
        end
        fprintf('   x(%d, %d) = %-6s  [c = %-3s, u = %-4s]%s%s\n', ...
            T(i, 1), T(i, 2), formatNum(xT(i)), formatNum(cT(i, 1)), formatNum(cT(i, 2)), tag_ts, nota);
    end
    if ~isempty(U)
        fprintf('Flussi saturi in U (x = u):\n');
        for i = 1:size(U, 1)
            fprintf('   x(%d, %d) = %-6s  [u = %s]\n', U(i, 1), U(i, 2), formatNum(xU(i)), formatNum(cU(i, 2)));
        end
    else
        fprintf('Flussi saturi in U: nessuno (U = ∅)\n');
    end
    fprintf('Archi in L (x = 0): %s\n', formatSetArchi(L));
end

function stampaPotenziali(p, eqs)
    fprintf('\nPotenziali ai nodi (da π_1 = 0):\n');
    for i = 2:length(eqs), fprintf('   %s\n', eqs{i}); end
    fprintf('   ==> π = (%s)\n', formatNumList(p));
end

function s = formatCycle(c)
    parts = cell(1, length(c));
    for i = 1:length(c), parts{i} = sprintf('%d', c(i)); end
    s = strjoin(parts, ' - ');
end

function s = formatNumList(v)
    v = v(:)'; parts = cell(1, length(v));
    for i = 1:length(v), parts{i} = formatNum(v(i)); end
    s = strjoin(parts, ', ');
end

function s = formatListArchi(A)
    if isempty(A), s = '∅'; return; end
    parts = cell(1, size(A, 1));
    for i = 1:size(A, 1), parts{i} = sprintf('(%d,%d)', A(i, 1), A(i, 2)); end
    s = strjoin(parts, ', ');
end

function s = formatSetArchi(A)
    if isempty(A), s = '∅'; return; end
    s = ['{', formatListArchi(A), '}'];
end

function s = formatRegola(regola)
    if isnumeric(regola) && numel(regola) == 2
        s = sprintf('FORZATO (%d,%d) + BLAND', regola(1), regola(2));
    else
        s = upper(char(regola));
    end
end

function s = formatNum(x)
    if isinf(x), if x > 0, s = 'Inf'; else, s = '-Inf'; end; return; end
    if isnan(x), s = 'NaN'; return; end
    if abs(x - round(x)) < 1e-9
        s = sprintf('%d', round(x));
    else
        [N, D] = rat(x, 1e-8);
        if abs(D) <= 100 && abs(x - N/D) < 1e-8
            s = sprintf('%d/%d', N, D);
        else
            s = sprintf('%.4g', x);
        end
    end
end

function out = ternaryStr(cond, a, b)
    if cond, out = a; else, out = b; end
end
