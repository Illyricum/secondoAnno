function [res] = SimplessoRetiCapacitate_MIGLIORATO(cT, T, cL, L, cU, U, b, passi, modo, regola)
    % Algoritmo del Simplesso su Reti (Capacitate e Non Capacitate) con passaggi d'esame
    %
    % Uso:
    %   res = SimplessoRetiCapacitate_MIGLIORATO(cT, T, cL, L, cU, U, b)
    %   res = SimplessoRetiCapacitate_MIGLIORATO(cT, T, cL, L, cU, U, b, passi)
    %   res = SimplessoRetiCapacitate_MIGLIORATO(cT, T, cL, L, cU, U, b, passi, modo)
    %   res = SimplessoRetiCapacitate_MIGLIORATO(cT, T, cL, L, cU, U, b, passi, modo, regola)
    %
    % Convenzione bilancio flussi (standard E*x = b):
    %   Entranti - Uscenti = b_i  (b_i < 0 sorgente/offerta, b_i > 0 pozzo/domanda, b_i = 0 transito)
    %   Potenziali: pi_1 = 0,  pi_j - pi_i = c_ij  per ogni (i, j) in T
    %   Costo ridotto: c^pi_ij = c_ij + pi_i - pi_j
    %
    % Parametri:
    %   cT, cL, cU : matrici [costo, portata] (oppure solo [costo] -> portata = Inf). Possono essere [] se L o U vuoti.
    %   T, L, U    : matrici [nodo_partenza, nodo_arrivo]. L o U possono essere [].
    %   b          : vettore dei bilanci ai nodi (somma = 0).
    %   passi      : (opzionale, default Inf) numero massimo di iterazioni (Inf = fino all'ottimo).
    %   modo       : (opzionale, default 'min') 'min' oppure 'max'.
    %   regola     : (opzionale, default 'bland') 'bland' (lessicografica), 'dantzig' (max violazione)
    %                oppure [i, j] per forzare l'arco entrante alla prima iterazione.

    if nargin < 7
        error('Servono almeno 7 argomenti: (cT, T, cL, L, cU, U, b).');
    end
    if nargin < 8 || isempty(passi)
        passi = Inf;
    end
    if nargin < 9 || isempty(modo)
        modo = 'min';
    end
    if nargin < 10 || isempty(regola)
        regola = 'bland';
    end

    modo = lower(char(modo));
    if ~ismember(modo, {'min', 'max'})
        error('Il parametro modo deve essere ''min'' oppure ''max''.');
    end
    isMin = strcmp(modo, 'min');

    % Normalizzazione input (gestisce anche L = [], U = [] e cX a 1 colonna)
    b = double(b(:));
    m = length(b);
    [cT, T] = normalizzaInsieme(cT, T, 'T');
    [cL, L] = normalizzaInsieme(cL, L, 'L');
    [cU, U] = normalizzaInsieme(cU, U, 'U');

    if isempty(T) || m < 2
        error('Inserire almeno una base T non vuota e almeno 2 nodi in b.');
    end
    if size(T, 1) ~= m - 1
        error('T deve contenere esattamente m - 1 = %d archi (trovati %d).', m - 1, size(T, 1));
    end
    if abs(sum(b)) > 1e-7
        error('Il vettore b non è bilanciato: sum(b) = %s != 0.', formatNum(sum(b)));
    end
    if ~isempty(U) && any(isinf(cU(:, 2)))
        error('Un arco in U non può avere portata Inf (non può essere saturo).');
    end
    if any(cT(:, 2) < 0) || (~isempty(cL) && any(cL(:, 2) < 0)) || (~isempty(cU) && any(cU(:, 2) < 0))
        error('Le portate degli archi non possono essere negative.');
    end
    tutti_archi = [T; L; U];
    if size(unique(tutti_archi, 'rows'), 1) ~= size(tutti_archi, 1)
        error('Sono presenti archi (u, v) duplicati o ripetuti tra T, L e U.');
    end
    if ~verificaAlbero(T, m)
        error('Gli archi in T non formano un albero di copertura valido sui nodi 1..%d.', m);
    end

    % Ordinamento lessicografico iniziale
    [cT, T] = ordinaArchi(cT, T);
    [cL, L] = ordinaArchi(cL, L);
    [cU, U] = ordinaArchi(cU, U);

    fprintf('=========================================================================\n');
    fprintf(' SIMPLESSO SU RETI CAPACITATE (%s) — REGOLA: %s\n', upper(modo), formatRegola(regola));
    fprintf('=========================================================================\n');
    fprintf('Nodi: %d | b = [%s] (sum(b) = 0)\n', m, strjoin(arrayfun(@formatNum, b', 'UniformOutput', false), ', '));
    fprintf('Convenzione: Entranti - Uscenti = b_i  |  π_1 = 0, π_j - π_i = c_ij  |  c^π_ij = c_ij + π_i - π_j\n');

    % Calcolo flussi della base iniziale
    [xT, ~, xU] = calcolaFlussiBase(T, U, cU(:, 2), b, m);
    xL = zeros(size(L, 1), 1);

    tol = 1e-9;
    max_guard = 200;
    n_iter = 0;
    storia = [];
    righe_tb = table();
    stato_finale = 'IN_CORSO';

    while true
        % Controllo ammissibilità primale della base corrente
        viol_neg = xT < -tol;
        viol_cap = xT > cT(:, 2) + tol;
        nonAmm = any(viol_neg) || any(viol_cap);

        v = calcolaObiettivo(cT, xT, cU, xU);

        fprintf('\n----------------------- STATO CORRENTE (Iter %d) -----------------------\n', n_iter);
        deg_flussi = stampaFlussi(T, cT, xT, L, cL, U, cU, xU, tol);
        [archiTot, xTot] = costruisciVettoreFlussoTotale(T, xT, L, U, xU);
        fprintf('Vettore flusso completo x (ordine lessicografico archi):\n');
        fprintf('   Archi: %s\n', formatSetArchi(archiTot));
        fprintf('   x = (%s)\n', strjoin(arrayfun(@formatNum, xTot', 'UniformOutput', false), ', '));

        if nonAmm
            fprintf('>>> ATTENZIONE: BASE PRIMALE NON AMMISSIBILE (esistono x_ij < 0 o x_ij > u_ij)!\n');
        else
            fprintf('Valore funzione obiettivo attuale: v = %s\n', formatNum(v));
        end

        % Calcolo potenziali e costi ridotti
        [p, eq_pot] = calcolaPotenziali(cT(:, 1), T, m);
        stampaPotenziali(p, eq_pot);

        % Regola attiva per questa iterazione
        regola_iter = regola;
        if isnumeric(regola) && n_iter > 0
            regola_iter = 'bland';
        end
        [k_info, deg_opt] = calcolaCostiRidotti(p, cL, L, cU, U, isMin, regola_iter, tol);

        if isempty(deg_flussi)
            str_deg_f = 'Flussi NON degeneri';
        else
            str_deg_f = sprintf('Flussi DEGENERI (%s)', strjoin(cellstr(deg_flussi(:)'), ', '));
        end
        if isempty(deg_opt)
            str_deg_p = 'Potenziali NON degeneri';
        else
            str_deg_p = sprintf('Potenziali DEGENERI (c^π = 0 su %s)', strjoin(cellstr(deg_opt(:)'), ', '));
        end
        fprintf('Degenerazione: %s  |  %s\n', str_deg_f, str_deg_p);

        if nonAmm
            stato_finale = 'BASE_NON_AMMISSIBILE';
            if k_info.trovato
                fprintf('\nEsito: Base NON AMMISSIBILE (e neanche dualmente ottima).\n');
            else
                fprintf('\nEsito: Base NON AMMISSIBILE (ma dualmente ammissibile / costi ridotti OK).\n');
            end
            break;
        end

        if ~k_info.trovato
            stato_finale = 'OTTIMO';
            fprintf('\n=========================================================================\n');
            fprintf(' SOLUZIONE OTTIMA TROVATA!   v* = %s\n', formatNum(v));
            if ~isempty(deg_opt)
                fprintf(' Nota: presenti archi fuori base con c^π = 0 (%s) -> possibili ottimi alternativi.\n', ...
                    join(deg_opt(:)', ', '));
            end
            fprintf('=========================================================================\n');
            break;
        end

        if n_iter >= passi
            stato_finale = 'INTERROTTO_PASSI';
            fprintf('\n=========================================================================\n');
            fprintf(' RAGGIUNTO IL LIMITE DI %d ITERAZIONE/I.  v_attuale = %s (NON ancora ottimo)\n', passi, formatNum(v));
            fprintf('=========================================================================\n');
            break;
        end

        if n_iter >= max_guard
            stato_finale = 'MAX_ITER';
            warning('Raggiunto limite di sicurezza (%d iterazioni).', max_guard);
            break;
        end

        % Esecuzione di un passo del simplesso su reti
        n_iter = n_iter + 1;
        fprintf('\n==================== ITERAZIONE %d: PIVOT SU RETE ====================\n', n_iter);

        [cT, T, xT, cL, L, xL, cU, U, xU, passo_info] = ...
            eseguiPassoSimplesso(cT, T, xT, cL, L, xL, cU, U, xU, k_info, isMin, tol);

        if passo_info.illimitato
            stato_finale = 'ILLIMITATO';
            fprintf('\n=========================================================================\n');
            fprintf(' PROBLEMA ILLIMITATO! (θ = +Inf lungo il ciclo con arco entrante %s)\n', passo_info.entrante_str);
            fprintf('=========================================================================\n');
            break;
        end

        v_nuovo = calcolaObiettivo(cT, xT, cU, xU);
        fprintf('Aggiornamento obiettivo: v_nuovo = %s + (%s) = %s\n', ...
            formatNum(v), formatNum(passo_info.delta_v), formatNum(v_nuovo));

        % Riga tabella riassuntiva
        tb = table();
        tb.('Iter') = n_iter;
        tb.('v_Iniziale') = categorical(string(formatNum(v)));
        tb.('Arco_Entrante') = categorical(string(passo_info.entrante_str));
        tb.('c_Ridotto') = categorical(string(formatNum(k_info.ckl)));
        tb.('C_pos') = categorical(string(passo_info.Cpos_str));
        tb.('C_neg') = categorical(string(passo_info.Cneg_str));
        tb.('Theta') = categorical(string(formatNum(passo_info.theta)));
        tb.('Arco_Uscente') = categorical(string(passo_info.uscente_str));
        tb.('Delta_v') = categorical(string(formatNum(passo_info.delta_v)));
        tb.('v_Nuovo') = categorical(string(formatNum(v_nuovo)));
        righe_tb = [righe_tb; tb]; %#ok<AGROW>

        passo_info.iter = n_iter;
        passo_info.v_old = v;
        passo_info.v_new = v_nuovo;
        storia = [storia; passo_info]; %#ok<AGROW>
    end

    if ~isempty(righe_tb)
        fprintf('\n====================== TABELLA RIASSUNTIVA PASSI ======================\n');
        disp(righe_tb);
    end

    % Struct di ritorno completa
    [archiTot, xTot] = costruisciVettoreFlussoTotale(T, xT, L, U, xU);
    res = struct();
    res.stato = stato_finale;
    res.v = calcolaObiettivo(cT, xT, cU, xU);
    res.p = p;
    res.T = T;   res.cT = cT;   res.xT = xT;
    res.L = L;   res.cL = cL;   res.xL = xL;
    res.U = U;   res.cU = cU;   res.xU = xU;
    res.archiTot = archiTot;
    res.xTot = xTot;
    res.tabella = righe_tb;
    res.storia = storia;
end

% =========================================================================
% FUNZIONI PRINCIPALI DELL'ALGORITMO
% =========================================================================

function [xT, xL, xU] = calcolaFlussiBase(T, U, uU, b, m)
    nT = size(T, 1);
    xT = zeros(nT, 1);
    xL = zeros(0, 1); % dimensione aggiornata dal chiamante se serve
    xU = uU(:);

    b_res = b(:);
    for i = 1:size(U, 1)
        b_res(U(i, 1)) = b_res(U(i, 1)) + xU(i);
        b_res(U(i, 2)) = b_res(U(i, 2)) - xU(i);
    end

    attivo = true(nT, 1);
    deg = zeros(m, 1);
    for e = 1:nT
        deg(T(e, 1)) = deg(T(e, 1)) + 1;
        deg(T(e, 2)) = deg(T(e, 2)) + 1;
    end

    for step = 1:nT
        foglia = find(deg == 1, 1);
        if isempty(foglia)
            error('Impossibile calcolare i flussi su T: struttura ciclica o sconnessa.');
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

    % Pulizia piccoli residui numerici
    xT(abs(xT) < 1e-12) = 0;
end

function [p, eqs] = calcolaPotenziali(costiT, T, m)
    p = zeros(m, 1);
    visitato = false(m, 1);
    visitato(1) = true;
    coda = 1;
    eqs = strings(0, 1);
    eqs(end+1, 1) = "π_1 = 0";

    idx_coda = 1;
    while idx_coda <= length(coda)
        i = coda(idx_coda);
        idx_coda = idx_coda + 1;

        % Archi uscenti (i, j) in T: pi_j = pi_i + c_ij
        out_rows = find(T(:, 1) == i);
        for r = out_rows'
            j = T(r, 2);
            if ~visitato(j)
                visitato(j) = true;
                p(j) = p(i) + costiT(r);
                coda(end+1) = j; %#ok<AGROW>
                eqs(end+1, 1) = sprintf('(%d,%d) ∈ T: π_%d = π_%d + (%s) = %s', ...
                    i, j, j, i, formatNum(costiT(r)), formatNum(p(j))); %#ok<AGROW>
            end
        end

        % Archi entranti (j, i) in T: pi_j = pi_i - c_ji
        in_rows = find(T(:, 2) == i);
        for r = in_rows'
            j = T(r, 1);
            if ~visitato(j)
                visitato(j) = true;
                p(j) = p(i) - costiT(r);
                coda(end+1) = j; %#ok<AGROW>
                eqs(end+1, 1) = sprintf('(%d,%d) ∈ T: π_%d = π_%d - (%s) = %s', ...
                    j, i, j, i, formatNum(costiT(r)), formatNum(p(j))); %#ok<AGROW>
            end
        end
    end

    if ~all(visitato)
        error('T non è connesso: impossibile determinare tutti i potenziali.');
    end
    p(abs(p) < 1e-12) = 0;
end

function [k_info, deg_opt] = calcolaCostiRidotti(p, cL, L, cU, U, isMin, regola, tol)
    % Lista unificata ordinata lessicograficamente: [u, v, flag(0=L,1=U), idx_orig, costo]
    nL = size(L, 1);
    nU = size(U, 1);
    elenco = zeros(nL + nU, 5);
    if nL > 0
        elenco(1:nL, :) = [L, zeros(nL, 1), (1:nL)', cL(:, 1)];
    end
    if nU > 0
        elenco(nL+1:end, :) = [U, ones(nU, 1), (1:nU)', cU(:, 1)];
    end
    if ~isempty(elenco)
        elenco = sortrows(elenco, [1, 2, 3]);
    end

    fprintf('\nCosti ridotti c^π_ij = c_ij + π_i - π_j (in ordine lessicografico):\n');
    if isempty(elenco)
        fprintf('   (nessun arco fuori base)\n');
    end

    candidati = [];
    deg_opt = strings(0, 1);

    for r = 1:size(elenco, 1)
        u = elenco(r, 1);
        v = elenco(r, 2);
        flag = elenco(r, 3);
        idx_orig = elenco(r, 4);
        cij = elenco(r, 5);
        ckl = cij + p(u) - p(v);
        if abs(ckl) < tol, ckl = 0; end

        if flag == 0
            set_str = 'L';
            viola = (isMin && ckl < -tol) || (~isMin && ckl > tol);
        else
            set_str = 'U';
            viola = (isMin && ckl > tol) || (~isMin && ckl < -tol);
        end

        stato_str = 'OK';
        if abs(ckl) <= tol
            stato_str = 'OK (Degenere: c^π = 0)';
            deg_opt(end+1, 1) = sprintf('(%d,%d)[%s]', u, v, set_str); %#ok<AGROW>
        elseif viola
            stato_str = 'VIOLA OTTIMALITÀ (candidato entrante)';
            candidati = [candidati; u, v, flag, idx_orig, ckl]; %#ok<AGROW>
        end

        fprintf('   Arco (%d, %d) [%s]:  c^π = %s + (%s) - (%s) = %s   -->  %s\n', ...
            u, v, set_str, formatNum(cij), formatNum(p(u)), formatNum(p(v)), formatNum(ckl), stato_str);
    end

    k_info = struct('trovato', false, 'riga', -1, 'daU', false, 'arco', [], 'ckl', 0);
    if isempty(candidati)
        return;
    end

    scelto_idx = 1; % default Bland (primo in ordine lessicografico)
    if isnumeric(regola) && numel(regola) == 2
        idx_forz = find(candidati(:, 1) == regola(1) & candidati(:, 2) == regola(2), 1);
        if ~isempty(idx_forz)
            scelto_idx = idx_forz;
        else
            warning('Arco forzato (%d,%d) non viola le condizioni di ottimalità: uso regola di Bland.', regola(1), regola(2));
        end
    elseif ischar(regola) || isstring(regola)
        if strcmpi(char(regola), 'dantzig')
            [~, scelto_idx] = max(abs(candidati(:, 5)));
        end
    end

    k_info.trovato = true;
    k_info.arco = candidati(scelto_idx, 1:2);
    k_info.daU = (candidati(scelto_idx, 3) == 1);
    k_info.riga = candidati(scelto_idx, 4);
    k_info.ckl = candidati(scelto_idx, 5);
end

function [cT, T, xT, cL, L, xL, cU, U, xU, info] = ...
        eseguiPassoSimplesso(cT, T, xT, cL, L, xL, cU, U, xU, k_info, ~, tol)

    kVett = k_info.arco;
    daU = k_info.daU;
    riga_k = k_info.riga;

    if daU
        src_str = 'U';
    else
        src_str = 'L';
    end

    fprintf('1) Arco entrante:   k = (%d, %d) da %s   (c^π_k = %s)\n', ...
        kVett(1), kVett(2), src_str, formatNum(k_info.ckl));

    % Trova il cammino unico in T da kVett(2) a kVett(1)
    [C_conc_T, C_disc_T] = trovaCamminoAlbero(T, kVett(2), kVett(1));
    C_conc = [kVett; C_conc_T];
    C_disc = C_disc_T;

    if daU
        % Entrando da U il flusso su k diminuisce: C- = concorde con k, C+ = discorde
        Cpos = C_disc;
        Cneg = C_conc;
    else
        % Entrando da L il flusso su k aumenta: C+ = concorde con k, C- = discorde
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

    % Inserimento temporaneo di k in T
    if daU
        T = [T; U(riga_k, :)];
        cT = [cT; cU(riga_k, :)];
        xT = [xT; xU(riga_k)];
        U(riga_k, :) = [];
        cU(riga_k, :) = [];
        xU(riga_k) = [];
    else
        T = [T; L(riga_k, :)];
        cT = [cT; cL(riga_k, :)];
        xT = [xT; 0];
        L(riga_k, :) = [];
        cL(riga_k, :) = [];
        if ~isempty(xL), xL(riga_k) = []; end
    end

    % Riordino lessicografico di T (così l'indice di riga coincide con la priorità di Bland)
    [cT, T, xT] = ordinaArchi(cT, T, xT);

    % Calcolo candidati theta su C- (x_ij) e su C+ (u_ij - x_ij)
    fprintf('3) Calcolo spostamento massimo θ:\n');
    th_neg = Inf; idx_neg = Inf;
    cand_tutti = []; % [theta_val, indice_in_T, dest(0=L,1=U)]

    for i = 1:size(Cneg, 1)
        idx = find(T(:, 1) == Cneg(i, 1) & T(:, 2) == Cneg(i, 2), 1);
        th_i = xT(idx);
        fprintf('   (%d, %d) ∈ C- :  x = %s\n', Cneg(i, 1), Cneg(i, 2), formatNum(th_i));
        cand_tutti = [cand_tutti; th_i, idx, 0]; %#ok<AGROW>
        if th_i < th_neg - tol || (abs(th_i - th_neg) <= tol && idx < idx_neg)
            th_neg = th_i;
            idx_neg = idx;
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
            th_pos = th_i;
            idx_pos = idx;
        end
    end

    info = struct();
    info.entrante_str = sprintf('(%d,%d)[%s]', kVett(1), kVett(2), src_str);
    info.Cpos_str = Cpos_str;
    info.Cneg_str = Cneg_str;
    info.illimitato = false;

    % Scelta di theta e arco uscente (con regola di Bland in caso di parità)
    if th_neg < th_pos - tol || (abs(th_neg - th_pos) <= tol && idx_neg < idx_pos)
        th = th_neg;
        idx_out = idx_neg;
        vaInU = false;
    else
        th = th_pos;
        idx_out = idx_pos;
        vaInU = true;
    end

    if isinf(th)
        info.illimitato = true;
        info.theta = Inf;
        info.uscente_str = '-';
        info.delta_v = NaN;
        return;
    end

    if abs(th) < tol, th = 0; end
    hVett = T(idx_out, :);
    dest_str = ternaryStr(vaInU, 'U', 'L');

    n_parita = sum(abs(cand_tutti(:, 1) - th) <= tol);
    nota_parita = '';
    if n_parita > 1
        nota_parita = ' (scelto con regola di Bland per parità)';
    end
    nota_deg = '';
    if th == 0
        nota_deg = ' [PASSO DEGENERE]';
    end

    fprintf('   ==> θ = min{θ- = %s, θ+ = %s} = %s%s\n', ...
        formatNum(th_neg), formatNum(th_pos), formatNum(th), nota_deg);
    fprintf('4) Arco uscente:    h = (%d, %d) -> va in %s%s\n', ...
        hVett(1), hVett(2), dest_str, nota_parita);

    % Aggiornamento flussi sul ciclo
    for i = 1:size(Cpos, 1)
        idx = find(T(:, 1) == Cpos(i, 1) & T(:, 2) == Cpos(i, 2), 1);
        xT(idx) = xT(idx) + th;
    end
    for i = 1:size(Cneg, 1)
        idx = find(T(:, 1) == Cneg(i, 1) & T(:, 2) == Cneg(i, 2), 1);
        xT(idx) = xT(idx) - th;
    end
    xT(abs(xT) < tol) = 0;

    % Variazione funzione obiettivo
    if daU
        delta_v = -th * k_info.ckl;
    else
        delta_v = +th * k_info.ckl;
    end
    if abs(delta_v) < tol, delta_v = 0; end

    % Rimozione arco uscente da T verso L o U
    if vaInU
        U = [U; T(idx_out, :)];
        cU = [cU; cT(idx_out, :)];
        xU = [xU; cT(idx_out, 2)];
    else
        L = [L; T(idx_out, :)];
        cL = [cL; cT(idx_out, :)];
    end
    T(idx_out, :) = [];
    cT(idx_out, :) = [];
    xT(idx_out) = [];

    % Riordino finale
    [cT, T, xT] = ordinaArchi(cT, T, xT);
    [cL, L] = ordinaArchi(cL, L);
    xL = zeros(size(L, 1), 1);
    [cU, U, xU] = ordinaArchi(cU, U, xU);

    info.theta = th;
    info.uscente_str = sprintf('(%d,%d)->%s', hVett(1), hVett(2), dest_str);
    info.delta_v = delta_v;
end

function [C_conc, C_disc] = trovaCamminoAlbero(T, startNode, endNode)
    % BFS sull'albero T da startNode a endNode; classifica archi in concordi e discordi
    m_max = max(T(:));
    visited = false(m_max, 1);
    parent_node = zeros(m_max, 1);
    parent_edge = zeros(m_max, 1);
    parent_dir = zeros(m_max, 1); % +1 se percorso nel verso dell'arco, -1 se contromano

    visited(startNode) = true;
    coda = startNode;
    idx_coda = 1;

    while idx_coda <= length(coda)
        u = coda(idx_coda);
        idx_coda = idx_coda + 1;
        if u == endNode
            break;
        end

        out_r = find(T(:, 1) == u);
        for r = out_r'
            v = T(r, 2);
            if ~visited(v)
                visited(v) = true;
                parent_node(v) = u;
                parent_edge(v) = r;
                parent_dir(v) = +1;
                coda(end+1) = v; %#ok<AGROW>
            end
        end

        in_r = find(T(:, 2) == u);
        for r = in_r'
            v = T(r, 1);
            if ~visited(v)
                visited(v) = true;
                parent_node(v) = u;
                parent_edge(v) = r;
                parent_dir(v) = -1;
                coda(end+1) = v; %#ok<AGROW>
            end
        end
    end

    if ~visited(endNode)
        error('Impossibile trovare il ciclo fondamentale in T tra %d e %d.', startNode, endNode);
    end

    C_conc = zeros(0, 2);
    C_disc = zeros(0, 2);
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

% =========================================================================
% FUNZIONI DI STAMPA E SUPPORTO
% =========================================================================

function [cOut, AOut] = normalizzaInsieme(cIn, AIn, nome)
    if isempty(AIn)
        AOut = zeros(0, 2);
        cOut = zeros(0, 2);
        return;
    end
    AOut = double(AIn);
    if size(AOut, 2) ~= 2
        error('La matrice %s deve avere 2 colonne [partenza, arrivo].', nome);
    end
    cIn = double(cIn);
    if size(cIn, 1) ~= size(AOut, 1)
        error('c%s e %s devono avere lo stesso numero di righe.', nome, nome);
    end
    if size(cIn, 2) == 1
        % Rete non capacitata: portata = Inf
        cOut = [cIn, inf(size(cIn, 1), 1)];
    elseif size(cIn, 2) == 2
        cOut = cIn;
    else
        error('c%s deve avere 1 colonna [costo] oppure 2 colonne [costo, portata].', nome);
    end
end

function ok = verificaAlbero(T, m)
    if size(T, 1) ~= m - 1 || any(T(:) < 1) || any(T(:) > m) || any(T(:, 1) == T(:, 2))
        ok = false; return;
    end
    visited = false(m, 1);
    visited(1) = true;
    coda = 1;
    idx = 1;
    while idx <= length(coda)
        u = coda(idx); idx = idx + 1;
        vicini = [T(T(:, 1) == u, 2); T(T(:, 2) == u, 1)];
        for v = vicini'
            if ~visited(v)
                visited(v) = true;
                coda(end+1) = v; %#ok<AGROW>
            end
        end
    end
    ok = all(visited);
end

function [cOut, AOut, xOut] = ordinaArchi(cIn, AIn, xIn)
    if nargin < 3, xIn = []; end
    if isempty(AIn)
        AOut = zeros(0, 2);
        cOut = zeros(0, 2);
        xOut = zeros(0, 1);
        return;
    end
    [AOut, idx] = sortrows(AIn, [1, 2]);
    if isempty(cIn)
        cOut = zeros(size(AOut, 1), 2);
    else
        cOut = cIn(idx, :);
    end
    if isempty(xIn)
        xOut = zeros(size(AOut, 1), 1);
    else
        xOut = xIn(idx);
    end
end

function v = calcolaObiettivo(cT, xT, cU, xU)
    v = 0;
    if ~isempty(xT), v = v + cT(:, 1)' * xT; end
    if ~isempty(xU), v = v + cU(:, 1)' * xU; end
    if abs(v) < 1e-12, v = 0; end
end

function deg_flussi = stampaFlussi(T, cT, xT, L, cL, U, cU, xU, tol)
    deg_flussi = strings(0, 1);
    fprintf('Flussi in base T:\n');
    for i = 1:size(T, 1)
        nota = '';
        if xT(i) < -tol
            nota = '  [NON AMMISSIBILE: x < 0]';
        elseif xT(i) > cT(i, 2) + tol
            nota = sprintf('  [NON AMMISSIBILE: x > u = %s]', formatNum(cT(i, 2)));
        elseif abs(xT(i)) <= tol
            nota = '  (Degenere: x = 0)';
            deg_flussi(end+1, 1) = sprintf('x(%d,%d)=0', T(i, 1), T(i, 2)); %#ok<AGROW>
        elseif isfinite(cT(i, 2)) && abs(xT(i) - cT(i, 2)) <= tol
            nota = '  (Degenere: x = u)';
            deg_flussi(end+1, 1) = sprintf('x(%d,%d)=u', T(i, 1), T(i, 2)); %#ok<AGROW>
        end
        fprintf('   x(%d, %d) = %-6s  [c = %-4s, u = %-4s]%s\n', ...
            T(i, 1), T(i, 2), formatNum(xT(i)), formatNum(cT(i, 1)), formatNum(cT(i, 2)), nota);
    end

    if ~isempty(U)
        fprintf('Flussi saturi in U (x = u):\n');
        for i = 1:size(U, 1)
            fprintf('   x(%d, %d) = %-6s  [c = %-4s, u = %-4s]\n', ...
                U(i, 1), U(i, 2), formatNum(xU(i)), formatNum(cU(i, 1)), formatNum(cU(i, 2)));
        end
    else
        fprintf('Flussi saturi in U: nessuno (U = ∅)\n');
    end

    if ~isempty(L)
        fprintf('Archi in L (x = 0): %s\n', formatSetArchi(L));
    else
        fprintf('Archi in L: nessuno (L = ∅)\n');
    end
    [~] = cL;
end

function [archiTot, xTot] = costruisciVettoreFlussoTotale(T, xT, L, U, xU)
    archi = [T; L; U];
    flussi = [xT(:); zeros(size(L, 1), 1); xU(:)];
    if isempty(archi)
        archiTot = zeros(0, 2);
        xTot = zeros(0, 1);
        return;
    end
    [archiTot, idx] = sortrows(archi, [1, 2]);
    xTot = flussi(idx);
end

function stampaPotenziali(p, eqs)
    fprintf('\nPotenziali ai nodi (da π_1 = 0):\n');
    for i = 2:length(eqs)
        fprintf('   %s\n', eqs(i));
    end
    fprintf('   ==> π = [%s]\n', strjoin(arrayfun(@formatNum, p', 'UniformOutput', false), ', '));
end

function s = formatSetArchi(A)
    if isempty(A)
        s = '∅';
        return;
    end
    parts = strings(size(A, 1), 1);
    for i = 1:size(A, 1)
        parts(i) = sprintf('(%d,%d)', A(i, 1), A(i, 2));
    end
    s = "{" + join(parts(:)', ', ') + "}";
end

function s = formatRegola(regola)
    if isnumeric(regola) && numel(regola) == 2
        s = sprintf('FORZATO (%d,%d) + BLAND', regola(1), regola(2));
    else
        s = upper(char(regola));
    end
end

function s = formatNum(x)
    if isinf(x)
        if x > 0, s = 'Inf'; else, s = '-Inf'; end
        return;
    end
    if isnan(x)
        s = 'NaN'; return;
    end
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