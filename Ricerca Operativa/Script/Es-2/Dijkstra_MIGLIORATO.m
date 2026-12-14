function [res] = Dijkstra_MIGLIORATO(c, G, start, n, disegna)
    % Algoritmo di Dijkstra per albero dei cammini di costo minimo + formulazione
    % e soluzione completa in termini di Flusso su Reti (con passaggi d'esame).
    %
    % Uso:
    %   res = Dijkstra_MIGLIORATO(c, G)                     % default: start = 1, n = max(G(:))
    %   res = Dijkstra_MIGLIORATO(c, G, start)
    %   res = Dijkstra_MIGLIORATO(c, G, start, n)
    %   res = Dijkstra_MIGLIORATO(c, G, start, n, true)     % apre anche il disegno grafico di T
    %
    % Parametri:
    %   c       : vettore colonna dei costi [c_ij] OPPURE matrice a 2 colonne [c_ij, u_ij]
    %             (se passi [costo, capacità] dall'Es. 1, prende in automatico solo la 1ª colonna).
    %   G       : matrice m x 2 degli archi [nodo_partenza, nodo_arrivo].
    %   start   : (opzionale, default 1) nodo radice dell'albero dei cammini minimi.
    %   n       : (opzionale, default max(G(:))) numero totale di nodi del grafo.
    %   disegna : (opzionale, default false) true per aprire la figura MATLAB dell'albero T.

    if nargin < 2
        error('Servono almeno 2 argomenti: (c, G).');
    end
    if nargin < 3 || isempty(start)
        start = 1;
    end
    if nargin < 4
        n = [];
    end
    if nargin < 5 || isempty(disegna)
        disegna = false;
    end

    % Permette la chiamata a 4 argomenti (c, G, start, true) omettendo n
    if islogical(n)
        disegna = n;
        n = [];
    end

    if isempty(G) || isempty(c)
        error('Le matrici c e G non possono essere vuote.');
    end
    G = double(G);
    c_in = double(c);

    if size(G, 2) ~= 2
        error('G deve avere esattamente 2 colonne: [partenza, arrivo].');
    end
    if size(c_in, 1) ~= size(G, 1)
        error('c e G devono avere lo stesso numero di righe (archi).');
    end
    if size(c_in, 2) == 2
        fprintf('Nota: c ha 2 colonne [costo, capacità] -> uso la 1ª colonna (costi) e ignoro le capacità.\n');
        c = c_in(:, 1);
    elseif size(c_in, 2) == 1
        c = c_in(:);
    else
        error('c deve avere 1 colonna [costo] oppure 2 colonne [costo, capacità].');
    end

    if isempty(n)
        n = max(G(:));
    end
    n = double(n);
    start = double(start);

    if any(G(:) < 1) || any(G(:) > n) || any(G(:) ~= round(G(:)))
        error('Gli indici dei nodi in G devono essere interi compresi tra 1 e %d.', n);
    end
    if start < 1 || start > n || start ~= round(start)
        error('Il nodo radice start deve essere un intero tra 1 e %d.', n);
    end
    if any(c < -1e-12)
        error('Dijkstra non è applicabile: trovati costi negativi (min c = %s).', formatNum(min(c)));
    end
    c(abs(c) < 1e-12) = 0;

    % Ordinamento lessicografico degli archi e controllo duplicati
    [G, idx_ord] = sortrows(G, [1, 2]);
    c = c(idx_ord);
    if size(unique(G, 'rows'), 1) ~= size(G, 1)
        error('Trovati archi paralleli duplicati (i, j) in G.');
    end

    tol = 1e-9;

    fprintf('=========================================================================\n');
    fprintf(' ALGORITMO DI DIJKSTRA — ALBERO DEI CAMMINI MINIMI (Radice r = %d)\n', start);
    fprintf('=========================================================================\n');
    fprintf('Nodi: %d | Archi: %d\n', n, size(G, 1));
    fprintf('Ordine lessicografico archi: %s\n', formatListArchi(G));

    % =====================================================================
    % 1) ESECUZIONE PASSO-PASSO DI DIJKSTRA
    % =====================================================================
    pi_vec = inf(n, 1);
    pred = zeros(n, 1);
    pi_vec(start) = 0;
    pred(start) = start;
    N = 1:n;

    righe_tb = table();
    iter = 0;

    fprintf('\nInizializzazione:\n');
    fprintf('   N = {%s}\n', formatNumList(N));
    fprintf('   π = (%s)\n', formatNumList(pi_vec));
    fprintf('   p = (%s)\n', formatNumList(pred));

    while ~isempty(N)
        [min_val, idx_min] = min(pi_vec(N));
        if isinf(min_val)
            fprintf('\nATTENZIONE: nodi residui {%s} NON raggiungibili dalla radice %d.\n', ...
                formatNumList(N), start);
            break;
        end

        iter = iter + 1;
        i = N(idx_min);
        N(idx_min) = [];

        fprintf('\n---------------------- ITERAZIONE %d ----------------------\n', iter);
        fprintf('Nodo estratto: i = %d  (π_%d = %s)   |   N residuo = {%s}\n', ...
            i, i, formatNum(pi_vec(i)), formatNumList(N));

        rows = find(G(:, 1) == i);
        FS_nodes = G(rows, 2);
        FS_costs = c(rows);

        if isempty(FS_nodes)
            fprintf('FS(%d) = ∅ (nessun arco uscente)\n', i);
        else
            fprintf('FS(%d) = {%s}\n', i, formatNumList(FS_nodes));
            for k = 1:length(FS_nodes)
                j = FS_nodes(k);
                cij = FS_costs(k);
                pi_j = pi_vec(j);
                pi_upd = pi_vec(i) + cij;

                if pi_j > pi_upd + tol
                    stato = sprintf('SI (%s > %s)  ==>  aggiorno π_%d = %s, p_%d = %d', ...
                        formatNum(pi_j), formatNum(pi_upd), j, formatNum(pi_upd), j, i);
                    pi_vec(j) = pi_upd;
                    pred(j) = i;
                elseif abs(pi_j - pi_upd) <= tol
                    stato = sprintf('NO (%s = %s)  [parità: cammino minimo alternativo]', ...
                        formatNum(pi_j), formatNum(pi_upd));
                else
                    stato = sprintf('NO (%s <= %s)', formatNum(pi_j), formatNum(pi_upd));
                end

                fprintf('   j = %d (c_%d,%d = %s):  π_%d > π_%d + c_%d,%d ?  %s\n', ...
                    j, i, j, formatNum(cij), j, i, i, j, stato);
            end
        end

        fprintf('Stato aggiornato:\n');
        fprintf('   π = (%s)\n', formatNumList(pi_vec));
        fprintf('   p = (%s)\n', formatNumList(pred));

        tb = table();
        tb.('Iter') = iter;
        tb.('i') = i;
        if isempty(N)
            tb.('N_residuo') = categorical("∅");
        else
            tb.('N_residuo') = categorical(string(['{', formatNumList(N), '}']));
        end
        tb.('pi') = categorical(string(['(', formatNumList(pi_vec), ')']));
        tb.('p') = categorical(string(['(', formatNumList(pred), ')']));
        righe_tb = [righe_tb; tb]; %#ok<AGROW>
    end

    fprintf('\n=================== TABELLA RIASSUNTIVA DIJKSTRA ===================\n');
    disp(righe_tb);

    % =====================================================================
    % 2) COSTRUZIONE ALBERO T, CAMMINI MINIMI E DISEGNO ASCII
    % =====================================================================
    raggiungibili = find(isfinite(pi_vec));
    non_raggiungibili = find(~isfinite(pi_vec));

    T_raw = zeros(0, 2);
    for j = 1:n
        if j ~= start && isfinite(pi_vec(j))
            T_raw = [T_raw; pred(j), j]; %#ok<AGROW>
        end
    end

    in_T = false(size(G, 1), 1);
    for k = 1:size(T_raw, 1)
        idx_e = find(G(:, 1) == T_raw(k, 1) & G(:, 2) == T_raw(k, 2), 1);
        in_T(idx_e) = true;
    end

    T = G(in_T, :);
    cT = c(in_T);
    L = G(~in_T, :);
    cL = c(~in_T);

    fprintf('=========================================================================\n');
    fprintf(' ALBERO DEI CAMMINI DI COSTO MINIMO (Radice %d)\n', start);
    fprintf('=========================================================================\n');
    fprintf('Archi dell''albero T = %s\n', formatSetArchi(T));
    fprintf('Archi fuori base  L = %s\n', formatSetArchi(L));

    fprintf('\nCammini minimi dalla radice %d:\n', start);
    for j = 1:n
        if j == start
            fprintf('   %d -> %d : costo π_%d = 0 (radice)\n', start, start, start);
        elseif ~isfinite(pi_vec(j))
            fprintf('   %d -> %d : NON RAGGIUNGIBILE (π_%d = Inf)\n', start, j, j);
        else
            path_j = ricostruisciCammino(pred, start, j);
            fprintf('   %d -> %d : %s   (costo π_%d = %s)\n', ...
                start, j, formatPath(path_j), j, formatNum(pi_vec(j)));
        end
    end

    fprintf('\nSchema ad albero di T (per disegnarlo sul foglio):\n');
    stampaAlberoASCII(T, cT, start, '', true, true);

    % =====================================================================
    % 3) SOLUZIONE IN TERMINI DI FLUSSO SU RETI (NON CAPACITATO)
    % =====================================================================
    fprintf('\n=========================================================================\n');
    fprintf(' SOLUZIONE IN TERMINI DI FLUSSO SU RETI (min c^T x, E*x = b, x >= 0)\n');
    fprintf('=========================================================================\n');

    n_ragg = length(raggiungibili);
    b_flow = zeros(n, 1);
    b_flow(raggiungibili) = 1;
    b_flow(start) = -(n_ragg - 1);

    fprintf('1) Formulazione equivalente (rete non capacitata, U = ∅):\n');
    fprintf('   Bilanci ai nodi (Entranti - Uscenti = b_i):\n');
    fprintf('   b = (%s)   [radice %d: offerta %d; altri nodi raggiungibili: domanda +1]\n', ...
        formatNumList(b_flow), start, b_flow(start));
    if ~isempty(non_raggiungibili)
        fprintf('   (Nodi non raggiungibili {%s} impostati a b_i = 0)\n', formatNumList(non_raggiungibili));
    end

    % Flusso su ogni arco (u, v) in T = numero di nodi nel sottoalbero radicato in v
    xT = zeros(size(T, 1), 1);
    for k = 1:size(T, 1)
        xT(k) = contaSottoalbero(T, T(k, 2));
    end
    xL = zeros(size(L, 1), 1);

    x_tot = zeros(size(G, 1), 1);
    x_tot(in_T) = xT;

    fprintf('\n2) Base ottima (T, L) e flussi:\n');
    fprintf('   Archi in base T (x_ij = numero di nodi nel sottoalbero di j):\n');
    for k = 1:size(T, 1)
        fprintf('      x(%d, %d) = %-4s   [c = %s]\n', ...
            T(k, 1), T(k, 2), formatNum(xT(k)), formatNum(cT(k)));
    end
    fprintf('   Archi fuori base L (x_ij = 0): %s\n', formatSetArchi(L));
    fprintf('   Ordine archi:  %s\n', formatListArchi(G));
    fprintf('   Vettore x*  = (%s)\n', formatNumList(x_tot));

    v_flusso = c' * x_tot;
    somma_pi = sum(pi_vec(raggiungibili));
    somma_cT = sum(cT);

    fprintf('\n3) Valore ottimo funzione obiettivo:\n');
    fprintf('   v* (flusso su reti) = c^T x* = Σ π_j = %s\n', formatNum(v_flusso));
    if abs(v_flusso - somma_pi) > 1e-7
        warning('Discrepanza numerica tra c^T x* (%g) e sum(pi) (%g).', v_flusso, somma_pi);
    end
    fprintf('   (Nota: la somma dei costi dei soli archi di T è Σ_{T} c_ij = %s — NON è v* del flusso!)\n', ...
        formatNum(somma_cT));

    % Verifica ottimalità duale (costi ridotti su L) e degenerazione
    fprintf('\n4) Potenziali ottimi e verifica costi ridotti su L (c^π_ij = c_ij + π_i - π_j >= 0):\n');
    fprintf('   π* = (%s)\n', formatNumList(pi_vec));

    costi_ridotti_L = zeros(size(L, 1), 1);
    deg_pot = {};
    for k = 1:size(L, 1)
        u = L(k, 1);
        v = L(k, 2);
        if isfinite(pi_vec(u)) && isfinite(pi_vec(v))
            ckl = cL(k) + pi_vec(u) - pi_vec(v);
            if abs(ckl) < tol, ckl = 0; end
            costi_ridotti_L(k) = ckl;
            if abs(ckl) <= tol
                nota = 'OK (Degenere: c^π = 0 -> albero ottimo alternativo!)';
                deg_pot{end+1} = sprintf('(%d,%d)', u, v); %#ok<AGROW>
            elseif ckl > tol
                nota = 'OK (> 0)';
            else
                nota = 'ERRORE (< 0)';
            end
            fprintf('      Arco (%d, %d) ∈ L:  c^π = %s + (%s) - (%s) = %s   -->  %s\n', ...
                u, v, formatNum(cL(k)), formatNum(pi_vec(u)), formatNum(pi_vec(v)), formatNum(ckl), nota);
        else
            costi_ridotti_L(k) = NaN;
            fprintf('      Arco (%d, %d) ∈ L:  incide su nodo non raggiungibile\n', u, v);
        end
    end

    fprintf('\nRiepilogo degenerazione soluzione ottima:\n');
    if all(xT > tol)
        fprintf('   Flusso x*:     NON DEGENERE (tutti gli archi in T hanno x_ij >= 1 > 0)\n');
    else
        fprintf('   Flusso x*:     DEGENERE\n');
    end
    if isempty(deg_pot)
        fprintf('   Potenziali π*: NON DEGENERI (albero dei cammini minimi UNICO)\n');
    else
        fprintf('   Potenziali π*: DEGENERI (c^π = 0 su %s -> esistono alberi ottimi alternativi)\n', ...
            strjoin(deg_pot, ', '));
    end
    fprintf('=========================================================================\n');

    % =====================================================================
    % 4) DISEGNO GRAFICO OPZIONALE (MATLAB digraph)
    % =====================================================================
    if disegna
        try
            disegnaGrafoAlbero(G, c, x_tot, in_T, pi_vec, start, n);
        catch ME
            warning('Impossibile disegnare il grafo con digraph: %s', ME.message);
        end
    end

    % Struct di ritorno
    res = struct();
    res.potenziali = pi_vec(:)';
    res.predecessori = pred(:)';
    res.T = T;
    res.cT = cT;
    res.xT = xT;
    res.L = L;
    res.cL = cL;
    res.xL = xL;
    res.b = b_flow;
    res.archi_ordinati = G;
    res.x_tot = x_tot;
    res.v_flusso = v_flusso;
    res.somma_cT = somma_cT;
    res.costi_ridotti_L = costi_ridotti_L;
    res.raggiungibili = raggiungibili(:)';
    res.tabella = righe_tb;
end

% =========================================================================
% FUNZIONI DI SUPPORTO
% =========================================================================

function path = ricostruisciCammino(pred, start, target)
    path = target;
    curr = target;
    guard = 0;
    while curr ~= start && guard <= length(pred) + 1
        curr = pred(curr);
        path = [curr, path]; %#ok<AGROW>
        guard = guard + 1;
    end
end

function cnt = contaSottoalbero(T, nodo)
    cnt = 1;
    figli = T(T(:, 1) == nodo, 2);
    for k = 1:length(figli)
        cnt = cnt + contaSottoalbero(T, figli(k));
    end
end

function stampaAlberoASCII(T, cT, nodo, prefisso, isLast, isRoot)
    if isRoot
        fprintf('   (%d) [radice]\n', nodo);
        nuovo_pref = '   ';
    else
        nuovo_pref = prefisso;
    end
    idx_figli = find(T(:, 1) == nodo);
    for k = 1:length(idx_figli)
        r = idx_figli(k);
        figlio = T(r, 2);
        ultimo = (k == length(idx_figli));
        ramo = ternaryStr(ultimo, '└── ', '├── ');
        x_arco = contaSottoalbero(T, figlio);
        fprintf('%s%s--[c=%s, x=%d]--> (%d)\n', ...
            nuovo_pref, ramo, formatNum(cT(r)), x_arco, figlio);
        est = ternaryStr(ultimo, '    ', '│   ');
        stampaAlberoASCII(T, cT, figlio, [nuovo_pref, est], ultimo, false);
    end
end

function disegnaGrafoAlbero(G, c, x_tot, in_T, pi_vec, start, n)
    dg = digraph(G(:, 1), G(:, 2), c, n);
    figure('Name', sprintf('Albero cammini minimi (radice %d)', start), 'Color', 'w');
    p = plot(dg, 'Layout', 'layered', 'Direction', 'right', ...
        'NodeColor', [0.2 0.45 0.85], 'MarkerSize', 9, 'ArrowSize', 11, ...
        'EdgeColor', [0.75 0.75 0.75], 'LineWidth', 1.2);

    % Etichette nodi: numero + potenziale pi
    n_labels = cell(1, n);
    for i = 1:n
        n_labels{i} = sprintf('%d (π=%s)', i, formatNum(pi_vec(i)));
    end
    p.NodeLabel = n_labels;

    % Etichette archi: costo (e flusso se in T)
    e_labels = cell(1, size(G, 1));
    for k = 1:size(G, 1)
        if in_T(k)
            e_labels{k} = sprintf('c=%s | x=%s', formatNum(c(k)), formatNum(x_tot(k)));
        else
            e_labels{k} = sprintf('c=%s', formatNum(c(k)));
        end
    end
    p.EdgeLabel = e_labels;

    % Evidenzia archi di T in rosso e radice in verde
    if any(in_T)
        T_sub = G(in_T, :);
        highlight(p, T_sub(:, 1), T_sub(:, 2), 'EdgeColor', [0.85 0.15 0.15], 'LineWidth', 2.6);
    end
    highlight(p, start, 'NodeColor', [0.1 0.65 0.25], 'MarkerSize', 11);
    title(sprintf('Albero cammini minimi T (rosso) da radice %d — v* flusso = %s', ...
        start, formatNum(c' * x_tot)));
end

function s = formatPath(p)
    parts = cell(1, length(p));
    for i = 1:length(p)
        parts{i} = sprintf('%d', p(i));
    end
    s = strjoin(parts, ' -> ');
end

function s = formatNumList(v)
    v = v(:)';
    parts = cell(1, length(v));
    for i = 1:length(v)
        parts{i} = formatNum(v(i));
    end
    s = strjoin(parts, ', ');
end

function s = formatListArchi(A)
    if isempty(A)
        s = '∅';
        return;
    end
    parts = cell(1, size(A, 1));
    for i = 1:size(A, 1)
        parts{i} = sprintf('(%d,%d)', A(i, 1), A(i, 2));
    end
    s = strjoin(parts, ', ');
end

function s = formatSetArchi(A)
    if isempty(A)
        s = '∅';
        return;
    end
    s = ['{', formatListArchi(A), '}'];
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
