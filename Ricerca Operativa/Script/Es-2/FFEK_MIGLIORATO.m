function [res] = FFEK_MIGLIORATO(u, G, s, t, n, x0)
    % Algoritmo di Ford-Fulkerson / Edmonds-Karp (FFEK) per Flusso Massimo e Taglio Minimo.
    %
    % Uso:
    %   res = FFEK_MIGLIORATO(u, G, s, t)          % default: n = max(G(:)), x0 = 0
    %   res = FFEK_MIGLIORATO(u, G, s, t, n)
    %   res = FFEK_MIGLIORATO(u, G, s, t, n, x0)   % parte da un flusso iniziale ammissibile x0
    %
    % Parametri:
    %   u  : vettore colonna delle capacità [u_ij] OPPURE matrice a 2 colonne [c_ij, u_ij]
    %        (se passi [costo, capacità], usa automaticamente la 2ª colonna!).
    %   G  : matrice m x 2 degli archi originali [partenza, arrivo] (SENZA arco fittizio (t,s)).
    %   s  : nodo sorgente (es. 1).
    %   t  : nodo pozzo (es. 6).
    %   n  : (opzionale, default max(G(:))) numero totale di nodi.
    %   x0 : (opzionale, default zeros) flusso iniziale ammissibile sugli archi di G.

    if nargin < 4
        error('Servono almeno 4 argomenti: (u, G, s, t).');
    end
    if nargin < 5 || isempty(n)
        n = max([G(:); s; t]);
    end
    if nargin < 6
        x0 = [];
    end

    G = double(G);
    u_in = double(u);
    s = double(s);
    t = double(t);
    n = double(n);
    tol = 1e-9;

    if isempty(G) || size(G, 2) ~= 2
        error('G deve essere una matrice non vuota a 2 colonne [partenza, arrivo].');
    end
    if size(u_in, 1) ~= size(G, 1)
        error('u e G devono avere lo stesso numero di righe.');
    end
    if size(u_in, 2) == 2
        fprintf('Nota: u ha 2 colonne [costo, capacità] -> uso la 2ª colonna (capacità).\n');
        u_vec = u_in(:, 2);
    elseif size(u_in, 2) == 1
        u_vec = u_in(:);
    else
        error('u deve avere 1 colonna [capacità] oppure 2 colonne [costo, capacità].');
    end

    if s < 1 || s > n || t < 1 || t > n || s == t || s ~= round(s) || t ~= round(t)
        error('Sorgente s e pozzo t devono essere interi distinti tra 1 e %d.', n);
    end
    if any(G(:) < 1) || any(G(:) > n) || any(G(:) ~= round(G(:)))
        error('Gli indici dei nodi in G devono essere interi tra 1 e %d.', n);
    end
    if any(u_vec < -tol)
        error('Le capacità devono essere non negative.');
    end

    m = size(G, 1);
    if isempty(x0)
        x_in = zeros(m, 1);
    else
        x_in = double(x0(:));
        if length(x_in) == m + 1
            x_in = x_in(1:m); % ignora eventuale componente fittizia x_(t,s) in coda
        elseif length(x_in) ~= m
            error('x0 deve avere lunghezza %d (numero di archi di G).', m);
        end
    end

    % Ordinamento lessicografico degli archi originali
    [G, idx_ord] = sortrows(G, [1, 2]);
    u_vec = u_vec(idx_ord);
    x = x_in(idx_ord);

    if size(unique(G, 'rows'), 1) ~= m
        error('Trovati archi paralleli duplicati (i, j) in G.');
    end

    % Controllo ammissibilità di x0 (se fornito)
    if any(x < -tol) || any(x > u_vec + tol)
        error('Il flusso iniziale x0 viola i limiti di capacità 0 <= x <= u.');
    end
    v = sum(x(G(:, 1) == s)) - sum(x(G(:, 2) == s));
    for i = 1:n
        if i == s || i == t, continue; end
        bil_i = sum(x(G(:, 2) == i)) - sum(x(G(:, 1) == i));
        if abs(bil_i) > 1e-7
            error('Il flusso iniziale x0 non rispetta la conservazione al nodo %d (bilancio = %s).', ...
                i, formatNum(bil_i));
        end
    end

    fprintf('=========================================================================\n');
    fprintf(' ALGORITMO FORD-FULKERSON / EDMONDS-KARP (FFEK): s = %d -> t = %d\n', s, t);
    fprintf('=========================================================================\n');
    fprintf('Nodi: %d | Archi: %d\n', n, m);
    fprintf('Ordine archi in x: %s\n', formatListArchi(G));
    fprintf('Capacità u = (%s)\n', formatNumList(u_vec));
    fprintf('Flusso iniziale x0 = (%s)   |   v_0 = %s\n', formatNumList(x), formatNum(v));

    righe_tb = table();
    storia = [];
    iter = 0;
    max_guard = 500;

    while true
        % =================================================================
        % BFS SULLA RETE RESIDUA (Edmonds-Karp: cammino minimo in numero di archi)
        % =================================================================
        visited = false(n, 1);
        visited(s) = true;
        parent_node = zeros(n, 1);
        parent_edge = zeros(n, 1);
        parent_dir  = zeros(n, 1);  % +1 arco diretto (u-x), -1 arco inverso (x)
        parent_cap  = zeros(n, 1);

        coda = s;
        idx_coda = 1;
        trovato_t = false;
        bfs_log = {};

        while idx_coda <= length(coda) && ~trovato_t
            curr = coda(idx_coda);
            idx_coda = idx_coda + 1;

            % Raccoglie tutti gli archi residui uscenti da curr in ordine crescente di nodo arrivo
            vicini = zeros(0, 4); % [nodo_dest, cap_residua, idx_arco_G, dir(+1/-1)]
            for e = 1:m
                if G(e, 1) == curr
                    res_fwd = u_vec(e) - x(e);
                    if res_fwd > tol
                        vicini = [vicini; G(e, 2), res_fwd, e, +1]; %#ok<AGROW>
                    end
                end
                if G(e, 2) == curr
                    res_bwd = x(e);
                    if res_bwd > tol
                        vicini = [vicini; G(e, 1), res_bwd, e, -1]; %#ok<AGROW>
                    end
                end
            end
            if ~isempty(vicini)
                vicini = sortrows(vicini, [1, -4]); % ordine lessicografico nodo arrivo (diretto prima di inverso)
            end

            scoperti = {};
            for r = 1:size(vicini, 1)
                nxt = vicini(r, 1);
                if ~visited(nxt)
                    visited(nxt) = true;
                    parent_node(nxt) = curr;
                    parent_edge(nxt) = vicini(r, 3);
                    parent_dir(nxt)  = vicini(r, 4);
                    parent_cap(nxt)  = vicini(r, 2);
                    coda(end+1) = nxt; %#ok<AGROW>

                    tag_dir = ternaryStr(vicini(r, 4) == 1, '', ' [inv]');
                    scoperti{end+1} = sprintf('%d (r=%s%s)', nxt, formatNum(vicini(r, 2)), tag_dir); %#ok<AGROW>

                    if nxt == t
                        trovato_t = true;
                        break;
                    end
                end
            end

            if isempty(scoperti)
                bfs_log{end+1} = sprintf('   Nodo %d  |  nessun nuovo nodo raggiungibile', curr); %#ok<AGROW>
            else
                bfs_log{end+1} = sprintf('   Nodo %d  |  scopre: %s', curr, strjoin(scoperti, ', ')); %#ok<AGROW>
            end
        end

        if ~trovato_t
            % =============================================================
            % TERMINAZIONE: NESSUN CAMMINO AUMENTANTE -> OTTIMO E TAGLIO MINIMO
            % =============================================================
            fprintf('\n---------------------- BFS FINALE (OTTIMALITÀ) ----------------------\n');
            for r = 1:length(bfs_log)
                fprintf('%s\n', bfs_log{r});
            end
            fprintf('   ==> Il pozzo t = %d NON è raggiungibile da s = %d nella rete residua!\n', t, s);
            break;
        end

        iter = iter + 1;
        if iter > max_guard
            warning('Raggiunto limite di sicurezza (%d iterazioni).', max_guard);
            break;
        end

        % Ricostruzione del cammino aumentante minimo
        path_nodes = t;
        path_edges = [];
        path_dirs  = [];
        path_caps  = [];
        curr = t;
        while curr ~= s
            path_edges = [parent_edge(curr), path_edges]; %#ok<AGROW>
            path_dirs  = [parent_dir(curr),  path_dirs];  %#ok<AGROW>
            path_caps  = [parent_cap(curr),  path_caps];  %#ok<AGROW>
            curr = parent_node(curr);
            path_nodes = [curr, path_nodes]; %#ok<AGROW>
        end

        delta = min(path_caps);
        if isinf(delta)
            error('Flusso massimo illimitato (cammino aumentante con capacità Inf).');
        end

        fprintf('\n---------------------- ITERAZIONE %d ----------------------\n', iter);
        fprintf('Visita BFS sulla rete residua:\n');
        for r = 1:length(bfs_log)
            fprintf('%s\n', bfs_log{r});
        end

        cammino_str = formatAugmentingPath(path_nodes, path_dirs);
        fprintf('Cammino aumentante minimo:  P_%d = %s\n', iter, cammino_str);
        fprintf('Capacità residue sul cammino: [%s]  ==>  δ_%d = %s\n', ...
            formatNumList(path_caps), iter, formatNum(delta));

        % Aggiornamento flusso x e valore v
        for k = 1:length(path_edges)
            e = path_edges(k);
            x(e) = x(e) + path_dirs(k) * delta;
        end
        x(abs(x) < tol) = 0;
        v = v + delta;

        fprintf('Flusso aggiornato x^(%d) = (%s)   |   v = %s\n', iter, formatNumList(x), formatNum(v));

        % Riga tabella riassuntiva
        tb = table();
        tb.('Iter') = iter;
        tb.('Cammino_Aumentante') = categorical(string(cammino_str));
        tb.('Delta') = categorical(string(formatNum(delta)));
        tb.('v_Aggiornato') = categorical(string(formatNum(v)));
        tb.('Flusso_x') = categorical(string(['(', formatNumList(x), ')']));
        righe_tb = [righe_tb; tb]; %#ok<AGROW>

        passo_s = struct('iter', iter, 'nodi', path_nodes, 'archi_idx', path_edges, ...
                         'direzioni', path_dirs, 'delta', delta, 'v', v, 'x', x);
        storia = [storia; passo_s]; %#ok<AGROW>
    end

    % =====================================================================
    % STAMPA SOLUZIONE OTTIMA E TAGLIO MINIMO (MAX-FLOW MIN-CUT)
    % =====================================================================
    Ns = find(visited)';
    Nt = find(~visited)';

    idx_cut_fwd = find(ismember(G(:, 1), Ns) & ismember(G(:, 2), Nt));
    idx_cut_bwd = find(ismember(G(:, 1), Nt) & ismember(G(:, 2), Ns));
    cap_taglio = sum(u_vec(idx_cut_fwd));

    fprintf('\n=========================================================================\n');
    fprintf(' SOLUZIONE OTTIMA FFEK E TAGLIO DI CAPACITÀ MINIMA (%d -> %d)\n', s, t);
    fprintf('=========================================================================\n');
    fprintf('Flusso massimo:   v* = %s\n', formatNum(v));
    fprintf('Ordine archi:     %s\n', formatListArchi(G));
    fprintf('Flusso ottimo x*: (%s)\n', formatNumList(x));
    fprintf('Flusso completo con arco fittizio (%d,%d): (%s, %s)\n', ...
        t, s, formatNumList(x), formatNum(v));

    fprintf('\nDettaglio archi e residui finali (u - x):\n');
    for e = 1:m
        tag_sat = ternaryStr(abs(u_vec(e) - x(e)) <= tol, ' [SATURO]', '');
        fprintf('   (%d, %d):  x = %-5s / u = %-5s  |  residuo = %-5s%s\n', ...
            G(e, 1), G(e, 2), formatNum(x(e)), formatNum(u_vec(e)), formatNum(u_vec(e) - x(e)), tag_sat);
    end

    fprintf('\n--- TAGLIO DI CAPACITÀ MINIMA (N_s, N_t) ---\n');
    fprintf('   N_s (nodi raggiungibili da %d nella rete residua) = {%s}\n', s, formatNumList(Ns));
    fprintf('   N_t (nodi restanti, contiene %d)                  = {%s}\n', t, formatNumList(Nt));
    fprintf('   Archi diretti del taglio (N_s, N_t) [tutti saturi, x = u]:\n');
    for k = idx_cut_fwd'
        fprintf('      (%d, %d):  u = %s,  x* = %s\n', ...
            G(k, 1), G(k, 2), formatNum(u_vec(k)), formatNum(x(k)));
    end
    if isempty(idx_cut_bwd)
        fprintf('   Archi inversi (N_t, N_s): nessuno (∅)\n');
    else
        fprintf('   Archi inversi (N_t, N_s) [tutti a flusso 0]: %s\n', formatSetArchi(G(idx_cut_bwd, :)));
    end
    fprintf('   Capacità del taglio u(N_s, N_t) = %s   (verifica Max-Flow Min-Cut: u = v* = %s)\n', ...
        formatNum(cap_taglio), formatNum(v));
    fprintf('=========================================================================\n');

    if ~isempty(righe_tb)
        fprintf('\n====================== TABELLA ITERAZIONI FFEK ======================\n');
        disp(righe_tb);
    end

    % Struct di ritorno
    res = struct();
    res.v = v;
    res.x = x;
    res.x_con_fittizio = [x; v];
    res.archi_ordinati = G;
    res.u = u_vec;
    res.residui = u_vec - x;
    res.Ns = Ns;
    res.Nt = Nt;
    res.archi_taglio = G(idx_cut_fwd, :);
    res.archi_taglio_inversi = G(idx_cut_bwd, :);
    res.capacita_taglio = cap_taglio;
    res.tabella = righe_tb;
    res.storia = storia;
end

% =========================================================================
% FUNZIONI DI SUPPORTO
% =========================================================================

function s = formatAugmentingPath(nodes, dirs)
    s = sprintf('%d', nodes(1));
    for k = 1:length(dirs)
        if dirs(k) == +1
            s = [s, sprintf(' -> %d', nodes(k+1))]; %#ok<AGROW>
        else
            s = [s, sprintf(' -(inv)-> %d', nodes(k+1))]; %#ok<AGROW>
        end
    end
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
    if isempty(A), s = '∅'; return; end
    parts = cell(1, size(A, 1));
    for i = 1:size(A, 1)
        parts{i} = sprintf('(%d,%d)', A(i, 1), A(i, 2));
    end
    s = strjoin(parts, ', ');
end

function s = formatSetArchi(A)
    if isempty(A), s = '∅'; return; end
    s = ['{', formatListArchi(A), '}'];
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
