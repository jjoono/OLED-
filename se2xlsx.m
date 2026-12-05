function se2xlsx(target)
%SE2XLSX  J.A. Woollam CompleteEASE .SE 파일을 해독해 같은 이름의 엑셀 파일로 저장.
%
%   se2xlsx                 파일 선택 창이 열림 (여러 개 선택 가능)
%   se2xlsx('TAPC.SE')      파일 하나  ->  TAPC.xlsx
%   se2xlsx('C:\data\run1') 폴더 안의 모든 .SE 파일
%   se2xlsx({'a.SE','b.SE'}) 여러 파일
%
%   엑셀 파일은 .SE 파일과 같은 폴더에 같은 이름(.xlsx)으로 만들어진다.
%   시트: Info, Psi, Delta, Rho, NCS, Intensity, Depolarization, Sigma
%
%   파일 형식: 전체가 4바이트 키 3E 4B 34 4E 의 반복 XOR 로 난독화된
%   빅엔디언 바이너리.  XOR 해제 후
%     uint16 0, uint16 L, char[L]        헤더 문자열
%     int32 x4                           장비 타입, 1, 파장 수, 각도 수
%     single[nWvl]                       파장 (Angstrom)
%     single[nAng]                       입사각 (deg)
%     single[8][nWvl][nAng]              Psi, sigPsi, Delta, sigDelta,
%                                        Intensity, 1, %Depol, 1
%     int32 n, n x (이름, int32, 형식)   부가 정보(정렬/자동 피팅 값) 이름
%     n x single                         부가 정보 값
%   MATLAB R2019a 이상 필요 (writecell).

    if nargin < 1 || isempty(target)
        [f, p] = uigetfile({'*.SE;*.se', 'CompleteEASE data (*.SE)'}, ...
                           'SE 파일 선택', 'MultiSelect', 'on');
        if isequal(f, 0), return; end
        files = fullfile(p, cellstr(f));
    elseif iscell(target)
        files = target;
    elseif isfolder(target)
        d = dir(fullfile(target, '*.*'));
        d = d(~[d.isdir]);
        [~, ~, ext] = cellfun(@fileparts, {d.name}, 'UniformOutput', false);
        d = d(strcmpi(ext, '.se'));
        files = fullfile(target, {d.name});
    else
        files = {char(target)};
    end

    for i = 1:numel(files)
        try
            S = readSE(files{i});
            [p, name] = fileparts(files{i});
            out = fullfile(p, [name '.xlsx']);
            writeXlsx(S, out);
            fprintf('%s  ->  %s  (%d 파장, 입사각 %s)\n', files{i}, out, ...
                    numel(S.wl), mat2str(S.ang(:).'));
        catch err
            warning('se2xlsx:failed', '%s 처리 실패: %s', files{i}, err.message);
        end
    end
end

% -------------------------------------------------------------------------
function S = readSE(file)
    fid = fopen(file, 'r');
    if fid < 0, error('파일을 열 수 없음: %s', file); end
    raw = fread(fid, inf, 'uint8=>uint8').';
    fclose(fid);

    % XOR 해제
    key = uint8([62 75 52 78]);                       % 3E 4B 34 4E
    k   = repmat(key, 1, ceil(numel(raw) / 4));
    b   = bitxor(raw, k(1:numel(raw)));

    % 헤더
    L = be(b, 1, 1, 'int32');
    if L <= 0 || L > 5000 || ~strncmp(char(b(5:9)), 'Ellip', 5)
        error('CompleteEASE .SE 형식이 아님');
    end
    S.header = deblank(char(b(5:4+L)));
    p = 5 + L;
    h = be(b, p, 4, 'int32');  p = p + 16;
    S.etype = h(1);  nw = h(3);  na = h(4);

    % 축
    S.wl  = be(b, p, nw, 'single') / 10;  p = p + 4 * nw;      % nm
    S.ang = be(b, p, na, 'single');       p = p + 4 * na;      % deg

    % 측정값: [8 x nw x na]
    D = reshape(be(b, p, 8 * nw * na, 'single'), 8, nw, na);
    p = p + 32 * nw * na;
    g = @(j) reshape(D(j, :, :), nw, na);
    S.psi = g(1);  S.sigPsi = g(2);  S.delta = g(3);  S.sigDelta = g(4);
    S.int = g(5);  S.depol  = g(7);

    % 부가 정보 (정렬 값, 자동 피팅 결과 등)
    S.extraName = {};  S.extraFmt = {};  S.extraVal = [];
    try
        n = be(b, p, 1, 'int32');  q = p + 4;
        for j = 1:n
            l = be(b, q, 1, 'uint16');  q = q + 2;
            S.extraName{j} = char(b(q:q+l-1));  q = q + l + 4;
            l = be(b, q, 1, 'uint16');  q = q + 2;
            S.extraFmt{j}  = char(b(q:q+l-1));  q = q + l;
        end
        for j = 1:n
            S.extraVal(j) = be(b, q + 8 * j, 1, 'single');
        end
    catch
        % 꼬리 부분 구조가 다르면 부가 정보만 건너뜀
        S.extraName = {};  S.extraFmt = {};  S.extraVal = [];
    end
end

% -------------------------------------------------------------------------
function v = be(b, pos, n, type)
% b(pos) 부터 빅엔디언 값 n 개를 읽어 double 로 반환 (pos 는 1 부터)
    switch type
        case 'uint16', w = 2;
        otherwise,     w = 4;
    end
    x = flipud(reshape(b(pos:pos + w * n - 1), w, []));   % 바이트 순서 뒤집기
    v = double(typecast(x(:).', type));
end

% -------------------------------------------------------------------------
function writeXlsx(S, out)
    if exist(out, 'file'), delete(out); end
    wl = S.wl(:);
    na = numel(S.ang);
    lab = @(pre) arrayfun(@(a) sprintf('%s (%.2f°)', pre, a), S.ang(:).', ...
                          'UniformOutput', false);

    % CompleteEASE 표시와 같게 Delta 를 -90 ~ 270 범위로
    delta = S.delta;
    delta(delta > 270) = delta(delta > 270) - 360;

    psiR = S.psi * pi / 180;  delR = S.delta * pi / 180;
    N = cos(2 * psiR);
    C = sin(2 * psiR) .* cos(delR);
    Sx = sin(2 * psiR) .* sin(delR);
    rho = tan(psiR) .* exp(1i * delR);

    % --- Info
    info = {'Header', S.header};
    kv = strtrim(strsplit(S.header, ','));
    for j = 1:numel(kv)
        t = strsplit(kv{j}, '=');
        if numel(t) >= 2
            info(end+1, :) = {strtrim(t{1}), strjoin(t(2:end), '=')}; %#ok<AGROW>
        end
    end
    info(end+1, :) = {'Number of wavelengths', numel(wl)};
    info(end+1, :) = {'Wavelength range (nm)', sprintf('%.2f - %.2f', wl(1), wl(end))};
    info(end+1, :) = {'Angles of incidence (deg)', strjoin(arrayfun(@(a) sprintf('%.2f', a), ...
                      S.ang(:).', 'UniformOutput', false), ', ')};
    for j = 1:numel(S.extraName)
        info(end+1, :) = {sprintf('%s [%s]', S.extraName{j}, S.extraFmt{j}), S.extraVal(j)}; %#ok<AGROW>
    end
    writecell(info, out, 'Sheet', 'Info');

    % --- 데이터 시트
    sheet(out, 'Psi',            wl, lab('Psi'),              S.psi);
    sheet(out, 'Delta',          wl, lab('Delta'),            delta);
    sheet(out, 'Rho',            wl, [lab('Re(rho)'), lab('Im(rho)')], [real(rho), imag(rho)]);
    sheet(out, 'NCS',            wl, [lab('N'), lab('C'), lab('S')],   [N, C, Sx]);
    sheet(out, 'Intensity',      wl, lab('Intensity'),        S.int);
    sheet(out, 'Depolarization', wl, lab('% Depolarization'), S.depol);
    sheet(out, 'Sigma',          wl, [lab('sigma Psi'), lab('sigma Delta')], [S.sigPsi, S.sigDelta]);
    if size(S.psi, 2) ~= na, error('데이터 크기 불일치'); end
end

function sheet(out, name, wl, labels, M)
    writecell([{'Wavelength (nm)'}, labels; num2cell([wl, M])], out, 'Sheet', name);
end
