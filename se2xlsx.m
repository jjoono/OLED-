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
%   파일에 없는(전부 NaN/0 인) 항목은 에러 없이 건너뛰고 Info 시트에 기록한다.
%   한 점당 필드 수가 8 이 아닌 파일은 Field1..n 시트로 그대로 내보낸다.
%
%   파일 형식: 전체가 4바이트 키 3E 4B 34 4E 의 반복 XOR 로 난독화된
%   빅엔디언 바이너리.  XOR 해제 후
%     uint16 0, uint16 L, char[L]        헤더 문자열
%     int32 x4                           장비 타입, 1, 파장 수, 각도 수
%     single[nWvl]                       파장 (Angstrom)
%     single[nAng]                       입사각 (deg)
%     single[nf][nWvl][nAng]             보통 nf = 8: Psi, sigPsi, Delta, sigDelta,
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

    if nw < 1 || na < 1 || p + 4 * (nw + na) - 1 > numel(b)
        error('파일이 잘렸거나 손상됨 (파장/각도 정보를 읽을 수 없음)');
    end

    % 축
    S.wl  = be(b, p, nw, 'single') / 10;  p = p + 4 * nw;      % nm
    S.ang = be(b, p, na, 'single');       p = p + 4 * na;      % deg

    % 측정값: 한 점당 nf 개의 single.  지금까지 본 파일은 모두 nf = 8 이지만
    % 고정값으로 가정하지 않고, 꼬리(부가 정보)가 정확히 맞아떨어지는 nf 를 찾는다.
    np_ = nw * na;
    nf = 0;  X = emptyExtra();
    for k = [8, 1:7, 9:16]
        q = p + 4 * k * np_;
        [ok, Xk] = readTrailer(b, q);
        if ok, nf = k;  X = Xk;  break; end
    end
    if nf == 0
        % 꼬리를 해석하지 못함: 남은 길이로 들어갈 수 있는 최대 필드 수를 사용
        nf = min(8, floor((numel(b) - p + 1) / (4 * np_)));
        if nf < 1, error('측정 데이터가 없음 (파일이 잘렸거나 다른 형식)'); end
        warning('se2xlsx:trailer', '%s: 부가 정보 구조를 알 수 없어 필드 %d 개로 읽음', file, nf);
    end
    S.nf = nf;
    S.D  = reshape(be(b, p, nf * np_, 'single'), nf, nw, na);   % [nf x nw x na]
    S.extraName = X.name;  S.extraFmt = X.fmt;  S.extraVal = X.val;
end

function X = emptyExtra()
    X.name = {};  X.fmt = {};  X.val = [];
end

function [ok, X] = readTrailer(b, q)
% q 위치에서 부가 정보 블록이 파일 끝까지 정확히 해석되는지 검사
    ok = false;  X = emptyExtra();  nb = numel(b);
    if q + 3 > nb, return; end
    n = be(b, q, 1, 'int32');  q = q + 4;
    if n < 0 || n > 64, return; end
    for j = 1:n
        for part = 1:2
            if q + 1 > nb, return; end
            l = be(b, q, 1, 'uint16');  q = q + 2;
            if l < 1 || l > 64 || q + l - 1 > nb, return; end
            t = b(q:q+l-1);
            if any(t < 32 | t > 126), return; end        % 이름은 인쇄 가능한 ASCII
            if part == 1
                X.name{j} = char(t);  q = q + l + 4;
            else
                X.fmt{j}  = char(t);  q = q + l;
            end
        end
    end
    rest = nb - q + 1;                                   % 값 블록 + 끝 몇 바이트
    if rest < 8 * n + 4 || rest > 8 * n + 16, return; end
    for j = 1:n
        X.val(j) = be(b, q + 8 * j, 1, 'single');
    end
    ok = true;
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
    lab = @(pre) arrayfun(@(a) sprintf('%s (%.2f°)', pre, a), S.ang(:).', ...
                          'UniformOutput', false);
    nw = numel(wl);  na = numel(S.ang);
    fld = @(j) reshape(S.D(j, :, :), nw, na);
    % 값이 하나라도 들어 있는 필드만 "있는 데이터"로 취급 (전부 NaN/0 이면 없는 것)
    has = @(j) j <= S.nf && any(isfinite(S.D(j, :)) & S.D(j, :) ~= 0);

    written = {};  skipped = {};
    sheets = {};                                  % {이름, 열 제목, 행렬}

    if S.nf == 8
        % 필드 순서: Psi, sigPsi, Delta, sigDelta, Intensity, 1, %Depol, 1
        if has(1), sheets(end+1, :) = {'Psi', lab('Psi'), fld(1)}; else, skipped{end+1} = 'Psi'; end
        if has(3)
            delta = fld(3);                       % CompleteEASE 표시처럼 -90 ~ 270
            delta(delta > 270) = delta(delta > 270) - 360;
            sheets(end+1, :) = {'Delta', lab('Delta'), delta};
        else
            skipped{end+1} = 'Delta';
        end
        if has(1) && has(3)                       % Rho, NCS 는 Psi/Delta 에서 계산
            psiR = fld(1) * pi / 180;  delR = fld(3) * pi / 180;
            rho = tan(psiR) .* exp(1i * delR);
            sheets(end+1, :) = {'Rho', [lab('Re(rho)'), lab('Im(rho)')], [real(rho), imag(rho)]};
            sheets(end+1, :) = {'NCS', [lab('N'), lab('C'), lab('S')], ...
                [cos(2*psiR), sin(2*psiR).*cos(delR), sin(2*psiR).*sin(delR)]};
        else
            skipped = [skipped, {'Rho', 'NCS'}];
        end
        if has(5), sheets(end+1, :) = {'Intensity', lab('Intensity'), fld(5)}; else, skipped{end+1} = 'Intensity'; end
        if has(7), sheets(end+1, :) = {'Depolarization', lab('% Depolarization'), fld(7)}; else, skipped{end+1} = 'Depolarization'; end
        if has(2) || has(4)
            sheets(end+1, :) = {'Sigma', [lab('sigma Psi'), lab('sigma Delta')], [fld(2), fld(4)]};
        else
            skipped{end+1} = 'Sigma';
        end
    else
        % 알려진 8필드 구성이 아님: 의미를 추측하지 않고 있는 그대로 내보냄
        warning('se2xlsx:fields', '%s: 한 점당 필드가 %d 개 (보통 8 개). Field 시트로 그대로 저장함', out, S.nf);
        for j = 1:S.nf
            sheets(end+1, :) = {sprintf('Field%d', j), lab(sprintf('Field%d', j)), fld(j)}; %#ok<AGROW>
        end
    end

    % --- Info
    info = {'Header', S.header};
    kv = strtrim(strsplit(S.header, ','));
    for j = 1:numel(kv)
        t = strsplit(kv{j}, '=');
        if numel(t) >= 2
            info(end+1, :) = {strtrim(t{1}), strjoin(t(2:end), '=')}; %#ok<AGROW>
        end
    end
    info(end+1, :) = {'Number of wavelengths', nw};
    info(end+1, :) = {'Wavelength range (nm)', sprintf('%.2f - %.2f', wl(1), wl(end))};
    info(end+1, :) = {'Angles of incidence (deg)', strjoin(arrayfun(@(a) sprintf('%.2f', a), ...
                      S.ang(:).', 'UniformOutput', false), ', ')};
    info(end+1, :) = {'Fields per point', S.nf};
    info(end+1, :) = {'Sheets written', strjoin(sheets(:, 1).', ', ')};
    if ~isempty(skipped)
        info(end+1, :) = {'Not in file (skipped)', strjoin(skipped, ', ')};
    end
    for j = 1:numel(S.extraName)
        info(end+1, :) = {sprintf('%s [%s]', S.extraName{j}, S.extraFmt{j}), S.extraVal(j)}; %#ok<AGROW>
    end
    writecell(info, out, 'Sheet', 'Info');

    for i = 1:size(sheets, 1)
        writecell([{'Wavelength (nm)'}, sheets{i, 2}; num2cell([wl, sheets{i, 3}])], ...
                  out, 'Sheet', sheets{i, 1});
    end
    if ~isempty(skipped)
        fprintf('   파일에 없어 건너뜀: %s\n', strjoin(skipped, ', '));
    end
end
