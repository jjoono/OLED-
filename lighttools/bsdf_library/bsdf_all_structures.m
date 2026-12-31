%% bsdf_all_structures.m
% 구조 목록(structures.csv)에 있는 구조의 BSDF 를 LightTools 로 차례로 계산한다.
%
% [전제] LightTools 에 해당 그룹의 모델(.lts)이 열려 있어야 한다 (README_ko.md 의 "모델 준비" 참고).
%   GROUP = 'hex'    : 육각 배치 모델 (hexagonal_half_sphere_MLA_BSDF 계열), 9개
%   GROUP = 'random' : 사각 배치 모델 (wavysurface_1 계열, 간격 1.2 x 2.07846, 광원 1.2 x 2.07846), 17개
%   GROUP = 'wavy'   : 사각 배치 모델 (wavysurface_1 계열, 요소 하나, 광원 1.2 x 1.2), 5개
%   GROUP = 'zones'  : 영역이 여러 개인 목록 배치 모델. 요소 파일, Scale, StretchZ 를 건드리지 않는다
%   GROUP = 'list'   : 목록 배치 모델. 구조마다 lts\bsdf_<이름>.1.lts 를 직접 열고 ONLY 로 그 구조 하나만 돌린다
% 그룹 안에서 이 스크립트가 바꾸는 것은 요소 파일, Scale, StretchZ, 굴절률, 입사각뿐이다.
% 배치 간격, 영역 크기, 광원 크기는 모델에서 미리 맞춰 둔다.
%
% [사용한 호출] hexagonal_half_sphere_MLA_BSDF.m 과 objFcn_supercell.m 에서 이미 쓰던 것만 썼다.
%   AIM_SPHERE Upper_Angle/Lower_Angle, '\V3D BeginAllSimulations', receiver[1].mesh[1] CellFlux_UI,
%   TEXTURE_PARAMETER Scale/StretchZ, LIBRARY_ELEMENT_UNIT_CELL Filename, CONSTANT_INDEX Index.
%
% [결과] OUT_DIR\<name>.mat : BSDF(180x90, 열 = 입사각, 열 합 1), BT(90x90), BR(90x90), 검산값
%        OUT_DIR\<name>.csv : BSDF 180x90 (wavysurfaceBSDF.xlsx 와 같은 배열)
%        OUT_DIR\summary_<GROUP>.csv
%   행 1-90  : 투과, 공기 쪽 극각 0.5 ... 89.5 도
%   행 91-180: 반사, 수광기 극각 90.5 ... 179.5 도 (BR 은 이것을 뒤집어 기판 쪽 극각 0.5 ... 89.5 도로 둔 것)

clear; clc;

%% ===== 설정 =====
GROUP   = 'hex';                                   % 'hex' | 'random' | 'wavy'
LIB_DIR = 'C:\Users\jhkim\Desktop\bsdf_library\';  % structures.csv 가 있는 폴더
ENT_DIR = [LIB_DIR 'ent\'];                        % .ent 파일 폴더 (wavy_P7_slope1.1.ent 도 여기에 둔다)
OUT_DIR = [LIB_DIR 'result\'];
N_SUB   = 1.51;                                    % 기판(=구조) 굴절률. [] 이면 모델 값을 그대로 둔다
RAYS    = [];                                      % 입사각당 광선 수. [] 이면 모델 값을 그대로 둔다 (최종 계산은 5e6)
ONLY    = {};                                      % 예: {'hemi_total','free_total'}. 비우면 그룹 전체
SKIP_ELEMENT = false;                              % true: 요소 파일을 바꾸지 않는다 (요소를 화면에서 직접 불러와 저장해 둔 모델용)
TOL_SET = 1e-9;

if ~exist(OUT_DIR, 'dir'), mkdir(OUT_DIR); end

%% ===== 구조 목록 =====
T = readtable([LIB_DIR 'structures.csv'], 'Delimiter', ',', 'TextType', 'string', 'VariableNamingRule', 'preserve');
T = T(T.group == string(GROUP), :);
if ~isempty(ONLY), T = T(ismember(T.name, string(ONLY)), :); end
if isempty(T), error('그룹 %s 에 해당하는 구조가 없습니다.', GROUP); end
fprintf('그룹 %s: %d개 구조\n', GROUP, height(T));

%% ===== LightTools 연결 =====
lt   = actxserver('LightTools.ltapi');
ltml = actxserver('ltcom64.LTAPI2');
ltml.LTSetOption(lt, 'ShowFileDialogBox', 0);

% 굴절률
if ~isempty(N_SUB)
    List = ltml.LTDbList(lt, 'lens_manager[1]', 'CONSTANT_INDEX');
    Key  = ltml.LTListAtPos(lt, List, 1);
    ltml.LTDbSet(lt, Key, 'Index', N_SUB);
    nRead = ltml.LTDbGet(lt, Key, 'Index');
    if ~isfinite(nRead) || abs(nRead - N_SUB) > TOL_SET
        error('굴절률 설정 실패 (읽은 값 %g). CONSTANT_INDEX 목록의 첫 항목이 기판 재질인지 확인할 것.', nRead);
    end
    fprintf('굴절률 %.4f\n', nRead);
end

% 광선 수
if ~isempty(RAYS)
    try
        List = ltml.LTDbList(lt, 'lens_manager[1]', 'SIMULATIONS');
        Key  = ltml.LTListAtPos(lt, List, 1);
        ltml.LTDbSet(lt, Key, 'MaxProgress', RAYS);
        fprintf('광선 수 %g (읽은 값 %g)\n', RAYS, ltml.LTDbGet(lt, Key, 'MaxProgress'));
    catch ME
        warning('광선 수 설정 실패: %s\n모델에서 직접 설정한 뒤 RAYS = [] 로 두고 다시 실행할 것.', ME.message);
    end
end

%% ===== 계산 =====
th = (0.5:1:89.5);                                  % 입사각 구간의 중심 [도]
g  = cosd(th) .* sind(th);  g = g / sum(g);         % 균일 휘도 가중
S  = table('Size', [0 8], 'VariableTypes', {'string','double','double','double','double','double','double','string'}, ...
           'VariableNames', {'name','p','p_mix','limit_1_n2','BT_0p5','BT_80p5','balance_residual','flag'});

for k = 1:height(T)
    name    = char(T.name(k));
    outMat  = [OUT_DIR name '.mat'];
    partMat = [OUT_DIR name '_partial.mat'];
    if exist(outMat, 'file')
        fprintf('[%d/%d] %s : 결과가 이미 있어 건너뜀\n', k, height(T), name);
        R = load(outMat);  S = [S; R.row];  %#ok<AGROW>
        continue;
    end
    fprintf('[%d/%d] %s\n', k, height(T), name);

    % --- 요소 파일 ---
    %   그룹 'zones' 의 모델은 영역마다 요소가 다르고 모두 .lts 안에 들어 있으므로 요소 파일을 바꾸지 않는다.
    if ~strcmp(GROUP, 'zones') && ~SKIP_ELEMENT
        entPath = [ENT_DIR char(T.ent_file(k))];
        if ~exist(entPath, 'file'), error('요소 파일이 없습니다: %s', entPath); end
        List = ltml.LTDbList(lt, 'LENS_MANAGER[1]', 'LIBRARY_ELEMENT_UNIT_CELL');
        Key  = ltml.LTListAtPos(lt, List, 1);
        ltml.LTDbSet(lt, Key, 'Filename', ['"' entPath '"']);
    end

    % --- Scale, StretchZ (설정 후 되읽어 확인) ---
    %   그룹 'list' 의 모델은 렌즈별 Scale / StretchZ 가 .lts 안에 목록으로 들어 있다. 여기서 상수 값을 넣으면
    %   그 목록을 덮어쓸 수 있으므로 건드리지 않는다.
    if ~any(strcmp(GROUP, {'list', 'zones'}))
        List = ltml.LTDbList(lt, 'TEXTURE_ZONE_EXTENT[1]', 'TEXTURE_PARAMETER');
        Key  = ltml.LTListByName(lt, List, 'Scale');
        ltml.LTDbSet(lt, Key, 'Value', T.Scale(k));
        vS = ltml.LTDbGet(lt, Key, 'Value');
        List = ltml.LTDbList(lt, 'TEXTURE_ZONE_EXTENT[1]', 'TEXTURE_PARAMETER');
        Key  = ltml.LTListByName(lt, List, 'StretchZ');
        ltml.LTDbSet(lt, Key, 'Value', T.StretchZ(k));
        vZ = ltml.LTDbGet(lt, Key, 'Value');
        if ~isfinite(vS) || ~isfinite(vZ) || abs(vS - T.Scale(k)) > TOL_SET || abs(vZ - T.StretchZ(k)) > TOL_SET
            error('Scale/StretchZ 설정 실패 (읽은 값 %g, %g / 목표 %g, %g)', vS, vZ, T.Scale(k), T.StretchZ(k));
        end
    end

    % --- 입사각 루프 (중간 저장분이 있으면 이어서) ---
    BSDF = zeros(180, 90);  i0 = 1;
    if exist(partMat, 'file')
        P = load(partMat);  BSDF = P.BSDF;  i0 = P.iDone + 1;
        fprintf('   중간 저장분에서 이어서: 입사각 %d번부터\n', i0);
    end
    tStart = tic;
    for i = i0:90
        List = ltml.LTDbList(lt, 'LENS_MANAGER[1]', 'AIM_SPHERE');
        Key  = ltml.LTListAtPos(lt, List, 1);
        ltml.LTDbSet(lt, Key, 'Upper_Angle', i - 1);
        ltml.LTDbSet(lt, Key, 'Lower_Angle', i);

        ltml.LTBegin(lt);
        ltml.LTCmd(lt, '\V3D BeginAllSimulations');
        ltml.LTEnd(lt);

        col = zeros(180, 1);
        for j = 1:180
            col(j) = ltml.LTDbGet(lt, 'receiver[1].mesh[1]', 'CellFlux_UI', 1, 1, j);
        end
        tot = sum(col);
        if ~isfinite(tot) || tot <= 0
            error('입사각 %d번에서 수광기 값이 0 또는 NaN 입니다. 요소가 제대로 불러와졌는지 3D 화면에서 확인할 것.', i);
        end
        BSDF(:, i) = col / tot;

        if mod(i, 10) == 0 || i == 90
            iDone = i;  save(partMat, 'BSDF', 'iDone');
            fprintf('   %2d/90  투과 %.3f  (%.0f s)\n', i, sum(BSDF(1:90, i)), toc(tStart));
        end
    end

    % --- 정리와 검산 ---
    BT = BSDF(1:90, :);                 % BT(j, i): 입사각 i -> 공기 쪽 각도 j
    BR = flipud(BSDF(91:180, :));       % BR(r, i): 입사각 i -> 기판 쪽 각도 r
    bT = sum(BT, 1);
    p    = sum(g .* bT);
    pmix = p - sum(g .* (bT - p).^2) / (1 - p);
    Fb   = BR .* g;                     % 상세 균형: g_i BR(r,i) = g_r BR(i,r)
    bal  = sum(abs(Fb - Fb.'), 'all') / sum(Fb, 'all');
    nUse = N_SUB;  if isempty(nUse), nUse = NaN; end
    lim  = 1 / nUse^2;
    flag = "";
    if p > lim + 0.003, flag = "p > 1/n^2 : 옆면 누설 등 모델 점검 필요"; end
    row = table(string(name), p, pmix, lim, bT(1), bT(81), bal, flag, ...
                'VariableNames', {'name','p','p_mix','limit_1_n2','BT_0p5','BT_80p5','balance_residual','flag'});
    info = T(k, :);  nSub = N_SUB;  rays = RAYS;  %#ok<NASGU>
    save(outMat, 'BSDF', 'BT', 'BR', 'th', 'p', 'pmix', 'bal', 'row', 'info', 'nSub', 'rays');
    writematrix(BSDF, [OUT_DIR name '.csv']);
    if exist(partMat, 'file'), delete(partMat); end
    S = [S; row];  %#ok<AGROW>
    writetable(S, [OUT_DIR 'summary_' GROUP '.csv']);
    fprintf('   p = %.4f (한계 %.4f), p_mix = %.4f, 상세 균형 잔차 %.3f  %s\n', p, lim, pmix, bal, flag);
end

writetable(S, [OUT_DIR 'summary_' GROUP '.csv']);
disp(S);
fprintf('끝. 결과 폴더: %s\n', OUT_DIR);
