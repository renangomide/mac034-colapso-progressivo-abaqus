# -*- coding: utf-8 -*-
"""
MAC034 - Tema 03: Colapso progressivo em porticos
ETAPA 3 - OTIMIZAR

Reaproveita a automacao da Etapa 2 (etapa2_automacao.py): as funcoes de alterar a altura h das
secoes, calcular a massa e extrair resultados do .odb sao as mesmas.

Uso (na pasta do trabalho, a mesma da Etapa 2):
    abaqus cae noGUI=etapa3_otimizacao.py

Saidas:
    etapa3_historico.csv   - toda avaliacao (inicial, parametrico, otimizacao), 1 linha por cenario
    etapa3_cache.csv       - simulacoes ja feitas (se interromper, rode de novo: ele retoma)
    etapa3_log.txt         - acompanhamento da execucao
    modelo_otimizado.cae   - modelos INICIAL_* e OTIMO_* (com .odb em runs_etapa3/)
Depois rode:  python etapa3_graficos.py

=====================================================================================
3.1 FORMULACAO MATEMATICA
=====================================================================================
Variaveis de projeto  x = (h_v, h_p)
    h_v : altura da secao das vigas dos vaos danificados (BEAMS_DAMAGED_BAYS*)   [m]
    h_p : altura da secao dos pilares adjacentes (COLS_ADJACENT*)                [m]
    (bf, tf e tw continuam os do perfil W original; h e igual em todos os pavimentos do grupo)

Limites de projeto
    0,40 <= h_v <= 0,95        0,33 <= h_p <= 0,60

Cenarios de colapso  k = 1..4 :  C12, C11 (com NLGEOM) e C12_NC, C11_NC (sem NLGEOM)

Funcao objetivo (minimizar a massa estrutural, pior caso entre os cenarios)
    min  M(x) = max_k M_k(x) ,    M_k = soma( rho * A_perfil * L_barra )   [kg]

Restricoes (tensao normal maxima no nivel de carga de projeto lambda = 1,0)
    g_k(x) = sigma_max,k(x) / sigma_adm - 1  <=  0 ,    k = 1..4 ,   sigma_adm = fy = 288 MPa

Tratamento das restricoes: penalizacao exterior exata
    F(x) = M(x) / M0  +  RHO_PEN * soma_k max(0, g_k(x))        (M0 = massa do modelo inicial)
    simulacao que falha -> g_k = 1 (projeto muito penalizado)

Metodo: Nelder-Mead (sem derivadas) no espaco normalizado u in [0,1]^2, h = h_min + u (h_max - h_min),
arredondado a 1 mm. Partida: melhor projeto viavel do estudo parametrico.
A melhor solucao e o projeto VIAVEL de menor massa entre todos os avaliados.

=====================================================================================
3.2 PLANEJAMENTO PARAMETRICO
=====================================================================================
    h_v em HV_NIVEIS (4 niveis)  x  h_p em HP_NIVEIS (3 niveis) = 12 projetos
    12 projetos x 4 cenarios = 48 simulacoes (+ 4 do modelo inicial)
    (versao rapida, ~40 min; para estudo mais completo aumente HV_NIVEIS/HP_NIVEIS e MAX_AVAL_OTIM)
    Respostas: massa, sigma_max, lambda_light/moderate/severe, delta(lambda=1), PEEQ.
"""
from __future__ import print_function
from abaqus import *
from abaqusConstants import *
from odbAccess import openOdb
import csv, time, sys, os, glob

# o 'from abaqus import *' sobrescreve funcoes basicas (sum, max...): restaura as originais
try:
    import builtins as _b
except ImportError:
    import __builtin__ as _b
sum, max, min, abs, all, any, sorted, round = _b.sum, _b.max, _b.min, _b.abs, _b.all, _b.any, _b.sorted, _b.round

def abrir_csv(caminho, modo):
    if sys.version_info[0] < 3:
        return open(caminho, modo + 'b')
    return open(caminho, modo, newline='')

# ======================================================================================
# BLOCO 1 - DADOS DE ENTRADA FIXOS (iguais aos da Etapa 2)
# ======================================================================================
CAE_BASE   = 'modelo_base_v3.cae'
CAE_OTIMO  = 'modelo_otimizado.cae'
PASTA_RUNS = 'runs_etapa3'
ARQ_CACHE  = 'etapa3_cache.csv'
ARQ_HIST   = 'etapa3_historico.csv'
ARQ_LOG    = 'etapa3_log.txt'

POSICOES_COLAPSO = ['C12', 'C11', 'C12_NC', 'C11_NC']
CENARIOS = {
    'C12':    ('Portico_C12_WC', 'BEAMS_DAMAGED_BAYS',     'COLS_ADJACENT'), 'C11':    ('Portico_C11_WC', 'BEAMS_DAMAGED_BAYS_C11', 'COLS_ADJACENT_C11'),
    'C12_NC': ('Portico_C12_NC', 'BEAMS_DAMAGED_BAYS',     'COLS_ADJACENT'), 'C11_NC': ('Portico_C11_NC', 'BEAMS_DAMAGED_BAYS_C11', 'COLS_ADJACENT_C11'),
}
NO_6 = (0.0, 4.57)
NO_41 = (0.0, 30.19)

E_ACO, NU_ACO, RHO = 200.0e9, 0.30, 7850.0
FY = 288.0e6
SIGMA_ADM = FY
H_LIM = {'vigas': (0.40, 0.95), 'pilares': (0.33, 0.60)}
LAMBDA_PROJ = 1.0
VAO = 9.14
THETAS = (0.05, 0.12, 0.25)

# ======================================================================================
# BLOCO 2 - PARAMETROS DO ESTUDO PARAMETRICO E DA OTIMIZACAO
# ======================================================================================
OBJETIVO_MASSA = 'max'        # 'max' (pior cenario) ou 'media' entre os 4 cenarios
MARGEM_SIGMA   = 0.0          # folga exigida: sigma <= (1 - margem) * sigma_adm
RHO_PEN        = 2.0          # peso da penalizacao
HV_NIVEIS = [0.50, 0.60, 0.70, 0.85]
HP_NIVEIS = [0.33, 0.45, 0.60]
PASSO_INICIAL = 0.10          # lado do simplex inicial (espaco normalizado)
MAX_AVAL_OTIM = 30            # maximo de avaliacoes na otimizacao (cada uma = 4 simulacoes)
TOL_X = 0.01                  # tamanho do simplex para parar
TOL_F = 2.0e-4                # dispersao de F no simplex para parar
NUM_CPUS = 1
GERAR_ODB_FINAL = True        # re-roda inicial e otimo mantendo os .odb

# ======================================================================================
# BLOCO 3 - FUNCOES DA ETAPA 2 (reaproveitadas)
# ======================================================================================
def secao_com_altura(model, sec_original, h):
    nome = '%s_h%03d' % (sec_original, int(round(h * 1000)))
    if nome in model.sections:
        return nome
    pr = model.profiles[model.sections[sec_original].profile]
    model.IProfile(name='P' + nome, l=h / 2.0, h=h, b1=pr.b1, b2=pr.b2, t1=pr.t1, t2=pr.t2, t3=pr.t3)
    model.BeamSection(name=nome, integration=DURING_ANALYSIS, profile='P' + nome, material=model.sections[sec_original].material, poissonRatio=NU_ACO)
    return nome

def indices_do_set(p, nome):
    return set(e.index for e in p.sets[nome].edges)

def regiao_da_atribuicao(p, sa):
    nome = sa.region[0]
    st = p.sets[nome] if nome in p.sets else p.allInternalSets[nome]
    return set(e.index for e in st.edges)

def arestas(p, indices):
    indices = sorted(indices)
    seq = p.edges[indices[0]:indices[0] + 1]
    for i in indices[1:]:
        seq += p.edges[i:i + 1]
    return seq

def aplicar_altura(model, nome_set, h, tag):
    if h is None:
        return
    p = model.parts['Portico_8x4']
    alvo = indices_do_set(p, nome_set)
    antigas = [(regiao_da_atribuicao(p, sa), sa.sectionName) for sa in p.sectionAssignments]
    for i in range(len(p.sectionAssignments) - 1, -1, -1):
        del p.sectionAssignments[i]
    for k, (idx, sec) in enumerate(antigas):
        fora, dentro = idx - alvo, idx & alvo
        if fora:
            st = p.Set(name='SA_%s_%d_fora' % (tag, k), edges=arestas(p, fora))
            p.SectionAssignment(region=st, sectionName=sec)
        if dentro:
            st = p.Set(name='SA_%s_%d_h' % (tag, k), edges=arestas(p, dentro))
            p.SectionAssignment(region=st, sectionName=secao_com_altura(model, sec, h))

def massa_total(model):
    m = 0.0
    p = model.parts['Portico_8x4']
    for sa in p.sectionAssignments:
        pr = model.profiles[model.sections[sa.sectionName].profile]
        A = pr.b1 * pr.t1 + pr.b2 * pr.t2 + (pr.h - pr.t1 - pr.t2) * pr.t3
        for i in regiao_da_atribuicao(p, sa):
            m += RHO * A * p.edges[i].getSize(printResults=False)
    return m

def interp(xs, ys, alvo):
    for i in range(1, len(xs)):
        if (xs[i - 1] - alvo) * (xs[i] - alvo) <= 0 and xs[i] != xs[i - 1]:
            t = (alvo - xs[i - 1]) / (xs[i] - xs[i - 1])
            return ys[i - 1] + t * (ys[i] - ys[i - 1])
    return float('nan')

def extrair(odb_path, xy_monitor):
    odb = openOdb(odb_path, readOnly=True)
    try:
        step = odb.steps[list(odb.steps.keys())[-1]]

        lpf, u2 = None, None
        for nome_reg, hr in step.historyRegions.items():
            ho = hr.historyOutputs
            chaves = list(ho.keys())
            if 'LPF' in chaves:
                lpf = ho['LPF'].data
            if 'U2' in chaves and nome_reg.startswith('Node'):
                u2 = ho['U2'].data
        t_l = [d[0] for d in lpf]; lam = [d[1] for d in lpf]
        t_u = [d[0] for d in u2]; v_u = [d[1] for d in u2]
        theta = [abs(interp(t_u, v_u, t)) / VAO for t in t_l]

        quadro = step.frames[-1]
        for fr in step.frames:
            if interp(t_l, lam, fr.frameValue) >= LAMBDA_PROJ:
                quadro = fr
                break
        sigma = max(abs(v.data[0]) for v in quadro.fieldOutputs['S'].values)
        lam_quadro = interp(t_l, lam, quadro.frameValue)

        inst = list(odb.rootAssembly.instances.values())[0]
        def rotulo(xy):
            return min(inst.nodes, key=lambda n: (n.coordinates[0] - xy[0]) ** 2 + (n.coordinates[1] - xy[1]) ** 2).label
        lab6, lab41, labm = rotulo(NO_6), rotulo(NO_41), rotulo(xy_monitor)
        th_fr, u1_6, u1_41 = [], [], []
        for fr in step.frames:
            u = dict((v.nodeLabel, v.data) for v in fr.fieldOutputs['U'].values
                     if v.instance is not None and v.instance.name == inst.name)
            th_fr.append(abs(u[labm][1]) / VAO)
            u1_6.append(u[lab6][0]); u1_41.append(u[lab41][0])

        ult = step.frames[-1]
        peeq = float('nan')
        if 'PEEQ' in list(ult.fieldOutputs.keys()):
            peeq = max(v.data for v in ult.fieldOutputs['PEEQ'].values)

        res = {
            'sigma_max_MPa': sigma / 1e6, 'lambda_quadro_sigma': lam_quadro, 'delta_lambda1_mm': 1000 * VAO * interp(lam, theta, 1.0),
            'lambda_light': interp(theta, lam, THETAS[0]), 'lambda_moderate': interp(theta, lam, THETAS[1]), 'lambda_severe': interp(theta, lam, THETAS[2]),
            'U1_N6_severe_m': interp(th_fr, u1_6, THETAS[2]), 'U1_N41_severe_m': interp(th_fr, u1_41, THETAS[2]), 'PEEQ_max_final': peeq,
        }
        return res
    finally:
        odb.close()

# ======================================================================================
# BLOCO 4 - AVALIACAO DE UM PROJETO (4 cenarios), CACHE E HISTORICO
# ======================================================================================
MDB = None
def _achar_base_dir():
    """Pasta de saida: pasta de trabalho atual se contiver cache/modelo, ou pasta do script."""
    cwd = os.getcwd()
    try:
        script_dir = os.path.dirname(os.path.abspath(__file__))
    except NameError:
        script_dir = None
    if os.path.exists(os.path.join(cwd, ARQ_CACHE)) or os.path.exists(os.path.join(cwd, CAE_BASE)):
        return cwd
    if script_dir and os.path.exists(os.path.join(script_dir, CAE_BASE)):
        return script_dir
    return script_dir or cwd

def _achar_cae_base(base_dir):
    """Localiza modelo_base_v3.cae na pasta atual, na pasta do script ou em ../02_modelo_base/."""
    candidatos = [os.path.join(base_dir, CAE_BASE)]
    try:
        script_dir = os.path.dirname(os.path.abspath(__file__))
        candidatos.append(os.path.join(script_dir, CAE_BASE))
        candidatos.append(os.path.normpath(os.path.join(script_dir, '..', '02_modelo_base', CAE_BASE)))
    except NameError:
        pass
    candidatos.append(os.path.normpath(os.path.join(base_dir, '..', '02_modelo_base', CAE_BASE)))
    candidatos.append(os.path.normpath(os.path.join(base_dir, '..', '..', '02_modelo_base', CAE_BASE)))
    for c in candidatos:
        if os.path.exists(c):
            return c
    raise IOError('nao achei %s em: %s' % (CAE_BASE, ', '.join(candidatos)))

BASE_DIR = _achar_base_dir()
CAE_BASE_PATH = _achar_cae_base(BASE_DIR)
CTX = {'M_REF': None, 'n_aval': 0, 't0': time.time()}
CACHE = {}          # (chave_hv, chave_hp, cenario) -> linha
RESULTADOS = []     # projetos avaliados (dicts agregados)

NUMERICOS = ['cpu_s', 'massa_kg', 'sigma_max_MPa', 'lambda_quadro_sigma', 'delta_lambda1_mm',
             'lambda_light', 'lambda_moderate', 'lambda_severe',
             'U1_N6_severe_m', 'U1_N41_severe_m', 'PEEQ_max_final']
CAMPOS = ['h_vigas_m', 'h_pilares_m', 'cenario', 'status', 'cpu_s', 'massa_kg',
          'sigma_max_MPa', 'atende_sigma', 'lambda_quadro_sigma', 'delta_lambda1_mm',
          'lambda_light', 'lambda_moderate', 'lambda_severe',
          'U1_N6_severe_m', 'U1_N41_severe_m', 'PEEQ_max_final']
CAMPOS_HIST = ['aval', 'fase', 'origem'] + CAMPOS + ['massa_obj_kg', 'g_max', 'viavel', 'f_pen']

def log(msg):
    linha = time.strftime('%H:%M:%S') + ' ' + msg
    print(linha)
    sys.stdout.flush()
    with open(os.path.join(BASE_DIR, ARQ_LOG), 'a') as f:
        f.write(linha + '\n')

def _num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return float('nan')

def isnan(x):
    return x != x

def chave_h(h):
    return 'ORIG' if h is None else int(round(h * 1000))

def fmt_h(h):
    return 'ORIGINAL' if h is None else '%.3f' % h

def chave_de_texto(s):
    s = s.strip()
    return 'ORIG' if s.upper() == 'ORIGINAL' else int(round(float(s) * 1000))

def nome_job(prefixo, hv, hp, cen):
    def f(h):
        return 'ORIG' if h is None else '%03d' % int(round(h * 1000))
    return '%s_V%s_P%s_%s' % (prefixo, f(hv), f(hp), cen)

def carregar_cache():
    caminho = os.path.join(BASE_DIR, ARQ_CACHE)
    if not os.path.exists(caminho):
        return
    with abrir_csv(caminho, 'r') as f:
        for r in csv.DictReader(f):
            if r.get('status') != 'ok':
                continue
            for c in NUMERICOS:
                r[c] = _num(r.get(c))
            CACHE[(chave_de_texto(r['h_vigas_m']), chave_de_texto(r['h_pilares_m']), r['cenario'])] = r
    log('cache: %d simulacoes carregadas de %s' % (len(CACHE), ARQ_CACHE))

def gravar_linha(arquivo, campos, linha):
    caminho = os.path.join(BASE_DIR, arquivo)
    novo = (not os.path.exists(caminho)) or os.path.getsize(caminho) == 0
    with abrir_csv(caminho, 'a') as f:
        w = csv.DictWriter(f, fieldnames=campos, extrasaction='ignore')
        if novo:
            w.writeheader()
        w.writerow(linha)

def limpar_arquivos(nome):
    for p in glob.glob(nome + '.*'):
        try:
            os.remove(p)
        except OSError:
            pass

def concluido_ok(nome):
    """True se o job terminou normalmente (le o .sta e o .log)."""
    for ext in ('.sta', '.log'):
        try:
            f = open(nome + ext, 'r')
            try:
                txt = f.read().upper()
            finally:
                f.close()
        except IOError:
            continue
        if 'COMPLETED SUCCESSFULLY' in txt:
            return True
        if ext == '.log' and 'COMPLETED' in txt and 'ERROR' not in txt:
            return True
    return False

def simular_cenario(hv, hp, cen, prefixo='P', manter=False):
    """Monta o modelo do cenario com (hv, hp), roda o job e extrai os resultados."""
    base, set_vigas, set_pil = CENARIOS[cen]
    nome = nome_job(prefixo, hv, hp, cen)
    linha = {'h_vigas_m': fmt_h(hv), 'h_pilares_m': fmt_h(hp), 'cenario': cen, 'status': '', 'cpu_s': 0.0}
    try:
        if nome in MDB.jobs:
            del MDB.jobs[nome]
        if nome in MDB.models:
            del MDB.models[nome]
        m = MDB.Model(name=nome, objectToCopy=MDB.models[base])
        aplicar_altura(m, set_vigas, hv, 'V')
        aplicar_altura(m, set_pil, hp, 'P')
        linha['massa_kg'] = round(massa_total(m), 1)

        # reaproveita simulacao ja concluida com sucesso (ex.: execucao anterior interrompida)
        if (not manter) and os.path.exists(nome + '.odb') and concluido_ok(nome):
            sucesso = True
            log('      %-6s reaproveitando simulacao ja concluida' % cen)
        else:
            log('      %-6s simulando...' % cen)
            limpar_arquivos(nome)
            j = MDB.Job(name=nome, model=nome, numCpus=NUM_CPUS)
            t0 = time.time()
            j.submit(consistencyChecking=OFF)
            j.waitForCompletion()
            linha['cpu_s'] = round(time.time() - t0, 1)
            # em noGUI o j.status pode vir None: confere pelo arquivo .sta/.log
            sucesso = (j.status == COMPLETED) or concluido_ok(nome)
        if not sucesso:
            linha['status'] = 'falhou - ver %s.msg' % nome
        else:
            linha.update(extrair(nome + '.odb', (0.0, 4.57) if cen.startswith('C11') else (9.14, 4.57)))
            linha['atende_sigma'] = 'sim' if linha['sigma_max_MPa'] * 1e6 <= SIGMA_ADM else 'nao'
            linha['status'] = 'ok'
            log('      %-6s ok  | sigma_max = %.1f MPa | massa = %.1f kg | %.0f s' % (
                cen, linha['sigma_max_MPa'], linha['massa_kg'], linha['cpu_s']))
        if linha['status'] != 'ok':
            log('      %-6s FALHOU (%s)' % (cen, linha['status']))
    except Exception as e:
        linha['status'] = 'erro: %s' % e
        log('      %-6s ERRO: %s' % (cen, e))
    if not manter:
        try:
            if nome in MDB.jobs:
                del MDB.jobs[nome]
            if nome in MDB.models:
                del MDB.models[nome]
        except Exception:
            pass
        if linha['status'] == 'ok':
            limpar_arquivos(nome)
    return linha

def obter_resultado(hv, hp, cen, prefixo, manter):
    k = (chave_h(hv), chave_h(hp), cen)
    if k in CACHE and not manter:
        return CACHE[k], 'cache'
    linha = simular_cenario(hv, hp, cen, prefixo, manter)
    if not manter:
        CACHE[k] = linha
        if linha['status'] == 'ok':
            gravar_linha(ARQ_CACHE, CAMPOS, linha)
    return linha, 'simulado'

def agregar(hv, hp, linhas):
    ok = all(l['status'] == 'ok' for l in linhas)
    massas = [l.get('massa_kg', float('nan')) for l in linhas]
    massas = [x for x in massas if not isnan(x)]
    if massas:
        massa_obj = max(massas) if OBJETIVO_MASSA == 'max' else sum(massas) / len(massas)
    else:
        massa_obj = float('nan')
    g = []
    for l in linhas:
        if l['status'] == 'ok':
            g.append(l['sigma_max_MPa'] * 1e6 / (SIGMA_ADM * (1.0 - MARGEM_SIGMA)) - 1.0)
        else:
            g.append(1.0)
    if CTX['M_REF'] is None and not isnan(massa_obj):
        CTX['M_REF'] = massa_obj
    if isnan(massa_obj) or CTX['M_REF'] is None:
        f_pen = 1.0e3
    else:
        f_pen = massa_obj / CTX['M_REF'] + RHO_PEN * sum(max(0.0, x) for x in g)
    sig = [l['sigma_max_MPa'] for l in linhas if l['status'] == 'ok']
    return {'hv': hv, 'hp': hp, 'massa_obj': massa_obj, 'g': g, 'g_max': max(g),
            'viavel': bool(ok and max(g) <= 0.0), 'f_pen': f_pen,
            'sigma_pior': max(sig) if sig else float('nan')}

def avaliar(hv, hp, fase, prefixo='P', manter=False):
    CTX['n_aval'] += 1
    log('>>> avaliacao %d [%s]: h_vigas=%s h_pilares=%s  (decorrido %.1f min)' % (
        CTX['n_aval'], fase, fmt_h(hv), fmt_h(hp), (time.time() - CTX['t0']) / 60.0))
    linhas, origem = [], 'cache'
    for cen in POSICOES_COLAPSO:
        lin, org = obter_resultado(hv, hp, cen, prefixo, manter)
        if org == 'simulado':
            origem = 'simulado'
        linhas.append(lin)
    agg = agregar(hv, hp, linhas)
    for lin in linhas:
        row = dict(lin)
        row.update({'aval': CTX['n_aval'], 'fase': fase, 'origem': origem,
                    'massa_obj_kg': agg['massa_obj'], 'g_max': agg['g_max'],
                    'viavel': 'sim' if agg['viavel'] else 'nao', 'f_pen': agg['f_pen']})
        gravar_linha(ARQ_HIST, CAMPOS_HIST, row)
    agg['fase'] = fase
    RESULTADOS.append(agg)
    log('aval %3d [%-12s] hv=%s hp=%s | M=%.1f kg | sigma_pior=%.1f MPa | g_max=%+.3f | %s | F=%.5f (%s)' % (
        CTX['n_aval'], fase, fmt_h(hv), fmt_h(hp), agg['massa_obj'], agg['sigma_pior'], agg['g_max'],
        'VIAVEL' if agg['viavel'] else 'inviavel', agg['f_pen'], origem))
    return agg

def melhor_viavel():
    cand = [r for r in RESULTADOS if r['fase'] in ('parametrico', 'otimizacao') and r['viavel']]
    if not cand:
        return None
    return min(cand, key=lambda r: (r['massa_obj'], r['g_max']))

# ======================================================================================
# BLOCO 5 - OTIMIZACAO (Nelder-Mead com penalizacao, espaco normalizado)
# ======================================================================================
def h_de_u(u):
    (vmin, vmax), (pmin, pmax) = H_LIM['vigas'], H_LIM['pilares']
    return round(vmin + u[0] * (vmax - vmin), 3), round(pmin + u[1] * (pmax - pmin), 3)

def u_de_h(hv, hp):
    (vmin, vmax), (pmin, pmax) = H_LIM['vigas'], H_LIM['pilares']
    return [(hv - vmin) / (vmax - vmin), (hp - pmin) / (pmax - pmin)]

def clip(u):
    return [min(1.0, max(0.0, x)) for x in u]

def nelder_mead(fun, u0, passo, max_aval, tol_x, tol_f):
    n = 2
    pts = [clip(u0)]
    for i in range(n):
        p = list(pts[0])
        p[i] = p[i] + passo if p[i] + passo <= 1.0 else p[i] - passo
        pts.append(clip(p))
    fv = [fun(p) for p in pts]
    evals = len(pts)
    while evals < max_aval:
        ordem = sorted(range(n + 1), key=lambda i: fv[i])
        pts = [pts[i] for i in ordem]
        fv = [fv[i] for i in ordem]
        tam = max(max(abs(pts[i][j] - pts[0][j]) for j in range(n)) for i in range(1, n + 1))
        if tam < tol_x and (fv[-1] - fv[0]) < tol_f:
            log('Nelder-Mead: convergiu (simplex %.4f, dispersao F %.2e)' % (tam, fv[-1] - fv[0]))
            break
        c = [sum(pts[i][j] for i in range(n)) / n for j in range(n)]
        xr = clip([c[j] + (c[j] - pts[-1][j]) for j in range(n)])
        fr = fun(xr); evals += 1
        if fv[0] <= fr < fv[-2]:
            pts[-1], fv[-1] = xr, fr
        elif fr < fv[0]:
            xe = clip([c[j] + 2.0 * (xr[j] - c[j]) for j in range(n)])
            fe = fun(xe); evals += 1
            if fe < fr:
                pts[-1], fv[-1] = xe, fe
            else:
                pts[-1], fv[-1] = xr, fr
        else:
            if fr < fv[-1]:
                xc = clip([c[j] + 0.5 * (xr[j] - c[j]) for j in range(n)])
                fc = fun(xc); evals += 1
                aceita = fc <= fr
            else:
                xc = clip([c[j] + 0.5 * (pts[-1][j] - c[j]) for j in range(n)])
                fc = fun(xc); evals += 1
                aceita = fc < fv[-1]
            if aceita:
                pts[-1], fv[-1] = xc, fc
            else:
                for i in range(1, n + 1):
                    pts[i] = clip([pts[0][j] + 0.5 * (pts[i][j] - pts[0][j]) for j in range(n)])
                    fv[i] = fun(pts[i]); evals += 1
    else:
        log('Nelder-Mead: parou por limite de avaliacoes (%d)' % max_aval)
    i0 = min(range(len(fv)), key=lambda i: fv[i])
    return pts[i0], fv[i0]

# ======================================================================================
# BLOCO 6 - EXECUCAO
# ======================================================================================
def checar_limites(hv, hp):
    for h, g in ((hv, 'vigas'), (hp, 'pilares')):
        if not (H_LIM[g][0] - 1e-9 <= h <= H_LIM[g][1] + 1e-9):
            raise ValueError('h_%s = %.3f fora de [%.3f, %.3f]' % (g, h, H_LIM[g][0], H_LIM[g][1]))

def main():
    global MDB
    CTX['t0'] = time.time()
    open(os.path.join(BASE_DIR, ARQ_HIST), 'w').close()      # historico e refeito a cada execucao
    MDB = openMdb(pathName=CAE_BASE_PATH)
    if not os.path.isdir(os.path.join(BASE_DIR, PASTA_RUNS)):
        os.makedirs(os.path.join(BASE_DIR, PASTA_RUNS))
    os.chdir(os.path.join(BASE_DIR, PASTA_RUNS))
    log('=== ETAPA 3 - inicio ===')
    n_par = len(HV_NIVEIS) * len(HP_NIVEIS)
    log('plano: 1 modelo inicial + %d projetos do estudo parametrico + ate %d avaliacoes da otimizacao' % (n_par, MAX_AVAL_OTIM))
    log('       (cada projeto = %d simulacoes, uns 2-3 min; acompanhe tambem o arquivo %s)' % (len(POSICOES_COLAPSO), ARQ_LOG))
    carregar_cache()

    # 1) modelo inicial (perfis W originais)
    log('--- ETAPA 1/3: modelo inicial ---')
    avaliar(None, None, 'inicial')

    # 2) estudo parametrico (fatorial completo)
    log('--- ETAPA 2/3: estudo parametrico (%d projetos) ---' % n_par)
    for hv in HV_NIVEIS:
        for hp in HP_NIVEIS:
            checar_limites(hv, hp)
            avaliar(hv, hp, 'parametrico')

    # 3) otimizacao
    log('--- ETAPA 3/3: otimizacao (Nelder-Mead, ate %d avaliacoes) ---' % MAX_AVAL_OTIM)
    cand = [r for r in RESULTADOS if r['fase'] == 'parametrico']
    viaveis = [r for r in cand if r['viavel']]
    semente = min(viaveis, key=lambda r: r['massa_obj']) if viaveis else min(cand, key=lambda r: r['f_pen'])
    log('semente da otimizacao: hv=%.3f hp=%.3f' % (semente['hv'], semente['hp']))

    def fun(u):
        hv, hp = h_de_u(u)
        return avaliar(hv, hp, 'otimizacao')['f_pen']

    nelder_mead(fun, u_de_h(semente['hv'], semente['hp']), PASSO_INICIAL, MAX_AVAL_OTIM, TOL_X, TOL_F)

    # 4) melhor solucao e verificacao final
    ini = [r for r in RESULTADOS if r['fase'] == 'inicial'][0]
    best = melhor_viavel()
    if best is None:
        log('NENHUM projeto viavel encontrado - revise limites/restricao.')
        return
    log('=== MELHOR SOLUCAO: hv=%.3f m, hp=%.3f m | M=%.1f kg (inicial %.1f kg, %+.2f%%) | sigma_pior=%.1f MPa ===' % (
        best['hv'], best['hp'], best['massa_obj'], ini['massa_obj'],
        100.0 * (best['massa_obj'] / ini['massa_obj'] - 1.0), best['sigma_pior']))
    if GERAR_ODB_FINAL:
        v_ini = avaliar(None, None, 'verificacao_inicial', prefixo='INICIAL', manter=True)
        v_opt = avaliar(best['hv'], best['hp'], 'verificacao_otimo', prefixo='OTIMO', manter=True)
        log('conferencia: sigma_pior inicial %.2f x %.2f | otimo %.2f x %.2f MPa (esperado: iguais)' % (
            v_ini['sigma_pior'], ini['sigma_pior'], v_opt['sigma_pior'], best['sigma_pior']))
        MDB.saveAs(pathName=os.path.join(BASE_DIR, CAE_OTIMO))
    log('=== fim - tempo total %.1f min ===' % ((time.time() - CTX['t0']) / 60.0))

# (a variavel de ambiente abaixo so serve para testar a logica fora do Abaqus)
if os.environ.get('ETAPA3_SEM_EXECUCAO') != '1':
    try:
        main()
    except Exception:
        import traceback
        log('ERRO FATAL - o script parou:\n' + traceback.format_exc())
        raise
